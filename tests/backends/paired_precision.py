"""FP32 comparisons for the two finest Gaussian hills and 100 s energy-1."""
from pathlib import Path
import re

import numpy as np

from validation import check_solver_log


# Frozen FP64 analytic scales (max, volume-weighted L2) on the level-3 grids.
# The second attenuation row is the memory field, in its own units.
SCALES = {'end': np.array([0.9999757599943946, 8.164192282748285]),
          'att': np.array([0.9999878480247673, 9.035830112067893])}
GRIDS = ((121, 81, 91), (121, 81, 47), (241, 161, 63))
STEP = 1e-8
LOSS = 2.0**-24  # FP32 unit roundoff. Only for this 100 s fixture.


def scalar_bytes(text):
    markers = [s.strip() for s in text.splitlines()
               if re.search(r'wavefield\s+scalar\s+size', s, re.I)]
    if not markers:
        return None
    for width in (4, 8):
        if markers == [f'Wavefield scalar size: {width} bytes']:
            return width
    raise ValueError('Ambiguous or unsupported wavefield scalar size')


def paired_run(work, control, name, residuals):
    """Check the emitted decks, execution evidence and actual interface clocks."""
    if (control/'case.in').read_bytes() != (work/'case.in').read_bytes():
        raise ValueError(f'Mismatched inputs for {name}')
    layouts = []
    duration = 100 if name == 'energy' else .8
    for path, width in ((work, 4), (control, 8)):
        log = path/'run.log'
        text = log.read_text()
        check_solver_log(log)
        if scalar_bytes(text) != width or 'program sw4 finished!' not in text:
            raise ValueError(f'Incomplete or wrong precision: {log}')
        record = residuals(log, name == 'energy')
        layout = re.findall(r'Processor array\s+(\d+) x (\d+)', text)
        steps = re.findall(r'Number of time steps =\s*(\d+)', text)
        if len(layout) != 1 or len(steps) != 1:
            raise ValueError(f'Missing or ambiguous run metadata: {log}')
        n = int(steps[0])
        times = np.array(re.findall(r'Curvilinear interface: grid=\d+ time=(\S+)', text), float)
        if (n < 1 or record['solves'] != 2*n+2 or len(times) != record['solves']
                or not np.allclose(times, np.r_[0, -1, np.repeat(np.arange(1, n+1), 2)]
                                   * (duration/n), rtol=3e-7, atol=0)):
            raise ValueError(f'Inconsistent interface times: {log}')
        layouts.append((layout, n, record['grids'], bool(re.search(r'^Device \d+ used by', text, re.M))))
    if layouts[0] != layouts[1]:
        raise ValueError(f'Unmatched geometry, device class or clocks for {name}')
    return n, int(layout[0][0])*int(layout[0][1])


def signed_energy(single, double):
    """Compare signed relative changes over all intervals starting at index 2."""
    if single.shape != double.shape or single.ndim != 1 or len(single) < 500:
        raise ValueError('Unpaired or short energy histories')
    for v in (single, double):
        if not np.all(np.isfinite(v)) or np.any(v[2:] <= 0):
            raise ValueError('Invalid energy history')
    if np.max(abs(np.diff(double[2:]))) / double[2] > 1e-10:
        raise ValueError('Failed FP64 energy control')
    z = (single-single[2])/single[2]
    d = z-(double-double[2])/double[2]
    if not np.isfinite(d).all() or not np.isfinite(z).all():
        raise ValueError('Nonfinite normalized energy')
    v = d[2:]
    loss = float(max(np.maximum.accumulate(v)-v))
    gain = float(max(v-np.minimum.accumulate(v)))
    step = float(max(abs(np.diff(single[2:])))/single[2])
    # Every sampled pair separated by up to one second, including reversals.
    short = float(max(np.max(abs(v[i:]-v[:-i])) for i in range(1, len(d)//100+1)))
    t = np.arange(len(d))*(100/len(d))
    edges = [2]+[int(np.argmin(abs(t-x))) for x in (25, 50, 75)]+[len(t)-1]

    def persistent(y, sign):
        flags = []
        for i, j in zip(edges, edges[1:]):
            x = t[i:j+1]
            flags.append(sign*(y[j]-y[i]) > 0 and sign*((x-x.mean()) @ y[i:j+1]) > 0)
        return bool(sign*y[-1] > STEP and (all(flags[:3]) or all(flags[1:])))

    growth = persistent(z, 1) or persistent(d, 1)
    metrics = dict(net=float(z[-1]), excess=float(v[-1]), max_loss=loss, max_gain=gain,
                   max_step=step, max_short=short, quarter_excess=np.diff(d[edges]).tolist(),
                   sustained_growth=growth, sustained_loss=persistent(z, -1) or persistent(d, -1))
    if step > STEP or short > STEP or gain > STEP or loss > LOSS or growth:
        raise ValueError(f'FP32 energy outside the 100 s budget: {metrics}')
    return metrics


def block(root, tag, grid, rank, width, n, printed):
    """Read the link observer's 20-double header and owned component planes."""
    path = root/'output'/f'{tag}-{grid}-{rank}.bin'
    h = np.fromfile(path, dtype='=f8', count=20)
    if (len(h) != 20 or not np.all(np.isfinite(h)) or tuple(h[:4]) != (grid, rank, width, n)
            or tuple(h[14:17]) != GRIDS[grid] or not np.allclose(h[4:6], [.8, .8/n], rtol=3e-7, atol=0)
            or h[6] <= 0 or not np.array_equal([float('%.7e' % x) for x in h[17:]], printed)):
        raise ValueError(f'Invalid endpoint header: {path}')
    bounds = h[8:14].reshape(3, 2)
    extent = bounds[:, 1]-bounds[:, 0]+1
    if (np.any(bounds != bounds.astype(int)) or np.any(bounds[:, 0] < 1)
            or np.any(bounds[:, 1] > GRIDS[grid]) or np.any(extent <= 0)):
        raise ValueError(f'Invalid ownership: {path}')
    shape = (10 if grid else 6, *extent.astype(int)[::-1])
    if path.stat().st_size != 160 + width*np.prod(shape):
        raise ValueError(f'Truncated or extra field data: {path}')
    data = np.fromfile(path, dtype=f'=f{width}', offset=160).reshape(shape)
    if not np.isfinite(data).all():
        raise ValueError(f'Nonfinite field: {path}')
    return h, data


def compare_fields(work, control, n, ranks, single, double, coarse, fine):
    """Score identical owned indices against a common exact field and FP64 weights."""
    tags = ['end'] if n == 170 else ['end', 'att']
    if n not in (170, 202) or any(x.shape != (len(tags), 3) for x in (single, double, coarse, fine)):
        raise ValueError('Unexpected level-3 fixture or missing field')
    np.testing.assert_allclose(double, fine, rtol=1e-5, atol=1e-10)
    np.testing.assert_allclose(single[:, 2], fine[:, 2], rtol=1e-5, atol=1e-10)
    result = {}
    for row, tag in enumerate(tags):
        sums = np.zeros(4)
        peaks = np.zeros(4)
        for grid, shape in enumerate(GRIDS):
            covered = np.zeros(shape, dtype=bool)
            for rank in range(ranks):
                h, a = block(work, tag, grid, rank, 4, n, single[row])
                H, b = block(control, tag, grid, rank, 8, n, double[row])
                if not np.array_equal(h[8:14], H[8:14]) or not np.isclose(h[6], H[6], rtol=2e-7):
                    raise ValueError('Unmatched grid partition or spacing')
                region = tuple(slice(int(i)-1, int(j)) for i, j in H[8:14].reshape(3, 2))
                if covered[region].any():
                    raise ValueError('Overlapping owned points')
                covered[region] = True
                if grid and (np.any(b[9] <= 0) or np.any(a[9] <= 0)
                             or not np.allclose(a[6:9], b[6:9], rtol=0, atol=2e-6)):
                    raise ValueError('Unmatched coordinates or invalid Jacobian')
                weight = b[9] if grid else H[6]**3
                for c in range(3):
                    exact = b[c+3]
                    for j, x in enumerate((exact, b[c]-exact, a[c]-exact, a[c]-b[c])):
                        peaks[j] = max(peaks[j], np.max(abs(x)))
                        sums[j] += np.sum(weight*x*x)
            if not covered.all():
                raise ValueError('Incomplete owned volume')
        scale, ref, common, gap = np.column_stack((peaks, np.sqrt(sums)))
        np.testing.assert_allclose(scale, SCALES[tag], rtol=1e-7, atol=0)
        np.testing.assert_allclose(ref, double[row, :2], rtol=1e-7, atol=0)
        # Reserve the FP64 truncation term before allocating any precision error.
        cap = coarse[row, :2]/4
        budget = cap-fine[row, :2]
        metrics = dict(gap=gap.tolist(), gap_ppm=(gap/scale*1e6).tolist(),
                       budget=budget.tolist(), common_error=common.tolist(), cap=cap.tolist())
        if (not np.isfinite(sums).all() or np.any(single[row, :2] > cap)
                or np.any(common > cap) or np.any(gap > budget)):
            raise ValueError(f'FP32 {tag} field exceeds refinement budget: {metrics}')
        result[tag] = metrics
    return result
