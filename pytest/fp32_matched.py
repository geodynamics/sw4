"""Precision-specific Level 2 checks against a reviewed matched FP64 archive."""

import hashlib
import json
import math
from pathlib import Path
import re

import fp32_supergrid_energy

ORDER_FOUR = {"flat-twi", "gauss-sg-mr", "gausshill-el", "gausshill-att"}
TRANSIENT = {"lamb", "pointsource-sg"}
ORDER_MATCHED = {"gauss-twi", "refine-att-2nd"} | TRANSIENT
ORDER_ALLOWANCE = math.log2(1.10 / 0.90)
ENERGY = {"energy-nomr-2nd-1", "energy-mr-4th-1", "energy-1"} | fp32_supergrid_energy.CASES
STEP_LIMIT = 1e-8
FIELD_CASES = {"flat-twi-3", "gauss-sg-mr-3", "gauss-twi-3", "gausshill-att-3", "gausshill-el-3", "refine-att-2", "refine-el-1", "refine-el-2", "tw-att-2", "tw-att-3", "tw-topo-att-2", "tw-topo-att-3"}


def applies(case):
    family, level = case.rsplit("-", 1)
    return (
        (family in ORDER_FOUR | ORDER_MATCHED and level in ("1", "2"))
        or case in {"tw-att-1", "tw-topo-att-1", "lamb-3", "pointsource-sg-3"}
        or case in ENERGY | FIELD_CASES
    )


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wavefield_width(text):
    markers = re.findall(r"^\s*Wavefield scalar size:\s*(\d+) bytes\s*$", text, re.MULTILINE)
    if markers not in (["4"], ["8"]):
        raise ValueError("Missing, ambiguous or invalid wavefield width")
    return int(markers[0])


def match_log(path, deck, width):
    text = path.read_text(errors="replace")

    def unique(pattern):
        matches = re.findall(pattern, text, re.MULTILINE)
        if len(matches) != 1:
            raise ValueError("Missing or ambiguous run metadata in {}: {}".format(path, pattern))
        return matches[0]

    actual_width = wavefield_width(text)
    executable_input = Path(unique(r"^Input file:\s*(\S+)\s*$"))
    if (int(actual_width) != width or executable_input.name != deck.name
            or "program sw4 finished!" not in text):
        raise ValueError("Unmatched precision, input or solver completion: {}".format(path))
    # Old hosts can be offline. Verify the original input path when it is accessible.
    if executable_input.is_file() and executable_input.read_bytes() != deck.read_bytes():
        raise ValueError("Solver input differs from the reference fixture: {}".format(path))
    layouts = set(re.findall(r"^\s*Processor array\s+(\d+)\s*x\s*(\d+)\s*$", text, re.MULTILINE))
    if len(layouts) > 1:
        raise ValueError("Ambiguous Cartesian layout: {}".format(path))
    layout = next(iter(layouts), ())
    ranks, threads = unique(r"^Running sw4 on (\d+) processors(?:, using (\d+) threads/processor)?\.\.\.")
    devices = re.findall(r"^Device (\d+) used by (\d+) ranks?\s*$", text, re.MULTILINE)
    start, end = map(float, unique(r"^\s*Start Time =\s*(\S+)\s+Goal Time =\s*(\S+)\s*$"))
    steps, dt = unique(r"^\s*Number of time steps =\s*(\d+)\s+dt:\s*(\S+)\s*$")
    dt = float(dt)
    if ((layout and int(layout[0]) * int(layout[1]) != int(ranks))
            or (devices and sum(int(n) for _, n in devices) != int(ranks))
            or not all(map(math.isfinite, (start, end, dt)))
            or end <= start or dt <= 0 or int(steps) < 1):
        raise ValueError("Invalid layout or clock: {}".format(path))
    return (layout, ranks, threads, sorted(devices), int(steps)), (start, end, dt)


def numbers(line, count):
    result = tuple(map(float, line.split()))
    if len(result) != count or not all(map(math.isfinite, result)):
        raise ValueError("Unexpected or nonfinite numeric row")
    return result


def series(path, n):
    return [numbers(line, n) for line in path.read_text().splitlines()]


def analytic_rows(path, dual):
    lines = path.read_text().splitlines()
    keys = ("Displacement", "Attenuation") if dual else ("Displacement",)
    if len(lines) != (6 if dual else 4) or lines[0] != "Final time":
        raise ValueError("Invalid twilight output: {}".format(path))
    rows = []
    for start, key in zip((2, 4), keys):
        if not lines[start].replace("Attennuation", "Attenuation").startswith(
                key + " variables (errInf, errL2, solInf)"):
            raise ValueError("Unexpected twilight field label: {}".format(path))
        rows.append(numbers(lines[start + 1], 3))
    return numbers(lines[1], 1)[0], rows


def fixed_signal(measured, anchor):
    return abs(measured - anchor) <= 1e-5 * (abs(anchor) if abs(anchor) > 1e-10 else 1)


def error_pair(actual, baseline):
    if any(ref <= 0 or not 0.90 <= value / ref <= 1.10
           for measured, anchor in zip(actual, baseline)
           for value, ref in zip(measured[:2], anchor[:2])):
        raise ValueError("Peak or L2 error outside 90–110% of matched FP64")


def keep_order(family, previous, current):
    for coarse, coarse64, fine, fine64 in zip(*previous, *current):
        for a, b, c, d in zip(coarse[:2], coarse64[:2], fine[:2], fine64[:2]):
            order = math.log2(a / c)
            minimum = 3.5 if family in ORDER_FOUR else math.log2(b / d) - ORDER_ALLOWANCE
            if order < minimum:
                raise ValueError("Convergence order {:.6g} below {:.6g}".format(order, minimum))


def transient_histories(actual, baseline, fixed, require_zero_tail=False):
    if len(actual) != len(baseline) or len(actual) < 2:
        raise ValueError("Unpaired transient histories")
    interval = min(b[0] - a[0] for data in (actual, baseline) for a, b in zip(data, data[1:]))
    if interval <= 0 or any(abs(a[0] - b[0]) >= interval / 2 for a, b in zip(actual, baseline)):
        raise ValueError("Misaligned transient time samples")
    if any(min(row[1:]) < 0 for data in (actual, baseline) for row in data):
        raise ValueError("Negative transient error or amplitude")
    for j in (1, 2):
        reference = math.sqrt(math.fsum(row[j] ** 2 for row in baseline))
        difference = math.sqrt(math.fsum((a[j] - b[j]) ** 2 for a, b in zip(actual, baseline)))
        if reference <= 0 or difference > 0.1 * reference:
            raise ValueError("Transient error-norm history differs from FP64 by more than 10%")
    if not all(fixed_signal(actual[-1][j], fixed[j]) for j in (0, 3)):
        raise ValueError("Transient endpoint clock or exact-solution peak failed the original bound")
    if require_zero_tail and actual[-1][3] != 0:
        raise ValueError("Isotropic C6 exact displacement must be zero at the final fixture time")
    return [actual[-1][1:]], [baseline[-1][1:]]


def energy_metrics(actual, baseline, curved):
    if len(actual) != len(baseline) or len(actual) < (500 if curved else 5):
        raise ValueError("Unpaired or short energy histories")
    a = [row[0] for row in actual][2:]
    b = [row[0] for row in baseline][2:]
    if min(a + b) <= 0 or max(abs(y - x) for x, y in zip(b, b[1:])) / b[0] > 1e-10:
        raise ValueError("Nonpositive energy or failed FP64 energy control")
    z = [(x - a[0]) / a[0] for x in a]
    excess = [x - (y - b[0]) / b[0] for x, y in zip(z, b)]
    step = max(abs(y - x) for x, y in zip(a, a[1:])) / a[0]
    low = high = gain = loss = 0.0
    for value in excess:
        low, high = min(low, value), max(high, value)
        gain, loss = max(gain, value - low), max(loss, high - value)
    n = len(z)
    if curved:
        edges = [0] + [round((n + 2) * fraction / 4) - 2 for fraction in (1, 2, 3)] + [n - 1]
        short = max(abs(excess[j] - excess[j - lag])
                    for lag in range(1, (n + 2) // 100 + 1) for j in range(lag, n))
    else:
        edges = [round((n - 1) * fraction / 4) for fraction in range(5)]
        short = 0.0  # The full-interval gain and loss bound also bounds every short interval.

    def growing(y):
        flags = [y[j] > y[i] and math.fsum((k - (i + j) / 2) * y[k]
                                           for k in range(i, j + 1)) > 0
                 for i, j in zip(edges, edges[1:])]
        return y[-1] > STEP_LIMIT and (all(flags[:3]) or all(flags[1:]))

    loss_limit = 2 ** -24 if curved else STEP_LIMIT
    if (not all(map(math.isfinite, z + excess)) or max(step, gain, short) > STEP_LIMIT
            or loss > loss_limit or growing(z) or growing(excess)):
        raise ValueError("Energy outside signed budget: step={:.6g}, gain={:.6g}, loss={:.6g}, "
                         "short={:.6g}, net={:.6g}".format(step, gain, loss, short, z[-1]))


class MatchedFP32:
    """Use archived outputs only when their exact fixture and FP64 files are verified."""

    def __init__(self, archive):
        self.archive = Path(archive).resolve(strict=True)
        if not self.archive.is_dir():
            raise ValueError("FP64 archive must be a directory")
        self.anchors = json.loads(Path(__file__).with_name("fp32_matched_anchors.json").read_text())
        self.previous = {}

    def compare(self, case, deck, fixed, current, log, legacy, fields=None):
        family, level = case.rsplit("-", 1)
        rel = Path(deck.parent.name) / case
        ref_file = self.archive / rel / current.name
        ref_log = self.archive / rel.parent / (case + ".out")
        identity = [digest(path) for path in (deck, ref_file, ref_log)]
        if case not in ENERGY:
            identity.append(digest(fixed))
        if identity not in self.anchors.get(case, []):
            raise ValueError("No reviewed FP64 archive for the exact input and stored reference")
        layout, clock = match_log(log, deck, 4)
        ref_layout, ref_clock = match_log(ref_log, deck, 8)
        if layout != ref_layout or any(not math.isclose(a, b, rel_tol=2e-6, abs_tol=1e-12)
                                      for a, b in zip(clock, ref_clock)):
            raise ValueError("FP32 and FP64 clock or MPI/device layout differs")
        if case in fp32_supergrid_energy.CASES:
            fp32_supergrid_energy.compare(series(current, 1), series(ref_file, 1),
                                          layout[-1], clock[1] - clock[0])
            return
        if case in ENERGY:
            energy_metrics(series(current, 1), series(ref_file, 1), case == "energy-1")
            return
        if not legacy(ref_file, -1) or (rel.parent.name == "attenuation" and not legacy(ref_file, -3)):
            raise ValueError("Archived FP64 norms fail the unchanged comparison")
        if family in TRANSIENT:
            pair = transient_histories(series(current, 4), series(ref_file, 4),
                                       series(fixed, 4)[-1], family == "pointsource-sg")
        else:
            dual = family in {"refine-att", "refine-att-2nd", "gausshill-att", "tw-att", "tw-topo-att"}
            t, actual = analytic_rows(current, dual)
            t64, baseline = analytic_rows(ref_file, dual)
            _, stored = analytic_rows(fixed, dual)
            if not math.isclose(t, t64, rel_tol=2e-6, abs_tol=1e-12):
                raise ValueError("Unpaired twilight endpoint clock")
            for index, (measured, expected) in enumerate(zip(actual, stored)):
                if family == "refine-att-2nd" and index == 0:
                    expected = baseline[index]
                if not fixed_signal(measured[2], expected[2]):
                    raise ValueError("Exact-solution peak failed its original or matched bound")
            pair = actual, baseline
        if case in FIELD_CASES:
            if fields is None:
                raise ValueError("The manufactured check requires a native endpoint capture")
            import fp32_curved_fields
            prior_level, prior_pair = self.previous.get(family, (None, None))
            coarse = prior_pair[1] if prior_level == int(level) - 1 else None
            fp32_curved_fields.compare(case, deck, fields, ref_file.parent / "fields", identity[2],
                                       layout, clock, *pair, coarse)
            self.previous[family] = int(level), pair
            return
        error_pair(*pair)
        if level != "1" and self.previous.get(family, (None,))[0] != int(level) - 1:
            raise ValueError("No preceding mesh level passed the matched check")
        if level != "1":
            keep_order(family, self.previous[family][1], pair)
        self.previous[family] = int(level), pair


def output_stamp(path):
    """Reject a preexisting result when this launch never writes it."""
    try:
        stamp = path.stat()
    except FileNotFoundError:
        return None
    return stamp.st_ino, stamp.st_size, stamp.st_mtime_ns, stamp.st_ctime_ns
