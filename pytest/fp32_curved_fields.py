"""The existing fourfold field-accuracy gate for the two finest Gauss hill decks."""

import hashlib
import json
from pathlib import Path

import numpy as np

GAUSS_FINE = {"gausshill-el-3", "gausshill-att-3"}
ANCHORS = Path(__file__).with_name("fp32_curved_field_anchors.json")


def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def block(path, width, native, grid, rank):
    with path.open("rb") as stream:
        h = np.fromfile(stream, dtype=np.float64, count=21)
    if (
        h.size != 21 or not np.isfinite(h).all()
        or tuple(h[:3]) != (grid, rank, width)
        or not np.array_equal([float("%.7e" % x) for x in h[17:20]], native)
        or h[20] not in (0, 1)
    ):
        raise ValueError("Mismatched endpoint stamp in {}".format(path))
    limits = h[8:14].reshape(3, 2)
    sizes = h[14:17]
    if (np.any(limits != limits.astype(int)) or np.any(sizes != sizes.astype(int))
            or np.any(limits[:, 0] < 1) or np.any(limits[:, 1] < limits[:, 0])
            or np.any(limits[:, 1] > sizes)):
        raise ValueError("Invalid owned region in {}".format(path))
    shape = (10 if h[20] else 6, *(limits[:, 1] - limits[:, 0] + 1).astype(int)[::-1])
    count = int(np.prod(shape))
    if path.stat().st_size != 21 * 8 + count * width:
        raise ValueError("Inconsistent endpoint size in {}".format(path))
    field = np.memmap(path, dtype="f{}".format(width), offset=21 * 8, mode="r", shape=shape)
    if not np.isfinite(field).all():
        raise ValueError("Nonfinite endpoint in {}".format(path))
    return h, field


def compare(case, current, archive, log_digest, layout, clock, actual, baseline, coarse):
    """Use common FP64 weights and bound inherited plus precision errors."""
    trust = json.loads(ANCHORS.read_text())[case].get(log_digest)
    if trust is None:
        raise ValueError("No reviewed endpoint archive for {}".format(case))
    # Every rank and grid is required for both displacement and, where present, memory.
    ranks = int(layout[1])
    steps = layout[-1]
    fields = 1 if case == "gausshill-el-3" else 2
    dims = tuple(tuple(g) for g in trust["grid_dimensions"])
    if len(dims) != 3:
        raise ValueError("Incomplete reviewed grid dimensions")
    required = {"{}-{}-{}.bin".format(field, g, rank)
                for field in range(1, fields + 1) for g in range(len(dims))
                for rank in range(ranks)}
    if set(trust["sha256"]) != required or {p.name for p in current.glob("*.bin")} != required:
        raise ValueError("Missing or extra Gauss hill observation")
    coarse, finer = np.asarray(coarse), np.asarray(baseline)
    actual = np.asarray(actual)
    if not (coarse.shape == finer.shape == actual.shape == (fields, 3)):
        raise ValueError("Missing analytic norms for the preceding mesh")
    for row in range(fields):
        peak = np.zeros(4)
        sq = np.zeros(4)
        for g, shape in enumerate(dims):
            covered = np.zeros(shape[::-1], dtype=bool)
            for rank in range(ranks):
                name = "{}-{}-{}.bin".format(row + 1, g, rank)
                ref_path = archive / name
                if file_sha(ref_path) != trust["sha256"][name]:
                    raise ValueError("Archived field hash mismatch in {}".format(name))
                h, a = block(current / name, 4, actual[row], g, rank)
                H, b = block(ref_path, 8, finer[row], g, rank)
                if (not np.array_equal(h[np.r_[0:2,3,8:17,20]], H[np.r_[0:2,3,8:17,20]])
                        or tuple(H[14:17]) != shape or H[3] != steps
                        or not np.isclose(H[4], clock[1], rtol=2e-6)
                        or not np.isclose(H[5], clock[2], rtol=2e-6)
                        or not np.allclose(h[4:8], H[4:8], rtol=2e-6, atol=1e-12)):
                    raise ValueError("Endpoint grid, clock or ownership mismatch")
                region = tuple(slice(int(i)-1, int(j)) for i, j in H[8:14].reshape(3, 2)[::-1])
                if covered[region].any():
                    raise ValueError("Overlapping owned regions")
                covered[region] = True
                if H[20]:
                    if (np.any(a[9] <= 0) or np.any(b[9] <= 0)
                            or not np.allclose(a[6:9], b[6:9], rtol=0, atol=2e-6)):
                        raise ValueError("Unmatched coordinates or invalid Jacobian")
                    weights = b[9]
                else:
                    weights = H[6]**3
                for c in range(3):
                    exact = b[c+3]
                    for j, err in enumerate((b[c]-exact, a[c]-exact, a[c]-b[c], exact)):
                        peak[j] = max(peak[j], np.max(np.abs(err)))
                        sq[j] += np.sum(weights*err*err, dtype=np.float64)
            if not covered.all():
                raise ValueError("Incomplete owned grid")
        reference, common, gap, scale = np.column_stack((peak, np.sqrt(sq)))
        if (not np.allclose(reference, finer[row, :2], rtol=1e-7, atol=1e-12)
                or not np.isclose(scale[0], finer[row, 2], rtol=1e-7)
                or not np.all(scale > 0)):
            raise ValueError("Captured FP64 field does not reproduce the analytic score")
        # Use the previous matched FP64 mesh, then reserve its finest-mesh error.
        limit = coarse[row, :2]/4
        budget = limit - finer[row, :2]
        if (np.any(gap > budget) or np.any(common > limit) or np.any(actual[row, :2] > limit)):
            raise ValueError("Gauss hill field exceeds the fourfold refinement budget")
        print("FP32 Gauss hill field {} Linf/L2 gap in ppm: {:.6g} / {:.6g}".format(
            row + 1, *(1e6*gap/scale)))
