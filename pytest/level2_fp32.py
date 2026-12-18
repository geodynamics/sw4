"""Precision-specific checks for two archived Level 2 fixtures."""

import hashlib
import json
import math
from pathlib import Path
import re


_ARCHIVED_ANCHORS = Path(__file__).with_name("level2_fp32_anchors.json")
REFINE_CASE = ("meshrefine", "refine-att-1.in")
LOH1_CASE = ("hdf5", "loh1-h100-mr-hdf5-1.in")
LOH1_VELOCITY_IMAGES = (
    "surf.cycle=268.z=0.mag.sw4img",
    "ver.cycle=268.y=15000.uy.sw4img",
)
LOH1_XYZ_ANGLES = ((0, 90), (90, 90), (0, 180))
LOH1_LEGACY_ANGLES = ((90, 0), (90, 90), (180, 0))


def station_angles(config):
    angles = tuple(tuple(pair) for pair in config["station_angles"])
    if angles not in (LOH1_XYZ_ANGLES, LOH1_LEGACY_ANGLES):
        raise ValueError("unexpected LOH1 orientation in the archived FP64 record")
    return tuple(tuple(int(angle) for angle in pair) for pair in angles)


def _log_identity(run_log):
    log = Path(run_log).read_text()
    markers = re.findall(r"^[ 	]*Wavefield scalar size:[^\n]*", log, re.MULTILINE)
    widths = [marker.strip() for marker in markers]
    if not widths or all(width == "Wavefield scalar size: 8 bytes" for width in widths):
        width = 8 if widths else None
    elif widths == ["Wavefield scalar size: 4 bytes"]:
        width = 4
    else:
        raise ValueError("expected one valid FP32 wavefield width marker")
    layouts = re.findall(
        r"Running sw4 on (\d+) processors?\b|Running program on (\d+) MPI tasks\b", log
    )
    return width, {int(a or b) for a, b in layouts}, "program sw4 finished!" in log


def case_config(test_dir, test_case, executable, pytest_dir, run_log, anchor_file=None):
    """Use the original comparator unless this is one of the two FP32 fixtures."""
    case = (test_dir, test_case)
    if case not in (REFINE_CASE, LOH1_CASE):
        return None
    width, ranks, finished = _log_identity(run_log)
    if width != 4:
        return None
    if not finished:
        raise ValueError("missing SW4 completion marker")

    manifest = json.loads(_ARCHIVED_ANCHORS.read_text())
    if anchor_file is not None:
        # A local registration may supply a new pair, never new fixture hashes.
        record = json.loads(Path(anchor_file).read_text())
        if record["schema"] != 1 or record["inputs"] != manifest["inputs"]:
            raise ValueError("local FP32 registration uses different fixture hashes")
        configs = {"local": record["configuration"]}
    else:
        configs = manifest["configurations"]
    digest = _sha256(executable)
    for name, config in configs.items():
        if config["single_sha256"] == digest and ranks == {config["ranks"]}:
            break
    else:
        raise ValueError("no archived FP64 match for this executable and rank layout")

    inputs = [fixture for fixture in manifest["inputs"] if
              (fixture.startswith("reference/meshrefine/") if case == REFINE_CASE else
               not fixture.startswith("reference/meshrefine/"))]
    for fixture in inputs:
        if manifest["inputs"][fixture] != _sha256(Path(pytest_dir) / fixture):
            raise ValueError("archived input mismatch: {}".format(fixture))
    return name, config


def _sha256(path):
    with open(path, "rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
        return digest.hexdigest()


def _attenuation_row(filename):
    lines = Path(filename).read_text().strip().splitlines()
    if (
        len(lines) < 4
        or lines[0].strip() != "Final time"
        or float(lines[1]) != 1.0
        or lines[-2].split()[:2] not in (["Attenuation", "variables"], ["Attennuation", "variables"])
    ):
        raise ValueError("expected final attenuation errors at 1 second")
    return _positive_row(map(float, lines[-1].split()))


def _positive_row(values):
    row = tuple(values)
    if len(row) != 3 or not all(math.isfinite(x) and x > 0 for x in row):
        raise ValueError("expected three positive finite attenuation values")
    return row


def compare_refine_att(reference_file, result_file, archived_fp64):
    try:
        reference = _attenuation_row(reference_file)
        measured = _attenuation_row(result_file)
        fp64 = _positive_row(archived_fp64)
    except (OSError, ValueError) as exc:
        print("Invalid refine-att-1 comparison: {}".format(exc))
        return False
    if any(abs(value - baseline) / baseline > 1e-5 for value, baseline in zip(fp64, reference)):
        print("Archived refine-att-1 FP64 match fails the original limit")
        return False

    lower, upper = 2 ** (-1 / 32), 2 ** (1 / 32)
    for index, name in enumerate(("errInf", "errL2")):
        ratios = [measured[index] / anchor[index] for anchor in (reference, fp64)]
        if not all(lower <= ratio <= upper for ratio in ratios):
            print("refine-att-1 FP32 {} ratios outside [{}, {}]: {}".format(name, lower, upper, ratios))
            return False
    return abs(measured[2] - reference[2]) / reference[2] <= 1e-5
