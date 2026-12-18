#!/usr/bin/env python3
"""Register a reviewed pair from completed archives. This command runs no solver."""

import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path

import h5py
import numpy as np

import level2_fp32 as checks
from test_sw4 import compare_one_line
import verify_hdf5


_CASES = {"refine": checks.REFINE_CASE, "loh1": checks.LOH1_CASE}


@contextmanager
def in_directory(path):
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def require_digest(path, expected):
    actual = checks._sha256(path)
    if actual != expected:
        raise ValueError("SHA-256 mismatch for {}".format(path))
    return actual


def verify_evidence(path, pytest_dir, inputs):
    evidence = json.loads(path.read_text())
    backend = evidence["backend"]
    ranks = evidence["ranks"]
    if not isinstance(backend, str) or not backend.strip() or type(ranks) is not int or ranks < 1:
        raise ValueError("the reviewed pair must specify its backend and rank count")
    build = evidence["build_inputs"]
    build_hash = require_digest(path.parent / build["path"], build["sha256"])
    binaries, archives = {}, {}
    for precision, width in (("single", 4), ("double", 8)):
        item = evidence[precision]
        binary = item["binary"]
        binaries[precision] = require_digest(path.parent / binary["path"], binary["sha256"])
        for name, (group, deck) in _CASES.items():
            case = item[name]
            folder = (path.parent / case["directory"]).resolve()
            require_digest(folder / deck, inputs["reference/{}/{}".format(group, deck)])
            log = folder / "run.log"
            require_digest(log, case["log_sha256"])
            if checks._log_identity(log) != (width, {ranks}, True):
                raise ValueError("width, rank count or completion mismatch in {}".format(log))
            archives[precision, name] = folder
        require_digest(archives[precision, "loh1"] / "stations.h5", inputs["hdf5/stations.h5"])
    if binaries["single"] == binaries["double"]:
        raise ValueError("the FP32 and FP64 solver binaries must differ")
    return backend, ranks, build_hash, binaries, archives


def verify_fp64(pytest_dir, inputs, refine_dir, loh1_dir):
    for relative, digest in inputs.items():
        require_digest(pytest_dir / relative, digest)
    relative = "refine-att-1/TwilightErr.txt"
    reference = pytest_dir / "reference/meshrefine" / relative
    result = refine_dir / relative
    attenuation = checks._attenuation_row(result)
    if not compare_one_line(str(reference), str(result), 1e-5, 1e-10, -1, False):
        raise ValueError("FP64 attenuation control fails the original check")

    output = loh1_dir / "loh1-h100-mr-1-hdf5"
    station_file = output / "sta.h5"
    with h5py.File(station_file, "r") as hdf:
        angles = checks.station_angles({
            "station_angles": [(hdf["sta01"][a+"CMPAZ"][0], hdf["sta01"][a+"CMPINC"][0])
                               for a in "XYZ"]
        })
    ref_dir = str(pytest_dir / "hdf5/loh1-h100-mr-1") + os.sep
    if not verify_hdf5._verify_loh1_fp32_stations(
        str(pytest_dir), ref_dir, str(output) + os.sep, 1e-5, angles
    ):
        raise ValueError("FP64 station control does not match the required metadata")
    for number in range(1, 11):
        station = "sta{:02}".format(number)
        reference = verify_hdf5.read_sac_usgs(ref_dir + station + ".txt")
        saved = verify_hdf5.read_sac_hdf5(str(station_file), station)
        if any(not np.array_equal(a, b) for a, b in zip(reference[1:], saved[1:])):
            raise ValueError("FP64 recorded samples differ from the fixed text at " + station)
    with in_directory(loh1_dir):
        if not verify_hdf5.verify(str(pytest_dir), 1e-5):
            raise ValueError("FP64 LOH1 control fails the original HDF5 check")
    return attenuation, angles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reviewed_pair", type=Path,
                        help="reviewed JSON linking run archives to their binaries and build inputs")
    parser.add_argument("output", type=Path, help="new local registration JSON")
    parser.add_argument("--pytest-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    try:
        inputs = json.loads(checks._ARCHIVED_ANCHORS.read_text())["inputs"]
        backend, ranks, build_hash, binaries, archives = verify_evidence(
            args.reviewed_pair.resolve(), args.pytest_dir.resolve(), inputs
        )
        attenuation, angles = verify_fp64(
            args.pytest_dir.resolve(), inputs, archives["double", "refine"], archives["double", "loh1"]
        )
        record = {"schema": 1, "inputs": inputs, "configuration": {
            "backend": backend,
            "ranks": ranks,
            "single_sha256": binaries["single"],
            "double_sha256": binaries["double"],
            "build_inputs_sha256": build_hash,
            "reviewed_pair_sha256": checks._sha256(args.reviewed_pair),
            "fp64_attenuation": attenuation,
            "station_angles": angles,
        }}
        serialized = json.dumps(record, indent=2) + "\n"
        with args.output.open("x") as stream:
            stream.write(serialized)
    except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
        parser.exit(1, "Cannot register FP32 pair: {}\n".format(exc))
    print("Registered reviewed FP32 pair in {}".format(args.output))


if __name__ == "__main__":
    main()
