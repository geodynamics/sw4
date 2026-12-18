#!/usr/bin/env python3
"""Verify CPU receiver metadata and separate HDF5 output files.

Run in an allocation with an HDF5-enabled CPU SW4 executable. The case includes
an ASCII receiver before two rechdf5 commands, repeated station names across
output files, Cartesian coordinates without ISNSEW, and mixed orientations.
"""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import h5py
import numpy as np


INPUT = """grid h=200 x=4000 y=4000 z=3000 extrapolate=1
time steps=4
fileio path=.
supergrid gp=4
block vp=6000 vs=3464 rho=2700
source x=1600 y=1600 z=200 mxy=1e18 t0=0.01 freq=16.6667 type=Gaussian
rec x=1800 y=1800 z=0 file=ascii usgsformat=1 sacformat=0
rechdf5 infile=stations.h5 outfile=first.h5 writeEvery=2
rechdf5 infile=stations.h5 outfile=second.h5 writeEvery=2
"""


def check_rotated(root):
    # Rank zero writes the header even for receivers owned by another rank.
    for name, labels, axes in (
        ("remote", ("X", "Y", "Z"), ((27, 90), (117, 90), (0, 180))),
        ("curl", ("Curlx", "Curly", "Curlz"), ((90, 90), (0, 90), (0, 0))),
    ):
        with h5py.File(root / (name + ".h5")) as stream:
            for label, (azimuth, inclination) in zip(labels, axes):
                group = stream[name]
                assert group[label + "CMPAZ"][0] == azimuth
                assert group[label + "CMPINC"][0] == inclination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sw4", required=True, type=Path)
    parser.add_argument("--tasks", type=int, default=2)
    parser.add_argument("--launcher", default="srun")
    args = parser.parse_args()
    sw4 = args.sw4.resolve(strict=True)

    with tempfile.TemporaryDirectory(prefix="sw4-receiver-metadata-") as name:
        root = Path(name)
        with h5py.File(root / "stations.h5", "w") as stream:
            for station, coords, orientation in (
                ("sta01", (1800, 1800, 0), None),
                ("sta02", (2000, 1800, 0), 0),
            ):
                group = stream.create_group(station)
                group["STX,STY,STZ"] = np.asarray(coords, dtype=np.float64)
                if orientation is not None:
                    group["ISNSEW"] = np.asarray([orientation], dtype=np.int32)
                group["USEZVALUE"] = np.asarray([1], dtype=np.int32)
                group["WINDOWS"] = np.asarray([0, 1, 2, 3], dtype=np.float64)
        input_file = root / "case.in"
        # Also exercise an input line beyond the former 256-byte buffer.
        input_file.write_text(INPUT.replace(
            "file=ascii usgsformat=1 sacformat=0",
            "file=ascii usgsformat=1 sacformat=0 #" + "x" * 280,
        ))
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        result = subprocess.run(
            [args.launcher, "-n", str(args.tasks), str(sw4), str(input_file)],
            cwd=root, env=env, text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=120,
        )
        if result.returncode != 0 or "HDF5-DIAG" in result.stdout:
            raise AssertionError("SW4 failed:\n" + result.stdout)
        for filename in ("first.h5", "second.h5"):
            with h5py.File(root / filename, "r") as stream:
                for station, orientation, components in (
                    ("sta01", 1, ("EW", "NS", "UP")),
                    ("sta02", 0, ("X", "Y", "Z")),
                ):
                    group = stream[station]
                    assert int(group["ISNSEW"][0]) == orientation
                    assert int(group["NPTS"][0]) == 5
                    # Azimuth is clockwise from north, inclination from up.
                    angles = ((90, 90), (0, 90), (0, 0)) if orientation else (
                        (0, 90), (90, 90), (0, 180))
                    for component, (az, inc) in zip(components, angles):
                        assert group[component + "CMPAZ"][0] == az
                        assert group[component + "CMPINC"][0] == inc
                        values = group[component][:]
                        assert values.shape == (5,)
                        assert np.all(np.isfinite(values))
                    assert np.max(np.abs(group[components[0]][:])) > 0
        rotated = root / "rotated"
        rotated.mkdir()
        deck = INPUT.split("rec x=")[0].replace("grid h=", "grid az=27 h=")
        for name, mode, nsew in (("remote", "displacement", 0), ("curl", "curl", 1)):
            deck += (f"rec x=2600 y=2600 z=200 file={name} nsew={nsew} "
                     f"variables={mode} usgsformat=0 sacformat=0 hdf5format=1 "
                     f"hdf5file={name}.h5\n")
        (rotated / "case.in").write_text(deck)
        subprocess.run([args.launcher, "-n", str(args.tasks), str(sw4), "case.in"],
                       cwd=rotated, env=env, timeout=120, check=True)
        check_rotated(rotated)
        # Unreadable coordinates must stop parsing before the solver starts.
        with h5py.File(root / "stations.h5", "r+") as stream:
            group = stream.create_group("sta03")
            group["STX,STY,STZ"] = np.asarray([b"x", b"y", b"z"], dtype="S1")
        failed = subprocess.run(
            [args.launcher, "-n", str(args.tasks), str(sw4), str(input_file)],
            cwd=root, env=env, text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=120,
        )
        assert failed.returncode != 0, failed.stdout
        assert "Failed reading station metadata" in failed.stdout, failed.stdout
        assert "Time step" not in failed.stdout, failed.stdout
        print("PASS: long input, Cartesian station metadata, mixed orientations, "
              "two receiver output files, and malformed metadata rejection")


if __name__ == "__main__":
    main()
