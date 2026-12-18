#!/usr/bin/env python3
"""Check receiver UTC from an HDF5-enabled SW4 build inside an allocation.

Example: python receiver_utc.py --sw4 ./sw4 --launcher 'srun -n2'
The launcher can include GPU binding options. Each case uses a fresh directory.
"""
import argparse
from datetime import datetime
from pathlib import Path
import shlex
import struct
import subprocess
import tempfile

import h5py
import numpy as np


INPUT = """grid h=100 x=4000 y=4000 z=4000 lat=37 lon=-122 az=27
time steps=12 utcstart={origin}
supergrid gp=8
fileio path=output
block vp=6000 vs=3464 rho=2700
source x=1600 y=1600 z=600 mxy=1e15 t0=0.05 freq=20 type=Gaussian
rec x=1800 y=1800 z=200 file=motion nsew=0 variables=displacement sacformat=1 usgsformat=1 hdf5format=1 hdf5file=motion.h5
"""
# Use a fixed expected calendar result independent of the solver's parser.
ORIGINS = (
    ("06/05/2022:00:00:00.001", "2022-06-05T00:00:00.001000"),
    ("10/02/2026:01:02:59.234567", "2026-10-02T01:02:59.235000"),
    ("02/28/2024:23:59:59.9999996", "2024-02-29T00:00:00.000000"),
    ("12/31/2020:23:59:59.9999996", "2021-01-01T00:00:00.000000"),
)


def check(root, expected):
    utc = datetime.fromisoformat(expected)
    stamp = (root / "motion.txt").read_text().splitlines()[2].split()[-1]
    assert datetime.strptime(stamp, "%m/%d/%Y:%H:%M:%S.%f") == utc, stamp
    with h5py.File(root / "motion.h5") as h:
        assert h.attrs["DATETIME"].decode() == expected, h.attrs["DATETIME"]
        assert h["motion/NPTS"][0] == 13
        for axis in "xyz":
            data = (root / ("motion." + axis)).read_bytes()
            # Binary SAC v6 stores the whole milliseconds in NZMSEC. B, E and
            # the source origin O are seconds relative to that reference.
            y, day, hr, minute, sec, ms, version = struct.unpack_from("=7i", data, 280)
            assert (y, day, hr, minute, sec, ms, version) == (
                utc.year, utc.timetuple().tm_yday, utc.hour, utc.minute,
                utc.second, utc.microsecond // 1000, 6)
            begin, end, origin = struct.unpack_from("=3f", data, 20)
            remainder = (utc.microsecond % 1000) * 1e-6
            np.testing.assert_array_max_ulp(
                np.float32([begin, end, origin]),
                np.float32([remainder, remainder + 12 * h["DELTA"][0],
                            remainder + h["ORIGINTIME"][0]]), maxulp=1)
            samples = h["motion/" + axis.upper()][:]
            assert np.isfinite(samples).all() and samples.size == 13
            assert data[632:] == samples.tobytes()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sw4", type=Path, required=True)
    parser.add_argument("--launcher", default="srun -n2")
    args = parser.parse_args()
    sw4 = args.sw4.resolve(strict=True)
    for origin, expected in ORIGINS:
        with tempfile.TemporaryDirectory(prefix="sw4-utc-") as tmp:
            root = Path(tmp)
            (root / "case.in").write_text(INPUT.format(origin=origin))
            subprocess.run([*shlex.split(args.launcher), str(sw4), "case.in"],
                           cwd=root, timeout=90, check=True)
            check(root / "output", expected)
            print("Verified receiver UTC", expected)
    with tempfile.TemporaryDirectory(prefix="sw4-invalid-utc-") as tmp:
        root = Path(tmp)
        (root / "case.in").write_text(INPUT.format(origin="01/01/2024:00:00:-0.125"))
        result = subprocess.run([*shlex.split(args.launcher), str(sw4), "case.in"],
                                cwd=root, timeout=90, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert result.returncode != 0, result.stdout
        assert "Error in utcstart format" in result.stdout, result.stdout


if __name__ == "__main__":
    main()
