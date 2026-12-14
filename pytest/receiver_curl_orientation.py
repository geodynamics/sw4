"""Run a rotated receiver case and check geographic curl in both output formats."""

import argparse
from pathlib import Path
import subprocess
import tempfile

import h5py
import numpy as np


INPUT = """grid h=100 x=4000 y=4000 z=4000 lat=37 lon=-122 az=27
time steps=12 utcstart=11/29/2020:16:20:04.125
supergrid gp=8
fileio path=output
block vp=6000 vs=3464 rho=2700
source x=1600 y=1600 z=600 mxy=1e15 t0=0.05 freq=20 type=Gaussian
rec x=2300 y=2300 z=200 file=curl nsew=1 variables=curl sacformat=1 usgsformat=0 hdf5format=1 hdf5file=curl.h5
"""


def check(output):
    # The names stay Curlx/y/z even when the writer converts samples to ENU.
    with h5py.File(output / "curl.h5", "r") as stream:
        group = stream["curl"]
        has_signal = False
        for axis, angles in zip("xyz", [(90, 90), (0, 90), (0, 0)]):
            name = "Curl" + axis
            sac = np.fromfile(output / ("curl.curl" + axis), dtype="=f4")
            np.testing.assert_array_equal(sac[57:59], angles)
            for field, value in zip(("CMPAZ", "CMPINC"), angles):
                np.testing.assert_array_equal(group[name + field][()], value)
            samples = sac[158:]  # 632-byte SAC v6 header
            np.testing.assert_equal(samples.size, 13)
            np.testing.assert_array_equal(samples, group[name][:])
            has_signal |= bool(np.any(samples))
            if not np.isfinite(samples).all():
                raise AssertionError("invalid curl signal in " + name)
        if not has_signal:
            raise AssertionError("all curl samples are zero")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sw4", required=True, type=Path)
    parser.add_argument("--launcher", default="srun")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="sw4-curl-") as name:
        root = Path(name)
        (root / "case.in").write_text(INPUT)
        subprocess.run([args.launcher, "-n", "2", str(args.sw4.resolve(strict=True)),
                        "case.in"], cwd=root, check=True)
        check(root / "output")


if __name__ == "__main__":
    main()
