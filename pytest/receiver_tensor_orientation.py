"""Run a rotated receiver case and check strain and gradient axes in both output formats."""

import argparse
from pathlib import Path
import shlex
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
rec x=2300 y=2300 z=200 file=strain nsew=0 variables=strains sacformat=1 usgsformat=0 hdf5format=1 hdf5file=strain.h5
rec x=2300 y=2300 z=200 file=grad nsew=0 variables=displacementgradient sacformat=1 usgsformat=0 hdf5format=1 hdf5file=grad.h5
"""


def check(output):
    # These descriptive axes follow SW4's SAC convention for tensor entries.
    groups = (
        ("strain", "Uxx Uyy Uzz Uxy Uxz Uyz", "xyzxxx"),
        ("grad", "DUXDX DUXDY DUXDZ DUYDX DUYDY DUYDZ DUZDX DUZDY DUZDZ", "xxxxyxxxz"),
    )
    for station, labels, axes in groups:
        with h5py.File(output / (station + ".h5"), "r") as stream:
            group = stream[station]
            for label, axis in zip(labels.split(), axes):
                angles = {"x": (27, 90), "y": (117, 90), "z": (0, 180)}[axis]
                suffix = label[1:] if station == "strain" else label
                sac = np.fromfile(output / (station + "." + suffix.lower()), dtype="=f4")
                np.testing.assert_array_equal(sac[57:59], angles)
                for field, value in zip(("CMPAZ", "CMPINC"), angles):
                    np.testing.assert_array_equal(group[label + field][()], value)
                samples = sac[158:]  # 632-byte SAC v6 header
                np.testing.assert_equal(samples.size, 13)
                np.testing.assert_array_equal(samples, group[label][:])
                if not np.isfinite(samples).all():
                    raise AssertionError("invalid samples in " + label)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sw4", required=True, type=Path)
    parser.add_argument("--launcher", default="srun -n2")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="sw4-tensor-") as name:
        root = Path(name)
        (root / "case.in").write_text(INPUT)
        subprocess.run([*shlex.split(args.launcher), str(args.sw4.resolve(strict=True)),
                        "case.in"], cwd=root, check=True)
        check(root / "output")


if __name__ == "__main__":
    main()
