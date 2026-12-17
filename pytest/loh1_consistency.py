"""Same-precision identity gates for the three LOH1 HDF5 fixture phases."""

from pathlib import Path
import json
import math
import re

import h5py
import numpy as np

from fp32_matched import digest, match_log, output_stamp

BASE = "loh1-h100-mr-hdf5-1"
SFILE = "loh1-h100-mr-hdf5-sfile-1"
RESTART = "loh1-h100-mr-restart-hdf5-1"
CASES = (BASE, SFILE, RESTART)
OUTPUT = Path("loh1-h100-mr-1-hdf5")
CHECKPOINT = "loh1_hdf5_restart.cycle=200.sw4checkpoint"
MOTION = ("surf.cycle=268.z=0.mag.sw4img.h5", "ver.cycle=268.y=15000.uy.sw4img.h5")
MATERIAL = tuple("{}.{}.{}.sw4img.h5".format(plane, name, kind)
                 for plane, name in (("hor", "cycle=268.z=0"), ("ver", "cycle=268.y=15000"))
                 for kind in ("rho", "mu", "lambda"))
PRODUCTS = ("sta.h5", "essioutput.ssi", *MOTION, *MATERIAL)
SSI_CHANNELS = tuple("vel_{} ijk layout".format(i) for i in range(3))


def product_stamps():
    return {name: output_stamp(OUTPUT / name) for name in (*PRODUCTS, CHECKPOINT)}


def read(filename):
    """Include dataset data, shapes, types and persistent HDF5 metadata."""
    result = {}
    with h5py.File(filename, "r") as file:
        def visit(name, obj):
            for key, value in obj.attrs.items():
                if not name and key in ("DATETIME", "creationtime"):
                    continue
                result[name + "/@" + key] = np.asarray(value)
            if isinstance(obj, h5py.Dataset):
                result[name] = np.asarray(obj[()])
        visit("", file)
        file.visititems(visit)
    for name, array in result.items():
        if array.size == 0 or (array.dtype.kind in "fci" and not np.isfinite(array).all()):
            raise ValueError("Empty or nonfinite data in {}:{}".format(filename, name))
    return result


def same(before, after, label):
    if before.keys() != after.keys():
        raise ValueError("{} dataset or metadata schema changed".format(label))
    for name, old in before.items():
        new = after[name]
        if old.dtype != new.dtype or not np.array_equal(old, new):
            raise ValueError("{} changed at {}".format(label, name))


def ssi_subset(products, shape):
    result = dict(products)
    for key in SSI_CHANNELS:
        field = result[key]
        if field.shape != shape or field.dtype.kind != "f":
            raise ValueError("Unexpected LOH1 SSI sample dimensions or dtype")
        result[key] = field[:, :2, :2, :]
    if result["lastsw4timestep"].tolist() != [268] or result["lastoutputindex"].tolist() != [267]:
        raise ValueError("Incomplete LOH1 SSI time history")
    return result


class Loh1Consistency:
    """Remember only controls produced and validated earlier in this invocation."""

    def __init__(self):
        self.phases = {}
        self.checkpoint = None
        self.expected = json.loads(Path(__file__).with_name("loh1_consistency_fixtures.json").read_text())

    def check(self, case, deck, log, before):
        if digest(deck) != self.expected[case]:
            raise ValueError("Unexpected LOH1 fixture identity")
        identity, clock = match_log(log, deck, 4)
        if identity[-1] != 268 or clock[0] != 0:
            raise ValueError("Unexpected LOH1 integration clock")
        writes_ssi = re.search(r"^essioutput\s", deck.read_text(), re.M) is not None
        for name in PRODUCTS:
            stamp = output_stamp(OUTPUT / name)
            if name == "essioutput.ssi" and not writes_ssi:
                if stamp is None or stamp != before[name]:
                    raise ValueError("Unexpected output change in a phase without SSI output")
                continue
            if stamp is None or stamp == before[name]:
                raise ValueError("Missing or stale LOH1 product {}".format(name))
        actual = {name: read(OUTPUT / name) for name in PRODUCTS}
        if case == BASE:
            ssi_shape = (268, 11, 11, 2)
        else:
            ssi_shape = (268, 2, 2, 2) if writes_ssi else (268, 11, 11, 2)
        actual["essioutput.ssi"] = ssi_subset(actual["essioutput.ssi"], ssi_shape)
        if case != BASE:
            previous_case = BASE if case == SFILE else SFILE
            if previous_case not in self.phases:
                raise ValueError("Run the preceding LOH1 phase with the same FP32 solver")
            prior = self.phases[previous_case]
            if identity != prior[1] or not all(math.isclose(a, b, rel_tol=2e-6)
                                               for a, b in zip(clock, prior[2])):
                raise ValueError("LOH1 clock or rank layout changed across phases")
            for name in PRODUCTS:
                same(prior[0][name], actual[name], name)

        checkpoint = OUTPUT / CHECKPOINT
        if case == SFILE:
            if output_stamp(checkpoint) == before[CHECKPOINT]:
                raise ValueError("Sfile phase did not write a new cycle-200 checkpoint")
            with h5py.File(checkpoint, "r") as file:
                attrs = file.attrs
                dt = float(attrs["dt"][0])
                if (int(attrs["cycle"][0]) != 200 or int(attrs["prec"][0]) != 4
                        or int(attrs["nrank"][0]) != int(identity[1])
                        or int(attrs["ngrid"][0]) != 1
                        or not math.isclose(dt, clock[2], rel_tol=2e-6)
                        or not math.isclose(float(attrs["time"][0]), 200 * dt, rel_tol=2e-6)):
                    raise ValueError("Invalid checkpoint cycle, width, layout or time")
                for name in ("U0", "Um0"):
                    field = file[name]
                    if field.shape != (6486750,) or field.dtype != np.dtype("float32"):
                        raise ValueError("Checkpoint field has changed shape or width")
                    for i in range(0, len(field), 1048576):
                        if not np.isfinite(field[i:i+1048576]).all():
                            raise ValueError("Checkpoint data must be finite")
            self.checkpoint = digest(checkpoint)
        if case == RESTART:
            text = log.read_text()
            if (self.checkpoint is None or digest(checkpoint) != self.checkpoint
                    or not re.search(r"^Reading checkpoint from file .*/" + re.escape(CHECKPOINT) + "$", text, re.M)
                    or not re.search(r"^After reading checkpoint data: beginCycle=200, t=", text, re.M)):
                raise ValueError("Restart did not consume the verified cycle-200 checkpoint")
        self.phases[case] = actual, identity, clock
