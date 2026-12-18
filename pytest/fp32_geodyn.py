"""Validate the FP32 GeoDyn fixture as generator and coupled consumer."""

import hashlib
import json
import math
import re
from pathlib import Path
from decimal import Decimal

import numpy as np

from fp32_matched import match_log, output_stamp

SOURCE = "loh1-h100-mr-whi-1"
CONSUMER = "loh1-h100-mr-geodynbc-1"
WHI = "loh1-h100-mr.whi"
FILES = tuple("sta{:02d}.txt".format(i) for i in range(1, 11))
REL = 100e-6
QUIET = 10e-6
RECEIVER_PEAK = 100e-6
CUDA_RECEIVER_PEAK = 110e-6
TAIL = 1e-3


def hash_file(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def compact_clock(a, b):
    return a[0] == b[0] and all(math.isclose(x, y, rel_tol=2e-6, abs_tol=1e-12)
                                for x, y in zip(a[1], b[1]))


def whi(path):
    with path.open() as stream:
        header = tuple(stream.readline().strip() for _ in range(3))
        data = np.loadtxt(stream, dtype=np.float64)
    if not np.isfinite(data).all() or data.shape != (256 * 726, 3):
        raise ValueError("Expected 256 finite WHI levels on six 11 × 11 faces")
    return header, data.reshape(256, 6, 121, 3)


def station_samples(path):
    header = []
    with path.open() as stream:
        for line in stream:
            if not line.startswith("#"):
                break
            # The generated creation timestamp is not the simulation clock.
            if not line.startswith("# Date:"):
                header.append(line.rstrip())
    data = np.loadtxt(path, dtype=np.float64)
    if (data.shape != (257, 4) or not np.isfinite(data).all() or data[0, 0] != 0
            or not np.all(np.diff(data[:, 0]) > 0)):
        raise ValueError("Invalid receiver samples, time order or record length in {}".format(path))
    return header, data


def same_station_metadata(ref, new):
    if len(ref) != len(new):
        return False
    for a, b in zip(ref, new):
        if a.startswith(("# Target location (WGS84", "# Actual location (WGS84")):
            a_label, _, a_location = a.partition(":")
            b_label, _, b_location = b.partition(":")
            if a_label != b_label:
                return False
            positions = tuple(list(map(Decimal, text.split())) for text in (a_location, b_location))
            if tuple(map(len, positions)) != (2, 2):
                return False
            for x, y in zip(*positions):
                # Each coordinate is printed with finite precision, and native
                # FP32 also rounds the projected coordinate before printing.
                if not x.is_finite() or not y.is_finite():
                    return False
                printed = (10.0**x.as_tuple().exponent + 10.0**y.as_tuple().exponent) / 2
                if abs(float(x-y)) > printed + abs(np.spacing(np.float32(x))):
                    return False
        elif a != b:
            return False
    return True


def receiver_limits(ref, new, *, peak_limit=RECEIVER_PEAK):
    """Use physical velocity for this moment-rate fixture, including the late interval."""
    error = new - ref
    max_abs = np.max(np.abs(error), axis=0)
    peak = np.max(np.abs(ref), axis=0)
    difference = np.linalg.norm(error, axis=0)
    reference = np.linalg.norm(ref, axis=0)
    quiet = peak <= QUIET / REL
    if np.any(max_abs > peak_limit):
        return False
    if np.any(np.where(quiet, max_abs > QUIET, (max_abs > REL * peak) | (difference > REL * reference))):
        return False
    j = 9 * len(ref) // 10
    tail_scale = np.max(np.abs(ref[j:]), axis=0)
    tail_peak = np.max(np.abs(error[j:]), axis=0)
    bias = np.abs(np.mean(error[j:], axis=0))
    return (np.all(tail_peak <= np.maximum(QUIET, TAIL * tail_scale))
            and np.all(bias <= np.maximum(QUIET, REL * tail_scale)))


class GeodynFP32:
    def __init__(self, fp64_root):
        self.root = fp64_root / "geodynbc"
        self.anchors = json.loads(Path(__file__).with_name("fp32_geodyn_anchors.json").read_text())
        self.configuration = None
        self.generated = None
        self.identity = None

    def verify_source(self, deck, logfile):
        ref_log = self.root / (SOURCE + ".out")
        entry = self.anchors.get(hash_file(ref_log))
        if (entry is None or hash_file(deck) != entry["upstream_deck"]
                or hash_file(self.root / WHI) != entry["whi"]):
            raise ValueError("No reviewed WHI control for this exact fixture")
        layout = match_log(logfile, deck, 4)
        if not compact_clock(layout, match_log(ref_log, deck, 8)):
            raise ValueError("WHI generation has an unmatched MPI layout or clock")
        ref_header, ref = whi(self.root / WHI)
        new_header, generated = whi(Path(WHI))
        error = generated - ref
        peak = np.max(np.abs(ref), axis=(0, 2))
        gap = np.max(np.abs(error), axis=(0, 2))
        s1 = np.sqrt(np.sum(ref*ref, axis=(0, 2)))
        s2 = np.sqrt(np.sum(error*error, axis=(0, 2)))
        quiet = peak <= QUIET / REL
        if (new_header != ref_header
                or np.any(np.where(quiet, gap > QUIET, (gap > REL*peak) | (s2 > REL*s1)))):
            raise ValueError("Generated WHI face, clock or component differs from FP64")
        self.configuration = entry
        self.generated = hash_file(Path(WHI))
        self.identity = layout

    def verify_receiver(self, deck, logfile, before):
        entry = self.configuration
        ref_log = self.root / (CONSUMER + ".out")
        if (entry is None or hash_file(Path(WHI)) != self.generated
                or hash_file(deck) != entry["downstream_deck"]
                or hash_file(ref_log) != entry["downstream_log"]):
            raise ValueError("Missing or changed upstream Geodyn validation")
        current_id = match_log(logfile, deck, 4)
        expected_id = match_log(ref_log, deck, 8)
        if current_id[0][:-1] != self.identity[0][:-1] or not compact_clock(current_id, expected_id):
            raise ValueError("Unmatched Geodyn consumer layout or clock")
        peak_limit = RECEIVER_PEAK
        if entry.get("backend") == "cuda":
            runtime = re.findall(r"^[ \t]*(CUDA|HIP)\([0-9]+\)[ \t]*$",
                                 logfile.read_text(), re.MULTILINE)
            if runtime == ["CUDA"]:
                peak_limit = CUDA_RECEIVER_PEAK
        for name in FILES:
            current = Path(CONSUMER, name)
            reference = self.root / CONSUMER / name
            if output_stamp(current) in (None, before[name]) or hash_file(reference) != entry["receivers"][name]:
                raise ValueError("Missing, stale or unmatched Geodyn receiver {}".format(name))
            ref_meta, ref = station_samples(reference)
            new_meta, new = station_samples(current)
            if (not same_station_metadata(ref_meta, new_meta) or np.max(np.abs(ref[:,0] - new[:,0])) > 1.1e-6
                    or not receiver_limits(ref[:,1:], new[:,1:], peak_limit=peak_limit)):
                raise ValueError("Geodyn receiver exceeds metadata, timing or velocity limits: {}".format(name))
