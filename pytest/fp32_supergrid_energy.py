"""FP32 paired energy check for the 50-second stretched Cartesian fixtures."""

import math

CASES = {"energy-mr-sg-order2-1", "energy-mr-sg-order4-1"}
INITIAL_LIMIT = 100e-6
RAW_STEP_LIMIT = 200e-6
WINDOW_RANGE_LIMIT = 50e-6
DRIFT_LIMIT = 25e-6
SHORT_WINDOW_SECONDS = 0.5
END_WINDOW_SECONDS = 5.0


def measure(actual, reference, steps, duration):
    """Measure absolute scale, one-step change, smoothed excursion and signed drift."""
    if len(actual) != steps or len(reference) != steps or steps < 3 or duration != 50:
        raise ValueError("Unexpected supergrid energy schedule")
    # SW4 normalizes its historical energy test by the third sample.
    x = [row[0] for row in actual][2:]
    y = [row[0] for row in reference][2:]
    if any(not math.isfinite(value) or value <= 0 for value in (*x, *y)):
        raise ValueError("Nonpositive or nonfinite supergrid energy")
    if any((b-a)/y[0] > 1e-10 for a, b in zip(y, y[1:])):
        raise ValueError("Archived FP64 energy fails the original positive-step check")
    excess = [(a-x[0])/x[0] - (b-y[0])/y[0] for a, b in zip(x, y)]
    # The deck uses a fixed end time and a uniform timestep. Use the schedule
    # rather than the rounded dt that appears in the startup log.
    short = max(1, round(SHORT_WINDOW_SECONDS * steps / duration))
    long = max(1, round(END_WINDOW_SECONDS * steps / duration))
    if 2*long > len(excess) or short < 2:
        raise ValueError("Insufficient energy samples to evaluate both windows")
    averaged = [math.fsum(excess[i:i+short])/short for i in range(len(excess)-short+1)]
    return (abs(x[0]-y[0])/y[0],
            max(abs(b-a) for a,b in zip(excess,excess[1:])),
            max(averaged)-min(averaged),
            (math.fsum(excess[-long:])-math.fsum(excess[:long]))/long)


def compare(actual, reference, steps, duration):
    offsets = measure(actual, reference, steps, duration)
    summary = ("initial scale={:.3f}, one step={:.3f}, half-second range={:.3f}, "
               "signed late-minus-early={:.3f} ppm").format(*(1e6*x for x in offsets))
    limits = (INITIAL_LIMIT, RAW_STEP_LIMIT, WINDOW_RANGE_LIMIT, DRIFT_LIMIT)
    if any(abs(value) > limit for value, limit in zip(offsets, limits)):
        raise ValueError("FP32 supergrid energy outside limits: " + summary)
    print("FP32 supergrid energy: " + summary)
