# Two FP32 comparisons in the legacy runner

Run these fixtures through the existing `pytest/test_sw4.py` entry point. The
FP32 comparisons apply to `meshrefine/refine-att-1.in` and
`hdf5/loh1-h100-mr-hdf5-1.in`. The runner reads the wavefield width and MPI
rank count in the solver log. `level2_fp32_anchors.json` identifies the saved
FP64 pair by FP32 executable SHA-256, rank count and fixture hashes. It records
the jobs and binary hashes used to obtain the baseline. To qualify a rebuilt
binary, verify a matching FP64 result at the original limit and review the new
pair before adding it. The comparison reads the saved numbers from the table.

* At 1 s, compare each of the two final attenuation error norms against both
  the original reference and the matching archived FP64 value. The allowed
  ratio is from 2^(−1/32) through 2^(1/32), inclusive. The exact-solution peak
  uses the original relative tolerance.
* Compare each LOH1 receiver component to the original text record at the
  same sample indices. The recorded FP64 samples match those references. The
  Gaussian moment-rate convention makes the stored field a velocity for this
  fixture, in m/s. Require relative L2 and peak-normalized maximum errors of
  at most 10 ppm, maximum absolute error of at most 100 µm/s over all 269
  samples, and at most 10 µm/s over samples 242–268. A zero reference uses the
  original absolute tolerance.
* For the two cycle-268 velocity images, compare surface magnitude and
  vertical-plane Y velocity to the original binary planes. Require matching
  plane, mode, coordinates, grid and patch dimensions, matching time within
  10 µs, finite arrays and a nonzero reference peak. Require the maximum
  absolute difference divided by the original image peak to be at most
  30 ppm for each image. A missing image fails the case. The original
  image rule applies to FP64 and all other images, and SSI uses the
  original comparisons.

## Register a rebuilt binary from saved comparisons

The shipped JSON still selects the original archived pairs. To add a pair
locally, prepare a reviewed provenance JSON with this layout. Paths resolve
relative to that evidence file.

```json
{
  "backend": "unified-cuda",
  "ranks": 1,
  "build_inputs": {"path": "build-inputs.sha256", "sha256": "<digest>"},
  "single": {
    "binary": {"path": "fp32/sw4", "sha256": "<digest>"},
    "refine": {"directory": "fp32/refine", "log_sha256": "<digest>"},
    "loh1": {"directory": "fp32/loh", "log_sha256": "<digest>"}
  },
  "double": {
    "binary": {"path": "fp64/sw4", "sha256": "<digest>"},
    "refine": {"directory": "fp64/refine", "log_sha256": "<digest>"},
    "loh1": {"directory": "fp64/loh", "log_sha256": "<digest>"}
  }
}
```

Review the launch records to associate each archive with its executable.
The build-input manifest should pin their shared source, backend, compiler,
libraries and build flags, aside from the precision selector. The command
checks the binary, manifest and run-log hashes, the runtime width, ranks and
completion, and the exact archived inputs. It reproduces the original FP64
attenuation and HDF5 checks and requires the saved FP64 station samples to
equal the fixed text samples. Each archive directory contains its exact
input deck, `run.log` and original outputs. LOH1 also needs `stations.h5`.

Run `python pytest/register_level2_fp32.py reviewed-pair.json local-anchor.json`.
Then pass `--fp32-anchor /path/to/local-anchor.json` to the ordinary test
runner. It accepts the registered executable and ranks with the immutable
fixture hashes. The runner reads the reviewed reference values from JSON.
Only trusted local registrations should be used, just as with changes to a
checked-in baseline. A solver without a runtime width marker uses the
original comparison. A new hash with a four-byte marker requires its own
registration. The registration command reads completed archives without
launching the tests.
