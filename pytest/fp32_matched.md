# Matched single-precision Level 2 checks

Use the normal Level 2 runner with --fp32-reference DIRECTORY to enable the
matched checks below. Put the reviewed FP64 solver stdout at GROUP/CASE.out
and the solver result at GROUP/CASE/RESULT. Collect the split Developer CPU
archives into this layout before use. The branch manifest records SHA-256
hashes of the input deck, FP64 result, FP64 stdout and, for analytic cases,
stored legacy result, in that order. The runner also checks reported precision,
completion, time-step count, clock and MPI layout. Some Cartesian cases report
rank and thread counts without MPI dimensions. GPU logs report device
assignments. Use the backend and launch settings of the archived pair.

| Cases | Checks with a four-byte wavefield |
| --- | --- |
| flat-twi, gauss-twi, gauss-sg-mr, gausshill-el, gausshill-att, refine-att-2nd, levels 1 and 2 | Both error norms for every field must be 90–110% of matched FP64. Preserve the exact-solution peak bound. Require order ≥3.5 on the resolved fourth-order fixtures. For gauss-twi and refine-att-2nd, use the matched order minus log2(1.10/0.90), the worst order change implied by the paired endpoint bounds. |
| tw-att-1 and tw-topo-att-1 | Same paired norm and exact-solution peak checks for both fields. |
| lamb-1/2/3 | Same paired endpoint error bounds and matched order allowance. Check relative L2 of each scalar error-norm history to 10%. Retain the stored final time and exact-solution peak bounds. |
| 50 s energy-nomr-2nd-1 and energy-mr-4th-1 | Bound each normalized absolute step and every signed interval of excess over FP64 to 1e-8. Reject sustained positive growth. |
| 100 s curved energy-1 | Apply the Unified signed energy limits. Bound absolute steps, excess gain and excess change over up to 1 s to 1e-8. Bound excess loss to 2^-24 and reject sustained positive growth. |

Energy comparisons normalize each history by its own third sample. A supplied
FP64 energy control must also meet the 1e-10 absolute normalized step bound.
The two 50 s gates retain sensitivity to both growth and loss. The 10% analytic
bounds apply to the enumerated pre-floor cases. Near the FP32 floor, ratios to
some very small FP64 norms cease to diagnose accuracy.

The reviewed archives come from the matched Perlmutter Developer CPU, RAJA
CUDA and Unified CPU/CUDA Level 2 runs. The default runner and FP64 criteria
are unchanged. All other cases continue through their existing comparisons.
The explicit matched FP32 runner returns failure if any checked case fails.
A missing or mismatched archived control causes failure. A new FP64 archive
requires review before adding its hashes to the manifest.

## LOH1 material conversion and restart

Run the baseline HDF5, Sfile and restart phases in that order in the same
FP32 invocation. The baseline must first pass the existing FP32 LOH1 checks.
Sfile then requires identical receiver and image data and metadata relative
to that baseline. Restart requires the same output as the continuous Sfile
phase and confirmation that it read the fresh four-byte cycle-200 checkpoint.
Where the Sfile and restart fixtures write a smaller SSI region, compare its
entire history to the same physical subset of the baseline. The RAJA Sfile
and restart fixtures do not write SSI. They must preserve the baseline SSI
output unchanged. Generated wall-clock creation strings are excluded from
identity comparisons.

## Compact isotropic point-source checks

The three pointsource-sg levels require the matched FP64 peak and volume L2
errors to agree within 10% at the final time. The relative L2 difference in
each error-norm history must also be at most 10%. The full schedules must
match, and convergence order can differ from the FP64 order by at most
log2(1.10/0.90). The analytic peak must be zero at 2.5 s, after the compact
P pulse has left the scored unstretched region. Apply these checks only to the
pinned fixture decks. Retain the original FP64 checks.

## Finest Gauss hill fields

The explicit --fp32-reference mode applies the existing fourfold refinement
gate to gausshill-el-3 and gausshill-att-3. It requires the same-configuration
level-2 pair, the reviewed FP64 endpoint fields and fresh FP32 endpoint
fields. Peak and volume L2 are measured on identical owned indices using
the FP64 h³ or Jacobian weights. Native and common-reference FP32 errors
must be at most one quarter of the preceding FP64 analytic error. The
FP32–FP64 field gap must also fit that budget after subtracting the finest
FP64 error. The attenuation case checks both displacement and memory.

Build the solver normally and keep its original binary. Create a test-only
observer binary with these commands from the repository root:

    python pytest/link_fp32_fields.py BUILD_DIRECTORY observed/sw4
    python pytest/link_fp32_fields.py OPTIMIZE_DIRECTORY observed/sw4 --make-log BUILD_LOG

Use the first command for Ninja with compile commands enabled, or the
second with the complete Make compilation and link log. The linker checks
that an unmodified relink reproduces the source executable before inserting
the observer. Pass -d observed and the reviewed --fp32-reference directory
to the normal runner. Include the matching FP64 fields in each finest
case directory under fields/. Re-register the observed binary for the
existing LOH1 and attenuation anchor checks if running the entire suite
with that executable. The FP64 path still runs the original checks.

## Other manufactured field checks

The reviewed Level 2 matrix also checks flat-twi-3, gauss-twi-3,
gauss-sg-mr-3, refine-el-1/2, refine-att-2, tw-att-2/3 and tw-topo-att-2/3
with matched endpoint fields. For refine-att-2,
tw-att-2 and tw-topo-att-2, require the same fourfold reduction relative
to the preceding FP64 error. Use the verified pair or the reviewed
archived preceding-level FP64 error.

For the other seven fixtures, use the broader practical accuracy target
of 0.01% of each field's exact peak or volume L2 as the maximum FP32–FP64
gap. Apply the same absolute allowance to the baseline FP64 analytic error
when scoring the FP32 field. Allow at most 10 ppm disagreement between
the precisions' reference fields on that same scale. This budget stays
finite where FP64 discretization error is very small. It applies to
displacement and each configured attenuation field independently and
requires matched coordinates, clocks and ownership. Existing pre-floor
convergence checks still apply. The standard FP64 comparators are unchanged.

## GeoDyn coupling

The matched FP32 mode runs the original WHI generator and verifies that its
six boundary faces match the reviewed FP64 fixture. It checks the shape,
time metadata and each face and component, with 100 ppm peak and relative
L2 limits for active components and a 10 μm/s absolute limit for near-zero
components (reference peak at most 0.1 m/s). The coupled run must use the
same generated stream and match the reviewed MPI layout, clock and station
metadata. Both generator and consumer fixtures use the moment-rate LOH1
source. The displacement-labeled records represent physical velocity here.

Coupled receivers use the same 100 ppm active-channel and 10 μm/s
near-zero tests, plus a 100 μm/s full-record cap. The reviewed Unified CUDA
FP32 fixture uses 110 μm/s for this cap when the run log identifies CUDA.
The matched archive and the runtime marker must both identify CUDA.
The final 10% has separate pointwise and signed mean checks. These use
the greater of 10 μm/s or 0.1% of the reference tail peak for the
pointwise error and the greater of 10 μm/s or 100 ppm for the signed
mean difference. This retains 10 μm/s protection when little motion
remains and accommodates an energetic late window. FP64 still uses the
original GeoDyn comparison.

## Stretched Cartesian energy

The matched FP32 mode checks the two 50 s fixtures energy-mr-sg-order2-1
and energy-mr-sg-order4-1 against the corresponding reviewed FP64 log.
It requires the exact deck and FP64 archive hashes, matched clock and
MPI layout, four-byte wavefields and a complete positive finite series.
Both histories use their own third sample as the normalization and
the third FP32 energy must agree with the FP64 value within 100 ppm.

Use three absolute limits on the signed, normalized FP32 minus FP64
history. The largest raw one-step change is limited to 200 ppm. The
range of a rolling half-second mean is limited to 50 ppm. The final
five-second mean minus the initial five-second mean is limited to 25 ppm
in either direction. The windows contain the nearest whole number of
cycles for each matched 50 s deck.

The raw allowance is deliberately wider because the global diagnostic
takes a second difference of three stored time levels with large
corner weights. An earlier measurement-only FP32 rounding control
produced a 117 ppm one-step change. The half-second and five-second
limits keep tighter checks on sustained changes and drift. These
are test-specific bounds on normalized energy. They do not bound
local displacement error or guarantee detection of a 100 ppm error
confined to one sample. Archived perturbations of both signs tested
the one-step, sustained and drift checks independently. Without
--fp32-reference the original signed positive-step test is used,
as it is for all FP64 runs.
