# Validation record

## What was repeated

All checks below were run on Linux x86-64 using a fresh installation of the versions in `requirements.txt`. The test machine reported an AMD EPYC 9V74. All thread limits for the timing arms were one. This is a repeat by the study team on the same CPU family. It is independent of saved numerical answers, with the exception of the explicitly identified archival checks.

| Check | Result |
|---|---|
| Original numerical replays | All three archived offline suites passed. They included Gaussian checks, selected integrals, decision and convergence checks. Original large physical calculations were run once. |
| Public inputs | Rebuilt both PICASO databases from separately retained, verified slices, matching NASA CSV files and 11 reference files. Verified all 336 molecular rows including SQL readback. |
| Layout and rejection | Three local HDF5 round trips passed. A changed last value in each species' selected section was rejected. Original remote HDF5 containers were not fetched afresh. |
| Independent reduced run | 6,825 states, 105 gas states, 65 amplitudes each. First, clean processes with retained database and injections. Second, the release code in a fresh directory with rebuilt databases and regenerated injections. |
| Forward controls | Six native and binned injection spectra matched the archived arrays bit for bit. Tested the opt-in helper on 15 grey spectra including an inversion using the public PICASO API. A non-grey sweep was refused by the study adapter. |
| Mie and extended controls | The family development controls, four weak-inversion controls and all eight extended design controls were regenerated. The tested spectral arrays matched the archived controls exactly. Design smoke tests passed, including independent Gaussian scores and flat-prior checks. |
| Contribution | Applied the two-file patch with Git to a disposable copy of the installed 4.1 package tree. Verified byte identity of the added helper. All three unit tests passed both from this study and against the patched copy. The installed dependency remained unmodified. |

### Full-size historical comparison

See [original.json](evidence/original.json) for raw timing components, SHA-256 array digests and comparisons. The common comparator for this **original** numerical check was the native matrix implementation, including identical channel weights. Each arm created 52,410,150 channel depths and 8,221,200 normalized log likelihoods. The largest deviations against native matrix were 4.37 × 10⁻¹¹ ppm and 1.28 × 10⁻¹¹ nat. Direct and channel-first were each compared against that common reference. Discrete central 68% and 90% endpoints for the four grid coordinates were identical. Maximum posterior mean discrepancy was below 10⁻¹² fitted SD. The fifth, Gaussian offset coordinate contributes analytically to the moments.

The archived tests required absolute depth and log-likelihood error ≤10⁻⁶, mean and relative standard-deviation errors ≤10⁻⁷, evidence and predictive log-score differences ≤10⁻⁶ nat, and matching summary checks. Cold gain over direct had to exceed 1.25×. The 1.22× ratio against native matrix is descriptive. No prior incremental-optimization decision was reopened.

**Time accounting.** Each arm started in a new process with a fresh Numba cache. The internal clock started before scientific imports. Cold includes imports, stock setup, one extra call on a development column, observation checks, all physical evaluations, all 16 fits, selected independent Gaussian calculations, quantiles and summary writes. The interpolation key is cleared for the sweep. Warm is the portion after the first call, including the inputs. Original startup through the extra call took 13.08, 14.85 and 15.33 s for direct, native and channel-first. The large diagnostic arrays were exported afterward in 0.14, 0.23 and 0.17 s. A common paired audit took 5.66 s. Installation, acquiring data, assembling databases, generating test observations, shell launch/exit and the common post-run audit are excluded from the ratios. There was no hardware isolation beyond thread and CPU affinity limits. Some original workers ran concurrently on separate cores. Shared filesystem and machine load affect the numbers.

### Release checks on the smaller workload

Both repeats use the original priors, 256 layers, 7,712 native points, 102 channels, 82-bin subset, six simulations and two retrospective likelihood models. Only the T₀, water and methane quadrature orders shrink to 3, 5 and 7. The run is useful for checking equality, not for estimating convergence. The [first](evidence/repeat.json) and [clean](evidence/clean.json) records include CPU and peak memory for each arm.

| Repeat | Direct s | Native s | Channel-first s | Direct / channel | Native / channel |
|---|---:|---:|---:|---:|---:|
| Retained inputs, cold | 94.88 | 28.37 | 25.58 | 3.71× | 1.11× |
| Retained inputs, warm | 65.32 | 7.11 | 6.54 | 9.99× | 1.09× |
| Regenerated inputs, cold | 88.01 | 31.59 | 28.69 | 3.07× | 1.10× |
| Regenerated inputs, warm | 65.08 | 6.90 | 8.82 | 7.38× | 0.78× |

One native warm run was faster than channel-first. In the two repeat runs, peak RSS was 568–584 MiB. Single trials are sensitive to cache and host conditions. The first repeat used the archived module tree with the same comparison driver. The second exercised the trimmed public tree, starting from externally supplied subsets. The most expensive original timing and the 96- and 192-case physical banks were not regenerated in this packaging pass.

The [comparison driver](compare.py) uses direct as the repeat comparator. For channel-first it found maxima of 3.64 × 10⁻¹¹ ppm, 1.10 × 10⁻¹¹ nat and zero discrete endpoint difference. The maximum real-spectrum log-likelihood error was 7.28 × 10⁻¹² nat across 27,300 paired evaluations. All four best grid indices agreed. The maximum real-data log-evidence discrepancy was 3.42 × 10⁻¹³ nat and posterior means agreed within 1.02 × 10⁻¹³ fitted SD. Both repeats gave the same discrepancies. The two covariance choices and two channel masks reuse one spectrum.

Separately, [stock.py](stock.py) compares linear channel integration on **unmodified PICASO spectra** with the review helper. On 15 spectra the maximum channel difference was 2.92 × 10⁻¹¹ ppm. Applying the same public spectrum and covariance/mask combinations gave 60 matched direct Gaussian comparisons with maximum difference 2.17 × 10⁻¹² nat. This is a spot check. No stock 513,825-call run was attempted. The optional helper performs the final contraction alone. Timing refers to the study implementations, which already have the prepared arrays.

### Qualification and inference limits

The separate 64-case check evaluates central 68% and 90% endpoints under a within-cell prior-mass convention rather than discrete coordinate quantiles. It checks both masks, means ≤0.10 fitted SD, widths within 5%, endpoints ≤0.20 SD, evidence and held score within 0.10 nat, spectral predictions within 0.10 marginal error and held widths within 5%. Of 64 independent simulations, 46 failed at least one condition. The additional screen uses minimum deviance ≤145.789, held quadratic ≤45.315 and no more than half the probability in any outer 5% prior strip. Only 16 passed both stages. The public archive contains error metrics and screening flags, without a full posterior cube.

The [96-case evidence](evidence/family.json) retains the truths, class indices, intervals and numerical decisions. The SMC and quadrature times in [controls.json](evidence/controls.json) are descriptive. The algorithms used different numbers of states and did not universally converge. The [192-case evidence](evidence/design.json) retains simulation truths and derived summaries, candidate scores and decisions. The audit recomputes the action choices and paired bootstrap from those fields. The full convergence comparisons require regeneration. See [the original design accounting](prospect/OUTCOME.md).

### Remaining limits

- Public checksums pin dynamic archive records and the exact molecular slices that were used. Continued byte-for-byte availability at their URLs has not been established. No reader is required to download data for the offline audit.
- The original grid, the full simulated cohorts and their runtime variability still need independent, full-scale replication. The original offline audit scripts were run against retained records. The public bundle provides a smaller evidence audit plus physical reconstruction code.
- The optional contribution changes no upstream entry point. The complete upstream test suite, a clean Git checkout of the source tag, other BLAS/CPU combinations and other PICASO releases were not tested. The package emits optional Vega-library and upstream syntax warnings in this environment. The supplied analytic stellar input does not call Vega photometry.
- Run scripts intentionally retain development feasibility cutoffs. The family pilot requires a projected physical cost below 4,500 s, the design pilot below 3,000 s and the timing driver caps the forward stage at 10,800 s. The original timing cap was 7,500 s. These cutoffs control resource use. A failed feasibility check supplies no new validation result.
- This is a numerical reproduction package. It does not establish chemical abundances, a science-grade emulator, real inter-visit covariance or a telescope proposal.
