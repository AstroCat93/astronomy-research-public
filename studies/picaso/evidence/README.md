# Evidence fields

These are derived numerical records. Numbers are stored at calculation precision where available, while display tables round them. No file in this folder is a copy of the input spectra.

| File | How to read it |
|---|---|
| original.json | Each method is compared with native matrix (`factor`). `delta_b` and `delta_ll` are maxima in ppm and nats. The archived hashes identify the unbundled dense arrays. `times` records wall and CPU seconds, peak RSS in MiB, cache fills, hits and affinity. |
| repeat.json, clean.json | Same field units. The repeats compare with `direct`. `b`, `ll` and `q` are maximum absolute differences in depths, normalized log likelihoods and discrete node quantiles. `real_*` uses only the four observed-spectrum likelihoods. |
| stock-check.json | Each row refers to one of the five supported injection states at three amplitudes. The real score comparison crosses those 15 spectra with two covariance models and two masks. |
| controls.json | Maximum differences on regenerated controls, original 96-case API checks and measured solver costs. Family timing includes setup and integration, with common truth generation separate. The measured solvers failed universal convergence. |
| qualification.json | Sixty-four paired grid comparisons. `screen` records the archived fit and boundary decision. The other fields permit rechecking convergence. |
| family.json | 96 prior coordinates `x` in water, methane, grey order and integer model labels. Class ID is four times the inversion indicator plus the haze index. Each strategy array holds the 5th and 95th percentiles for water and methane. `ok` applies to mixture convergence. `evidence` is the 8 × 2 × 96 component check. |
| design.json | 192 prior coordinates and labels, 128 main then 64 stress cases. `mom` contains mean and SD, `q` endpoints, `prob` class probabilities, `pred` held contrast CDFs and `score` the joint held log score. Order is initial only, C, H, P. `fish` contains local scores. `big` and `small` are the four forecast component gains with 2,048 and 512 resampled points. `actions` are zero-based choices among C, H, P for Fisher determinant, Fisher methane, and the two sample sizes. |
| overview.png | Generated from these records using `figure.py`. |

Full-precision agreement requires the same numerical stack. Input hashes are strict. Reproduction checks use scientific tolerances for floating-point operations. Do not expect identical wall times.
