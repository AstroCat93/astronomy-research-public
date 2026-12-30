# Image model and numerical replay

## Input unit and support

One fixed trial comprises two sky sites and two groups of four Mount Lemmon 30 s exposures. In the first group the moving template is evaluated on site 1. The same site on the other night supplies its stationary-light check. Site 2 uses the reverse allocation. The native 9 × 9 pixel stamps at the two sites do not intersect. Motion within each night is supplied. No positions or rates are fitted to maximize the primary detection statistic.

The original transfer allocation excluded the 88 previously allocated products, nights and local sky neighborhoods, with a 1,100 arcsec neighborhood rule. It required calibrated G96 images and positive numeric MJD and MJDMID consistent within 1 s with the CATCH midpoint. The accepted sample used the supplied known-object ephemerides. CATCH locates coverage. Actual tests used calibrated pixels. The clock comparison is a consistency test of reported times, without independent absolute timing certification.

The detector masks an entire paired stamp for any nonfinite, nonpositive or ≥90%-saturation pixel at either end. No separate data-quality plane was available in these crops. Support requires three paired stamps per night. Translating the known geometry at 17 arcsec spacing gave disjoint sampled pixels per exposure after edge and overlap checks. Locations share calibration, seeing, image backgrounds and trial construction.

**Image preparation.** The original code estimates image sky by a median and scatter by 1.482602 times the median absolute deviation. It fits integrated Gaussian stars and requires at least three usable stellar fits per exposure. A two-night check requires at least three uniquely matched stars with median separation below 0.8 arcsec. Per-frame relative corrections use mutual nearest stars within 1.4 arcsec and a mean-subtracted translation. The scalar scatter is clipped to 0.055–0.35 arcsec and divided by 1.52 arcsec per pixel. Fewer than four matches use zero shift and a 0.15 arcsec scatter. The held seeing spanned approximately 1.99–3.22 arcsec.

An independent SEP pass on the original pixels flags a natural neighbor when an opposite-night peak ≥6 sky deviations falls within two stellar widths of either site in at least two frames on that side. “Clean” means this flag is absent. The original sky can contain real sources. Negative triggers measure contamination under defined control treatments, without a perfectly labeled empty-sky population.

## Reusing the detector on prepared stamps

[project.py](../src/project.py) is a short scalar implementation with no external dependencies. It supplies all five scores from registered stamps. It does not estimate the registration, extract stars or construct trajectories. The caller supplies eight `Frame` objects in chronological groups. Each contains

| Input | Convention |
|---|---|
| `stamps` | Two distinct sky-subtracted, flat 81-element sequences in ADU, x varying fastest |
| `fixed` | Two local centroids for steady light, measured from the central pixel, in x, y order |
| `moving` | Specified source centroid on that frame's active stamp, same local convention |
| `jacobian` | 2 × 2 map from local east and north displacements in arcsec to detector x and y in pixels |
| `sigma`, `sky_noise`, `gain` | Gaussian width before pixel integration in pixels, sky scatter in ADU, gain in electrons per ADU |
| `response`, `jitter` | ADU per common unit of flux and registration scatter in pixels |

Supply `None` for each unusable frame after checking both stamps in raw calibrated units. This step must precede sky subtraction. The original response was `10**(0.4*(MAGZP-25))`. Apply any relative registration correction consistently to the centroids. A caller with a suitably prepared sequence can use

```python
from src.project import evaluate

scores, branch = evaluate(frames)
```

No external images are required to reproduce the released tables. The release check compared this scalar routine to the earlier implementation on eight already measured known-control pairs, using the same prepared inputs. All 40 binary decisions and all reference bins agreed. The largest absolute score difference was below 9 × 10⁻¹⁴. [Stored differences](../data/image_crosscheck.csv) document the comparison. These are software checks on shared data.

## Scoring

Let `y` be sky-subtracted pixels divided by the per-frame sky scatter. Templates are integrated over pixels, scaled by response divided by sky scatter and made orthogonal to a constant and the two linear sky gradients in each stamp. Missing frames have zero weight. The following equations define the reference calculations.

* **K**, direct matched filter. For moving template `m`, use `dot(m,y) / sqrt(dot(m,m))`. This is a local fixed-trajectory implementation of the matched statistic in DEEP VI equations 1–5.
* **P**, point projection. Project `m` perpendicular to the centered steady template on each site, then apply K's normalization to the residual.
* **J**, sparse nonnegative scene. Each site has a 0.90 prior probability of no steady light. The remaining mass mixes a central PSF (0.50), eight alternatives (0.04 each) and a 1.7-width profile (0.18). Flux follows a 0.75/0.25 mixture of half-normal scales 9 and 100 in normalized units. Profile 16 fixed amplitudes including zero plus the nonnegative K and rescaled P estimates. For each amplitude, add the change in log stationary evidence to `a*K - a²/2`. Return the square root of twice the maximum. A full profile is used in the release. A historical shortcut could skip a threshold evaluation only if all template overlaps were nonnegative and the upper bound `max(0,K)` was safely below the cutoff.
* **D**, dense stationary scene. Each site has 49 signed, steady PSF templates at 1.52 arcsec spacing. With those columns in `A`, compute `r = m − A (AᵀA + λI)⁻¹ Aᵀm`. The ridge is the squared centered static norm divided by 225, with floor 10⁻¹². D is `dot(r,y)/sqrt(dot(r,m))`. Replacing the denominator with the residual norm would change the statistic.
* **W**, adaptive projection. The opposite-night score is the maximum standardized response over 25 steady templates at each site. W uses `T=r` at scores ≥3.5 and `T=m` otherwise. This choice is per site. For each selected template set `ψ=Tᵀy` and `φ=Tᵀm`. Write `V=φ+shot+response+registration`. Shot is the sum of `T² max(y−1,0)/(gain × sky_noise)`. Response is the sum over frames of `(0.03 T_frameᵀ y_frame)²`. Registration is the sum of squared framewise template-gradient responses scaled by that frame's jitter, in both axes.

The combined W signal is `z = sum(ψ φ/V) / sqrt(sum(φ²/V))`, with two terms per sum. For unit-normalized responses `u = ψ/sqrt(V)` let `B(u,t)` be the mean of `exp(u a − a²/2)` for half-normal amplitude `a` of scale `t`. The competing one-night likelihood is `L = 0.985 + 0.0075 [B(u₁,12) + B(u₂,12)]`. W is zero when `z ≤ 0` and otherwise `sqrt(max(0,z² − 2 log L))`. See [detector.py](../src/detector.py) for tail treatment. Data-dependent selection and variance preclude interpreting this as a calibrated normal deviate.

## Interventions and cutoffs

The same background and source draws were used for every detector. Movers and stars used five-point quadrature on each pixel axis, Moffat β = 3.5, a uniform ±5% width perturbation, 0.042 pixel jitter, 2% response scatter and Poisson noise. Injection occurred after calibration and initial masking. This omits raw detector transport and fresh saturation. Nominal strength 5 produced a median K increment around 4. Neither input setting is a measured limiting magnitude.

| Case | Added signal |
|---|---|
| `sky` | Nothing |
| `steady` | Centered steady point, nominal strength 12 |
| `crowd` | Steady neighbor at 0.25, 0.60, 1.0 or 1.45 seeing widths, strength 18, 45 or 90 |
| `crowdsteady` | Both steady components |
| `m5`, `m8` | Faint or stronger moving component |
| `crowd5`, `crowd8` | Corresponding mover and the same neighbor |
| `reverse` | Reversed motion control, strength 12 |
| `galaxy` | One broadened stationary profile, strength 24 |
| `correlated`, `corr5` | Repeated smoothed Gaussian background at 0.35 sky RMS, alone or with a faint mover |

The final four are diagnostics. All five methods use two thresholds selected by the maximum opposite-night score across both sites. The strict cut is applied **after** this common binning. The predeclared training rule capped each of the four primary negative counts per clean training field at the integer floor of 3%. Enumerate cuts between distinct score runs, with equal values inseparable. Among feasible pairs maximize the lesser faint recovery, total faint recovery and then total stronger recovery. Break ties by fewer negatives and earlier high-to-low cutoff indices.

Retrospective matching uses only held negatives to select two-bin cuts. Intersect attainable sky/steady count pairs at or below floor(5% × n). Maximize the smaller count, the sum, then the first count. For a tied pair favor more first-class and fewer second-class errors in the low bin. A zero minimum flags a degenerate comparison. Matching was repeated for the two neighbor negatives. Each setting has its own cutoffs. These calculations do not contribute to the 21 tests.

## Position and uncertainty

The first 48 eligible clean sites per group in radial order defined the position subset. At each night the original fitter shared a two-axis translation and flux across native frames. It profiled a plane per stamp with sky and estimated shot noise, used a bounded least-squares fit and rejected solver failures, excursions to 1.995 pixels or more on either axis in any frame, and nonpositive flux. A detection counted as localized only when both fits were accepted and both radial errors were ≤1.5 arcsec. No position fit changed the detection score.

For the primary paired comparisons, 121 occupied 68 arcsec blocks were resampled with replacement **within** field. Each draw carries all methods, both endpoints and the variable number of sites in each block. Recompute the pooled difference of counts divided by the pooled number of sites. The 2.5th and 97.5th percentiles use linear interpolation over 10,000 draws. Whole-field resampling used the subsequent stream, then each field was omitted in turn without refitting. [statistics.py](../src/statistics.py) regenerates the original NumPy PCG64 bounded draws from the recorded initial state for seed 307420. All 1,260,000 indices were checked against NumPy 2.3.5.

The intervals condition on these thresholds and fields. Neither image-level common effects nor uncertainty in the training populations is fully captured. No correction across exploratory effects makes them confirmatory.
