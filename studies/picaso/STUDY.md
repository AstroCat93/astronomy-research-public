# Faster conditional spectra, uncertain atmospheric conclusions

## 1. Exact reuse at fixed gas state

All three implementations use the same PICASO 4.1 inputs and discrete transmission physics. A gas state fixes the temperature profile, chemistry, pressure grid, geometry and stellar radius. Let G be the matrix of natural log gas transmission, a the vector of slant optical depths per unit grey amplitude, v the annular depth weights in ppm and W a fixed linear channel response. The grey amplitude k changes no other quantity. For multiple k, define B[k,i] = v[i] exp(−k a[i]).

```text
direct         W [base − Σᵢ vᵢ expm1(Gᵢλ − k aᵢ)]
native matrix  W [base + Σᵢ vᵢ − (B exp(G))ₖλ]
channel first  (base + Σᵢ vᵢ) W₁ − B (W exp(G)ᵀ)ᵀ
```

Here W₁ means W applied to a vector of ones. The first two expressions show W acting on each spectrum. The third writes all spectra as rows. The identity changes the order of linear sums after exponentiation. It is exact in real arithmetic. Floating-point summation order changes. No opacity averaging, wavelength thinning or emulator is involved.

The control already shares the costly gas and aerosol slant calculation, interpolation, hydrostatic state and geometry within each sweep. It loops over amplitudes using a reusable array, vectorized expm1 and a matrix-vector reduction. The first gain comes from factoring transmission and multiplying matrices. The smaller additional gain comes from applying channels first.

| Historical run | Cold s | Warm s | Forward s | Inference s | CPU s | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| Direct reduction | 4,776.09 | 4,763.02 | 4,746.14 | 16.80 | 4,761.37 | 2,170 |
| Native matrix | 540.89 | 526.04 | 508.83 | 17.11 | 540.78 | 2,195 |
| Channel first | 444.14 | 428.80 | 409.59 | 19.14 | 443.73 | 2,197 |

The 10.75× cold ratio is 4,776.0922 / 444.1353. Native matrix alone gave 8.83× against direct. The incremental channel-first ratio was 1.22×. These are single measurements of the fixed 513,825-state workload, with no repeated-run confidence interval. Two smaller repeat runs yielded different ratios, including one reversal against native matrix after warm-up. See [validation](VALIDATION.md).

### What was integrated

- A 256-layer hydrostatic column from 10⁻⁵ to 0.4 bar, reference radius 1.25 Jupiter radii at 0.4 bar, mass 0.281 Jupiter masses and stellar radius 0.939 solar radii. A 5,485 K Planck spectrum supplies the stellar setup. CO₂ is fixed at 10⁻⁴. Remaining gas after trace species is 85% H₂ and 15% He. CIA and Rayleigh terms are included.
- Independent uniform coordinates T₀ in [815, 1,030] K, log₁₀ H₂O in [−3.65, −1.85], log₁₀ CH₄ in [−8, −3.2] and log₁₀ grey mass opacity in [−5, −0.30] in cm²/g. T = T₀ + 104(u − 0.5) K, with u normalized log pressure. The grey component applies at p ≥ 0.3 mbar.
- Positive Gauss–Legendre grids of 15 × 17 × 31 gas states and 65 grey amplitudes give 7,905 gas paths and 513,825 spectra. Each spectrum integrates all 7,712 retained native wavenumbers into 102 interior Ahrer et al. NIRCam channels. The response integrates the linear interpolant over each wavelength bin. There is no throughput or line-spread fit.
- A Gaussian additive depth offset with SD 750 ppm is eliminated exactly by adding 750² to every covariance entry. The diagonal case uses the tabulated errors. An illustrative stress covariance is σᵢσⱼ(0.65 δᵢⱼ + 0.25 × 0.6^|i−j| + 0.10). This covariance is assumed.
- One common forward grid serves six fixed simulations and two likelihoods on the same archival WASP-39 b spectrum. Each is fitted with all 102 bins and with 82 bins, excluding 2.64–2.79 and 3.25–3.40 µm. The resulting 16 integrations share the grid. The simulations include an inversion and an extra opacity proportional to wavenumber to the fourth power. The latter is a stress case separate from the Mie experiment below.

The same solver, prior and masks are essential for a meaningful timing comparison. Search over arbitrary continuous states may have little opportunity to reuse a gas column across 65 amplitudes. **There is no measured full retrieval or sampler speed factor here.**

A separate 64-atmosphere prior-predictive test compared 11 × 13 × 23 × 49 with 15 × 17 × 31 × 65. Only 18 passed the convergence tests. Just 16 also passed the fit and boundary screen. Thus the finite grid is useful for testing numerical parity but often too coarse for continuous inference. An adequate residual alone cannot establish the correct physics.

## 2. Haze and thermal uncertainty

A fresh set of 96 synthetic transmission experiments used a narrower conditional prior, with T₀ fixed at 927.35 K. The eight hypotheses cross two temperature shapes with four particle mass fractions. One temperature profile adds a localized 130 K upper inversion. The aerosol prior assigns 1/2 probability to zero haze and 1/6 each to 10⁻⁹, 7.5 × 10⁻⁵ and 5 × 10⁻⁴. The reference particles are ideal 0.225 µm spheres with index 1.55 − 0.001i and density 2.5 g/cm³. PICASO receives the physical extinction and scattering table. Both temperature shapes retain the grey component.

The prior intervals for log₁₀ water, methane and grey opacity are [−3.35, −2.15], [−8, −5.8] and [−3.8, −1.4]. The central 90% intervals below come from the finer of two positive quadrature orders. A separate tempered SMC calculation with eight 256-particle replicates checks the integrals. See the [protocol](mix/PLAN.md) and [method](mix/METHOD.md).

| Model | Water hits / 96 | Methane hits / 96 | Median width, water / methane (dex) |
|---|---:|---:|---:|
| Grey only, fixed slope | 71 | 80 | 0.432 / 1.168 |
| Grey only, both thermal shapes | 70 | 85 | 0.431 / 1.254 |
| Select highest posterior model | 89 | 84 | 0.471 / 1.286 |
| Average all eight | 89 | 85 | 0.475 / 1.300 |
| Average all eight, SMC check | 89 | 84 | 0.472 / 1.304 |

**Methane was the primary test.** Averaging gained six hits and lost one against the fixed slope. Exact two-sided paired p = 0.125. The predefined criterion required both a gain of at least five percentage points and p < 0.05. The numerical and width checks do not rescue that failure. The 95% Wilson interval for 85/96 is 80.6–93.5%.

**Water was secondary.** Averaging gained 19 hits and lost one, unadjusted paired p = 0.0000401. Coverage for the two larger haze loadings rose from 7/28 to 25/28. At zero or trace loading both methods covered 64/68. Overall 89/96 gives a 95% Wilson interval of 85.7–96.4%. The mixture used wider intervals. The fixed-slope comparison also changes thermal flexibility. The two-shape grey control and the tie with model selection point to the importance of including haze in this simulation. They do not establish that averaging is preferable.

Ninety of 96 mixtures and 1,510 of 1,536 component-by-mask evidence checks met numerical criteria. All 96 cases remain in the table. The checks use shared simulated observations and common priors. Different integration algorithms do not create extra independent trials. No timing ratio is assigned to the two inference schemes.

## 3. Choosing an additional spectrum

A separate study used 128 new simulations from the specified family and 64 under mismatch. The initial NIRCam observation and every follow-up depth are simulated. Real published bin locations and marginal error patterns set the measurement scale. There are 107 NIRCam bins, 344 NIRSpec G395H bins and 118 contiguous red PRISM bins inside the retained opacity support. We equalized the sum of inverse marginal variances before correlations and offsets. Detector noise includes an adjacent-bin correlation of 0.25 and a separate common Gaussian offset. **This budget does not equalize photons, overheads or exposure time.**

The decision uses the initial spectrum only. It chooses one complete option by maximizing forecast linear reduction in standardized squared error, averaged over the discrete posterior. The loss weights methane, water, substantial haze and inversion by 0.50, 0.20, 0.15 and 0.15. This Bayes-linear approximation need not match realized nonlinear utility. The Fisher policies are local implementations under the highest-mass model. See [design](prospect/PLAN.md), [method](prospect/METHOD.md) and [costs](prospect/OUTCOME.md).

| Second measurement rule | Mean loss | Adaptive minus rule, paired 95% interval |
|---|---:|---:|
| Repeat NIRCam | 0.35961 | −0.06822 to +0.03917 |
| G395H | 0.34512 | −0.00997 to +0.01119 |
| Red PRISM | 0.31058 | −0.01687 to +0.08469 |
| Local Fisher determinant | 0.33341 | −0.00743 to +0.03335 |
| Local Fisher methane variance | 0.35961 | −0.06822 to +0.03917 |
| Adaptive Bayes-linear | 0.34554 | Reference |

The rule chose NIRCam, G395H and PRISM 8, 111 and 9 times. Against red PRISM, the observed loss difference was +0.03496. All five paired 10,000-resample intervals included zero. None established the required 5% reduction with upper limit below zero. All cases passed the two-grid check for this narrower task. Adaptive intervals covered 115/128 water truths and 116/128 methane truths.

Under altered grain size, loading, temperature and CO₂, mean water interval width shrank by 34.9% relative to the initial spectrum alone. Only 50/64 water truths were inside those nominal 90% intervals, even though the held joint log score improved by 0.162 nat on average. More precise intervals and better prediction can coexist with bias.

## Questions left open

1. At what batch size and channel density does the native product beat channel-first on other BLAS implementations?
2. Would the water result persist with uncertain grain composition, continuous thermal structure and a broader gas inventory?
3. Would a nonlinear decision rule still fail when matched by a verified exposure model and measured covariance?

The simulations share one restricted physical model and specific error assumptions. The retrospective spectrum checks arithmetic only. No measured abundance, detection or observing recommendation follows.
