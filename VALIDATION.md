# What a clean checkout verifies

**Integration check · 30 December 2026 UTC.** Use a fresh copy and keep Python assertions enabled. The root command verifies exact file bytes against the root and study manifests. It is an integrity check on the listed files, without an external signature. The integration audit separately checked tree membership, permissions, archive contents and study provenance.

## Run locally

```sh
python3 -I -B verify.py
python3 -I -B verify.py --replay
```

The replay needs Python 3.12, NumPy and SciPy. It does not install packages or contact archives. These integration checks used Linux, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Git 2.56.1. Use an isolated environment. PICASO's original physical calculations had a [separately pinned environment](studies/picaso/requirements.txt). The study instructions distinguish original calculations, historical repetitions and the smaller evidence audit.

For the optional comparison with the pinned LUTRA modules, put the absolute path to a permitted external checkout in the shell variable `LUTRA_ROOT`. Both required files and hashes appear in the [source notice](studies/lutra/NOTICE.md). Install the study's numerical dependencies in an isolated environment first. This comparison uses temporary copies, standard local Git patch checks and an isolated import.

```sh
python3 -I -B verify.py --lutra-source "$LUTRA_ROOT"
```

The passing software checks below include experiments whose scientific requirements **failed**. No filters were refitted on those results. No new search, observing program or discovery assessment is part of this replay.

## Catalina

The [21 criteria](studies/catalina/docs/checks.md) were assessed on 40 exposures, five two-night groups and two known bodies, using separate training exposures. Eleven software tests and 135,745 score comparisons passed with zero changed decisions. The full comparison starts with coordinate-free template products. Later experiments use reduced outcome tables and stored summaries.

| Faint injections, per 1,589 sites | Adaptive W | Dense D | W − D in percentage points, 95% paired block interval |
| --- | ---: | ---: | ---: |
| Clean | 1,387 | 1,331 | +3.52 [1.62, 5.47] |
| With a planted star | 1,252 | 1,188 | +4.03 [1.91, 6.14] |

These are descriptive, fixed-cutoff comparisons with unequal realized false-trigger rates. The prespecified comparison used sparse J. Original-sky triggers numbered 21 for W and 69 for D. Extended stationary profiles reversed the ranking, 108 versus 51. Among 240 faint injections near stars, W detected 191 and only 75 met both position checks. The [failure record](studies/catalina/docs/followups.md) includes an earlier 1/6 result and subsequent 31/33, 31/40 and 13/16 outcomes. Deep reference subtraction stopped on repeated stellar residuals before a moving-source validation. These limits prevent a survey efficiency or reporting-quality astrometry claim.

## PICASO

The offline audit verifies stored timing arithmetic, convergence decisions, simulated coverage and policy loss. Three optional helper tests check direct numerical equivalence, input rejection and limiting cases. The historical cold timings refer to one CPU thread and a shared 513,825-state grid. The channel-first calculation took 444.14 s.

| Historical comparator | Seconds | Comparator time / channel-first time |
| --- | ---: | ---: |
| Direct shared-path reduction | 4,776.09 | **10.75×** |
| Native matrix evaluation | 540.89 | **1.22×** |

These single measurements have no repeated-run timing interval. On one smaller warm workload, native took 6.90 s and channel-first took 8.82 s. No general retrieval speed follows. Just 18/64 separate cases met the grid convergence checks and 16/64 also passed the screen. The primary methane coverage test failed (six gains, one loss, paired p = 0.125). The water result was secondary. The adaptive observing criterion failed. The [historical validation record](studies/picaso/VALIDATION.md) describes real-spectrum parity and the resource limits. Integration replay did not regenerate spectra, timings or the full physical banks.

## LUTRA

The default rational check yields a raw residual of 3/256 and a scaled score of 3/4, versus zero after the matrix contraction. The separate isolated test used the pinned source with Astropy 8.0.3 and scikit-learn 1.8.0 in addition to the common numerical libraries. It omitted the same unused `photutils.detection` import from both temporary copies. The original repeated-source test failed as expected at 0.75. The local change produced approximately 1.14 × 10⁻¹⁶ and preserved the expected +0.5 off-center response.

A separate counts-normalized input of [7, −9] returned [7, −1.8]. That discrepancy remains open. Neither the full upstream suite nor the performance on observational data was established here.
