# Where steady-light suppression helps in two-night asteroid detection

*Catalina moving-source control study · 30 December 2026 · v1.0*

## Finding

A detector that uses the opposite night to decide where to suppress stationary light recovered **1,252 of 1,589** faint injections near planted stars. Always fitting a dense stationary scene recovered **1,188**. The net gain was 64 recoveries, **4.03 percentage points**. In the same positions, the adaptive method lost 95 recoveries found by the dense baseline and gained 159 that the baseline missed. The result concerns detecting a signal along a supplied motion pattern.

## Design

The experiment used real calibrated images from the Catalina Sky Survey's Mount Lemmon telescope, observatory G96. Each group has four 30-second exposures on each of two dates. Twenty-four exposures in three Varuna groups supplied calibration. Forty additional exposures in five spatially separate groups supplied the held test. Three groups used 2002 UX25 and two used Orcus. All five named control pairs were recovered at the supplied positions. Their nightly free-fit radial separations from the supplied predictions ranged from 0.023 to 0.125 arcsec.

Fifteen of 1,668 potential off-source locations failed the image-support rule. The remaining 1,653 included 64 with natural neighbors. The primary comparison used the other 1,589. Each comparator saw the same pixels, realistic point-source injections, injected photon noise and neighboring light. A strength of 5 or 8 specifies the nominal template amplitude before PSF mismatch, jitter and counting noise. These settings do not give a magnitude limit or Gaussian significance.

**W** chooses a dense stationary-scene projection only where the opposite night's image supports it. It accounts for source noise, registration and throughput scatter, and penalizes a signal dominated by one night. **D** projects the same scene at both sites. **J**, the prespecified paired comparator, marginalizes sparse nonnegative stationary light. The other comparators are a direct fixed-trajectory matched filter **K** and a two-point projection **P**. These are local implementations. The benchmark makes no performance comparison with a full external survey pipeline.

## What transferred

| Treatment on the same 1,589 sites | K | P | J | D | W |
|---|---:|---:|---:|---:|---:|
| Original sky | 0 | 69 | 2 | 69 | 21 |
| Centered steady light | 0 | 32 | 1 | 42 | 27 |
| Neighbor alone | 0 | 101 | 21 | 55 | 24 |
| Neighbor plus steady light | 0 | 99 | 25 | 55 | 21 |
| Faint mover | 0 | 1,250 | 939 | 1,331 | 1,387 |
| Faint mover near a star | 0 | 1,019 | 61 | 1,188 | 1,252 |
| Stronger mover | 42 | 1,542 | 1,152 | 1,574 | 1,567 |
| Stronger mover near a star | 0 | 1,484 | 98 | 1,562 | 1,560 |

The prespecified W-versus-J lower bounds exceeded both requirements. J triggered less often in three of four negative conditions. The common training caps led to especially conservative cutoffs for J and K. Ratios against their smallest counts would greatly exaggerate the evidence for general improvement. D was the more informative high-recovery reference. Its comparison was descriptive.

At fixed cutoffs, the weak W-minus-D gain was **3.52 points** on clean sites and **4.03 points** beside a star. The respective 95% paired block intervals were **1.62–5.47** and **1.91–6.14** points. Resampling whole fields gave 2.23–4.94 and 2.78–5.22 points. Leaving each field out in turn gave point estimates of 3.01–4.00 and 3.49–4.48. Both stronger-source differences favored D by less than half a point, with intervals spanning zero. Only five fields contributed. Calibration was held fixed in all draws.

**Matching the realized error counts changes the question.** Using held negatives retrospectively, all five methods could reach 79 original-sky and 79 steady triggers. W then recovered 1,501 weak injections versus 1,382 for D. With a neighbor present the only common five-method error pair was zero and zero, an uninformative comparison. Restricting the match to D and W gave 72 neighbor-only and 77 neighbor-plus-steady triggers apiece. W recovered 1,437 versus 1,281, a conditional 9.82-point difference. None of these cutoffs set the deployment decision.

## Where the result stops

An extended stationary profile triggered W **108 times** and D **51 times**. Faint injection recovery beside genuine, pre-flagged neighbors also changed direction. W recovered 52/64 versus D's 54/64, falling to 46/64 versus 54/64 when a further star was added. The natural-neighbor sample is small and lacks a complete truth catalog.

In a preselected subset, W detected 213/240 clean weak injections and 191/240 near stars. Requiring two interior, positive position fits each within 1.5 arcsec reduced these to **143/240** and **75/240**. Later studies failed on structured residuals, subgroup coverage and two-night positions. Deep-reference subtraction failed on repeated positive stellar residuals before a moving-source evaluation could begin.

The [full negative record](docs/followups.md) and [21 decision checks](docs/checks.md) set the boundary of the claim. The practical use of this result is as a reproducible fixed-trajectory detector comparison. A survey-wide false-alarm or orbit-quality claim would need new, independent fields, realistic extended-light controls and verified two-night uncertainty coverage.
