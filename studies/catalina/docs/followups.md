# What failed, and what the controls can support

Chronological record of six experiments. Each method has its own operating point. A threshold used on one supplied trajectory cannot simply be reused on the largest of 2,401 correlated trials. Counts in one row reuse the same fields as those in other rows of the same experiment.

## 1 · Known-source feasibility

The first panel tested two known systems, Makemake and Lempo. The two earlier pairs and the held Makemake pair passed the known-source checks. For held Lempo, five of eight planned products were unavailable at acquisition (HTTP 502). Three received products could not supply the required pair. There was no Lempo held score or exclusion. The archive IDs identify the planned observations even where retrieval failed.

On 150 training locations, K and P each triggered seven original-sky controls. At the frozen cuts, on 79 new Makemake locations, K/P yielded 0/5 original-sky triggers, 72/5 stationary triggers and 42/61 faint recoveries. Rematching the two detectors on the held sky to three triggers apiece gave K 63 and P 53 faint recoveries. The net loss of ten comprised 17 losses and seven gains. Stationary triggers still differed, 74 versus four. The [original and matched totals](../data/early.csv) show why matching only sky contamination is insufficient.

## 2 · Sparse stationary-light model J

The first J experiment used 609 supported Varuna training sites. Only Haumea H2 qualified out of four planned held pairs. H1 and U1 were excluded from primary scoring for timing disagreement, and U2 lacked four on-detector crops. In 12 archive records the coverage date and numeric time disagreed by a calendar day, including four from the edge-excluded group. A nonpositive midpoint sentinel was unusable. No times were changed. Subsequent masked background stresses on H1/U1 supply 106 sites and no known-body validation.

**Only 1 of 6 criteria passed.** H2 recovered Haumea, but only one group, one known control and 169 valid sites were available. The target was at least two groups, a fainter 2004 UX10 field, two known recoveries and 250 sites. There were 9/169 original-sky triggers, above the maximum of eight, with Wilson upper limit 9.81% versus the 8% ceiling. The stationary check passed at 6/169. The required positive lower bounds across four contrasts and repeated gains in two fields failed. J recovered 150/169 faint injections and triggered 18 correlated-noise controls. On the supplemental clock-excluded backgrounds J gave 9/106 sky and 5/106 steady triggers. See [sparse comparisons](../data/sparse.csv). The later transfer experiment used a new allocation and new training rule.

## 3 · Adaptive W on fixed trajectories

All [21 prespecified checks](checks.md) passed. Three limits matter beyond those checks.

* **Extended light.** At the same fixed cuts, W triggered on 108/1,589 broadened stationary sources (6.80%) versus 51 for D. In one field W reached 37/346. The off-night screen was below 3.5 at both sites for 208 trials. W triggered in 76 of those, versus 32/1,381 in the higher bin. Selection and detection shared noisy reference pixels, so this split cannot establish cause. Reverse-motion triggers were W 0 and D 4. Repeated-noise triggers were 78 and 158. Faint recoveries on those noise backgrounds were 1,154 and 1,162.
* **Position failures.** The [free-fit subset](../data/position_checks.csv) had two fits for each of 240 trials in each condition. On clean inputs, 429 fits were interior, 38 reached bounds, 10 failed in the solver and three returned nonpositive flux. With a star these counts were 405, 67, seven and one. The 95th percentiles of the interior radial errors were 2.21 and 2.86 arcsec. Of 213 and 191 W detections, only 143 and 75 respectively had two valid errors ≤1.5 arcsec. D achieved 134 and 66. The first 48 eligible sites per group were selected in radial order. That subset need not represent every location.
* **Limited scope.** A separate small exploratory exercise reported zero accepted outcomes in 225 correlated trials. This aggregate is historical context only. It has no effect on these checks, contributes no public inputs and provides no survey-wide limit.

## 4 · Continuous scene model G

Three disjoint groups (Makemake M3, Orcus O3, 2002 UX25 X4) supplied 24 additional images. Of 1,080 possible locations, 1,066 qualified, including 1,009 clean and 57 flagged. V1 and V2 set the worst-case per-field 3% cutoff on four negative classes. V3 calibrated position regions separately. G blended direct and scene-projected templates using unresolved and broadened off-night light. Synthetic extended sources combined a disk, a core and an offset knot. No resolved truth catalog labeled the natural backgrounds.

Each of 15 conditions and four methods searched 2,401 correlated variants per location, yielding 63,960 decisions over 153,567,960 evaluations. One accepted maximum is one trigger. Applying the older fixed W cuts to original sky gave 15 triggers at the supplied centers and 566 after maximizing over the bank. Thresholds for the main bank comparison were calibrated for that multiplicity.

**31/33 passed.** The two missed criteria were

| Requirement | Measured outcome |
|---|---|
| G repeated-noise triggers ≤8% | 192/1,009 = 19.03% |
| Fewer extended-only triggers than W | G 22 versus W 5, including 14 and 4 already present on unchanged sky |

At nominal 8 beside a galaxy, G had 637 detections with two acceptable positions, W had 526. A retrospective match at 20 galaxy errors each reduced this to **634 versus 614**. The difference was **1.98 percentage points**, or **3.26% relative** to W. Repeated-noise errors remained 185 versus 166. In 2,544 of 5,000 paired resamples score ties prevented equal counts. This is an exploratory comparison.

The joint nominal 90% region covered 598 of 673 eligible G pairs in the single-assignment sample. Of 1,009 assigned trials, 209 lacked a trigger and 127 more lacked a usable pair. Coverage with galaxy light was 181/266 at strength 5 and 601/744 at strength 8. Among 591 common strength-8 galaxy fits, radial RMS was 0.857 arcsec for G and 0.839 for W. Both localized 517 of these within 1.5 arcsec on each night. The planted coordinate offsets were bounded by 1.2 arcsec per axis, so even a prediction alone can sometimes meet a loose distance cut. All three known signals passed. Makemake fell outside G's nominal joint region.

See the [fixed results](../data/galaxy.csv), [shared-fit comparison](../data/galaxy_common.csv) and [matched counts](../data/galaxy_matched.csv).

## 5 · Correlated-noise and bright-wing model N

New fields around Eris, Sedna, Makemake and Huya supplied 32 images on eight dates. V1/V2 supplied the covariance estimate and cutoffs. Of 1,102 training sky quartets outside the measurement stamps, 881 passed the blank clip. Common and contrast covariance estimates were shrunk 45% toward identity. C is a whitened common-scene reference. N adds a coherent covariance component, extra broad PSF terms, an outer-light veto and an empirical treatment of ambiguous maxima. V3 supplied 81 eligible position pairs from 209 assigned cases. Its smaller stratum had 23, so the pooled position calibration was used.

Of 1,440 potential sites, 1,415 qualified, with 1,327 clean and 88 flagged. Three methods, eight negatives and 15 positives gave 97,635 decisions and 234,421,635 correlated evaluations. One negative-family trigger means at least one of eight treatments fired at that site. These treatments do not have known occurrence probabilities on the sky.

Each detector hit 19/385 negative-family sites in calibration. Transferred to clean held sites, W, C and N hit 85, 69 and 64 respectively. Compared with W, N reduced repeated-noise triggers from 47 to 28 and bright-wing triggers from 22 to 9, but increased original-sky triggers from 2 to 8.

**31/40 passed.** Every failed decision is listed below.

| Failed check | Required | N outcome |
|---|---|---|
| Known-source raw fit | Every night ≤1.5 arcsec | Huya first night 2.852 arcsec |
| Known-source uncertainty | Joint and both nightly regions contain prediction | Huya first and joint missed, despite fitted first-night error 0.642 arcsec |
| Naturally occupied, strength 8 | ≥35% two-night recovery | 28/88 = 31.82% |
| Star, strength 8 | ≥45% | 552/1,327 = 41.60% |
| Galaxy, strength 8 | ≥45% | 549/1,327 = 41.37% |
| Wing, strength 8 | ≥45% | 458/1,327 = 34.51% |
| Wing, strength 14 | ≥80% | 963/1,327 = 72.57% |
| Wing, strength 5 | Each region ≥80%, ≥30 fitted pairs | Joint 59/75, second 57/75 |
| Correlated, strength 5 | Same region rule | Joint 154/212, second 150/212 |

The region test applies to detected, fitted cases. The assigned treatment per site gave 746 N triggers and 656 eligible pairs. Joint coverage was 594/656 (90.55%), first night 620/656 and second night 563/656. The pooled outcome obscures the subgroup failures. In 544 jointly fitted cases, W and N had radial RMS of 0.556 and 0.558 arcsec.

**The choice of contamination measure changes the ranking.** Matching 39/1,327 negative-family sites per method on held data gave W 1,045, C 15 and N 1,512 two-night recoveries over 3,981 strength-8 treatments (galaxy, wing, correlated). The N gain over W was 11.73 percentage points. The within-field paired interval was 5.13–15.74 points, with a reduced common budget in 1,473 of 2,000 draws because of ties. The three contexts reuse each site's background. C was nearly inactive at that operating point. Matching only 39 galaxy triggers per detector gave **698 for N versus 833 for W** on galaxy-8 trials, with 242 and 423 family triggers respectively. Neither comparison holds all individual error rates equal.

See the [full count tables](../data/noise.csv) and [seven matched operating points](../data/noise_matched.csv).

## 6 · Independent PS1 reference subtraction

Only Varuna V2 calibration images from 2 and 18 April 2021 were evaluated. This reuses a development field. Separate Pan-STARRS1 g and i stacks are much earlier and sharper, with different bandpasses from the unfiltered Catalina camera. The subtraction fit used integrated kernels with width, wing, translation and ellipticity terms, local sky planes, variance maps and masks. Of 95 potential stars, 30 passed both-band and mask checks. Fifteen trained the transfer and 15 provided 99 usable star-frame measurements. Eleven provided at least three frames each night, 43 per date.

**13/16 passed.** Median radial mismatches were 0.090 and 0.076 arcsec and median absolute fractional errors were about 2.40% and 2.72%. The [repeat test](../data/reference_stars.csv) found **4/11** and **3/11** stars with positive residuals above five modeled noise units on at least two exposures of the night. The limit was 10%, allowing one star. Three repeated on both dates. The tests shared stars and templates. A residual can include genuine variability, color mismatch or motion over the roughly 9.2-year baseline.

The third failure was full background scatter above 0.5 times Catalina sky noise. A five-arcsec exclusion left nearby light within the fitted support. Four of 272 blocks contributed 96.8–97.5% of squared deviations across 40 exposure/phase evaluations. Their nearest sources lay 5.2–8.1 arcsec away. Ordinary scatter spanned 21.14–33.30 times native noise and robust scatter 0.318–0.424. This is evidence of contaminated controls. The ordinary scatter cannot estimate intrinsic reference noise. No points were removed and both stellar failures remain. The reference experiment stopped before any moving-source test. Neither a new sensitivity estimate nor a Huya resolution follows.
