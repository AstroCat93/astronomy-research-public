# The 21 fixed transfer checks

All 21 checks passed. This is one conditional decision on a small validation set. The checks overlap heavily. They cannot be interpreted as 21 independent confirmations.

**Allocation.** V1–V3 supplied 594 clean training locations among 609 with detector support. Cutoffs were committed before held science rows were read. X1–X3 used 2002 UX25 and O1–O2 used Orcus. Each exposure group provided four frames on each of two distinct dates. The five held groups span 10 nights. At least three usable paired stamps per night were required. [Group dates and counts](../data/splits.csv) are linked to [public products](../data/products.csv) by field.

| Group | Geometry | Supported | Clean | Flagged | W faint, clean | W faint, plus star | W extended-only triggers |
|---|---:|---:|---:|---:|---:|---:|---:|
| X1 | 294 | 290 | 281 | 9 | 240 | 226 | 11 |
| X2 | 342 | 340 | 328 | 12 | 292 | 257 | 33 |
| X3 | 360 | 355 | 346 | 9 | 315 | 281 | 37 |
| O1 | 312 | 311 | 295 | 16 | 250 | 212 | 9 |
| O2 | 360 | 357 | 339 | 18 | 290 | 276 | 18 |
| Total | 1,668 | 1,653 | 1,589 | 64 | 1,387 | 1,252 | 108 |

The last three columns use the clean sites. “Plus star” means a synthetic star was added. Flagged means an existing object satisfied the independent image criterion. The extended-only stress never entered the gate.

## Prespecified decisions

A pooled negative check requires **both** an observed fraction ≤5% and a two-sided 95% Wilson upper endpoint ≤7.5%. A field check tests the most adverse eligible field. Unless marked all, the sample is the 1,589 clean sites. Rounding is for display only.

| # | Check | Requirement | Observed |
|---:|---|---|---|
| 1 | support | ≥600 clean, ≥3 groups, both bodies | 1,589 in 5 groups, 2 bodies |
| 2 | known | ≥3 accepted pairs covering both bodies | 5/5 pairs, 2 bodies |
| 3 | sky pooled | Pooled negative | 21, 1.32%, upper 2.01% |
| 4 | sky each | ≤8% | O2, 6/339 = 1.77% |
| 5 | steady pooled | Pooled negative | 27, 1.70%, upper 2.46% |
| 6 | steady each | ≤8% | O2, 9/339 = 2.65% |
| 7 | crowd pooled | Pooled negative | 24, 1.51%, upper 2.24% |
| 8 | crowd each | ≤8% | X2, 7/328 = 2.13% |
| 9 | crowdsteady pooled | Pooled negative | 21, 1.32%, upper 2.01% |
| 10 | crowdsteady each | ≤8% | X2, 8/328 = 2.44% |
| 11 | sky all | ≤5% | 24/1,653 = 1.45% |
| 12 | steady all | ≤5% | 30/1,653 = 1.81% |
| 13 | m5 pooled | ≥70% | 1,387/1,589 = 87.29% |
| 14 | crowd5 pooled | ≥60% | 1,252/1,589 = 78.79% |
| 15 | m8 pooled | ≥90% | 1,567/1,589 = 98.62% |
| 16 | crowd8 pooled | ≥90% | 1,560/1,589 = 98.17% |
| 17 | m5 each | ≥50% | O1, 250/295 = 84.75% |
| 18 | crowd5 each | ≥50% | O1, 212/295 = 71.86% |
| 19 | clean noninferiority to J | Lower W − J bound > −5 points | +26.01 points |
| 20 | neighbor superiority to J | Lower W − J bound > 0 | +72.43 points |
| 21 | neighbor advantage over J | Positive difference in ≥3 groups | 5/5 |

The known-control check uses the locked W cutoff, direct K ≥4 on each night and an independently fitted positive interior position on each night no farther than 1.5 arcsec from the reference. These are relative checks on already identified objects. No absolute catalog tie was established. The two lower bounds are the 2.5th percentiles of within-field block draws. Wilson limits served as operational criteria. Spatial and shared-image dependence mean they cannot be treated as guarantees of a survey false-alarm rate.

## Thresholds learned on Varuna

| Method | Low opposite-night score | High opposite-night score | Feasible cutoff pairs |
|---|---:|---:|---:|
| K | 8.260970 | 56.876257 | 72 |
| P | 1.761114 | 2.445196 | 432 |
| J | 2.711574 | 8.436059 | 241 |
| D | 1.671958 | 2.114228 | 666 |
| W | 2.257977 | 2.308438 | 191 |

See the [unrounded cutoffs](../data/frozen_cuts.json). A score must be **strictly greater** than its cutoff. A maximum off-night score ≥3.5 at either site selects the high column for all methods. W switches templates separately for each site. The negative cap was 5, 5 and 6 per condition for V1, V2 and V3.

## Additional checks outside the decision

* At strength 5 the W-versus-D discordant counts were 140 wins and 84 losses on clean inputs, then 159 wins and 95 losses after adding stars. At strength 8 these were 8/15 and 14/16. Pairing keeps differences at the same location interpretable.
* In the 12 combinations of star brightness and distance, W was weakest at 0.60 seeing widths and strength 45, with 94/130 recoveries versus D's 95. At 1.0 width and strength 18, 7/133 W trials with both neighbor and steady light triggered (5.26%). There was no per-cell pass requirement. These are exploratory extremes.
* The 64 flagged sites gave W clean-treatment counts of 3, 3, 2 and 3 for sky, steady, crowd and crowdsteady. For faint and stronger movers the corresponding recovery counts were 52 and 62, or 46 and 62 with another neighbor. They are separate from the primary sample.
* No change to the original gate was made after evaluating additional stresses. The complete [history of failures](followups.md) explains why a fixed-location result alone cannot qualify a search pipeline.
