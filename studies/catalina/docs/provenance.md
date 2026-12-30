# Sources, data dictionary and verification limits

Version 1.0 covers six local studies on 30 December 2026 UTC. The release was rebuilt as a text-only research package. It contains public product identifiers, original analysis outputs, reduced numerical summaries and an independent implementation of the principal study. It excludes detector pixels and sky-coordinate tables.

## Public inputs

**Catalina.** Seaman et al. (2022), [Catalina Sky Survey Bundle V1.0](https://doi.org/10.26033/80fq-dn90), NASA PDS, `urn:nasa:pds:gbo.ast.catalina.survey::1.0`. The [NASA PDS Small Bodies Node record](https://sbn.psi.edu/pds/resource/css.html) links the archive, the [archive overview](https://sbnarchive.psi.edu/pds4/surveys/gbo.ast.catalina.survey/document/CSS_bundle_overview_v11.pdf) and the [processing manual](https://sbnarchive.psi.edu/pds4/surveys/gbo.ast.catalina.survey/document/CSS_operations_v8.pdf). [Catalina Outer Solar System Survey results](https://www.zooniverse.org/projects/fulsdavid/catalina-outer-solar-system-survey/about/results) supplied known names for the first feasibility exercise. They do not identify individual frames for this study. [CATCH](https://catch.astro.umd.edu/about) supplied coverage and published-object predictions. Its site displayed V4 and the saved job records identified API version 3.0.0.

To inspect a parent image independently, follow **Browse the CSS Archive** from the PDS record. Choose `data_calibrated`, instrument `G96`, the year and the archive night directory, then the exact `.arch.fz` basename in [css_prefixes.csv](../data/css_prefixes.csv). For example, the first Varuna product uses year 2021 and directory `21Jan04`. A local copy can be checked from the package root with

```sh
python3 -I -B reproduce.py --check-prefix G96_20210104_2B_N27053_01_0001.arch.fz
```

The command reads only the local file. An exact public basename is required. For an initial feasibility record without a prefix entry, use its PDS logical identifier in [products.csv](../data/products.csv) and the archive label. The LID is a logical product identifier within the cited bundle. It does not establish byte identity under reprocessing. No retrieval is needed for the release replay. Availability of every original byte at the time of future access is unverified.

**Pan-STARRS1.** See the [PS1 archive](https://outerspace.stsci.edu/spaces/PANSTARRS/overview), [image service](https://ps1images.stsci.edu/), [stack documentation](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812339/PS1%2BStack%2BImages), [mask definitions](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812349/PS1%2BMask%2BImage) and [weight maps](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812350/PS1%2BWeight%2BImage). The reference products were public 3π unconvolved stacks available since DR1. The archive is now at DR2. Select the two original g and i science files, associated masks and variance products by exact [product names](../data/reference_products.csv), with stack IDs 4558206 and 4485419. The same local prefix command checks these six original files' header lengths. Cutouts with rewritten headers will differ. The 16 g and 24 i input names in the headers spanned approximately 2011–2014 and 2010–2015 respectively. A current list of available warps does not establish actual input weights per pixel. The fit used finite, zero-mask data with positive variance below five times its eligible median. Resampling can correlate neighboring pixels. See [acknowledgments](../LICENSE.md).

## What the identifiers verify

| File | Scope |
|---|---|
| [products.csv](../data/products.csv) | 184 distinct planned Catalina IDs, 23 control groups. Forty training products, 112 held, 16 with primary clock exclusion, 7 unused, 4 edge exclusions and 5 unavailable. Reused calibration groups appear once with multiple study tags. |
| [css_prefixes.csv](../data/css_prefixes.csv) | 148 known-control files outside the first feasibility study. Separate SHA-256 values and byte counts for the original FITS headers and the longer prefix including part of the compression table, both starting at byte zero. |
| [reference_products.csv](../data/reference_products.csv) | Six g/i files. Header digests and derived cutout fingerprints of decoded, little-endian signed 16-bit samples. These cutouts are omitted. |
| [source_fingerprints.csv](../data/source_fingerprints.csv) | Digests of selected **historical** software and output files for tracing the original analysis. Some may share names with the new implementation. A 1 means the file matched an inspected numerical or design lock. A 0 denotes a file outside the inspected locks. |
| [SHA256SUMS](../SHA256SUMS) | All files in this release except the checksum file itself. This validates integrity relative to the manifest. It is neither a signature nor proof of creation time. |

The 175 Catalina crop hashes were compared with the retained local files, including 27 from the first feasibility study. A crop hash identifies the exact working FITS serialization, including its shifted WCS. It is **never a checksum of the full PDS image**. Original acquisition used public calibrated cutouts or partial compressed image reads. Full-frame checksums were unavailable in this workflow. The original archive labels, crop bounds, byte-range requests, site lists and raw headers are outside the distribution. The public files support independent examination of data provenance, without prescribing a particular crop.

## Frozen allocations

* The initial panel used early Makemake (ME) and Lempo (LE) to set the operating points. Held pairs were MH and LH. The local pre-holdout record is dated 05:13:34 UTC.
* J used V1–V3 for training. H1/H2 denote Haumea and U1/U2 denote 2004 UX10. Only H2 was eligible for the primary test. Numeric lock at 05:37:55 UTC.
* W transfer used V1–V3 for training and X1–X3/O1–O2 for validation. The protocol record is dated 06:01:04 UTC and the cutoff lock 06:05:06 UTC. The stored date of the lock precedes the first held science row request. The original decision rules were written in the design. The result-aggregation script was outside the numeric lock.
* G used V1–V2 for thresholds, V3 for position calibration and M3/O3/X4 for validation. The lock is dated 06:38:42 UTC. The later N comparison reused V1–V3 in the same roles, with ER/SE/MK/HY held and a 07:07:22 UTC lock. Different seasons of a known body do not imply different bodies. Each bank had its own training calibration.
* The reference study reused V2 and split stars internally. The measurement record is dated 07:36:37 UTC. The stationary-star test stopped the experiment. There is no independent held mover sample from that stage.

All timestamps here are **local audit records**, without external preregistration or timestamp attestation. File hashes alone cannot establish what a person had previously seen. The held comparisons concern the historical order of analysis. This package was assembled after the outcomes were known.

## Replay boundary and table guide

The CLI uses local Python standard-library code only. Its inputs begin after image calibration, masking, registration and construction of template products. In full mode the detector recombines sufficient statistics for all 27,144 off-source treatments (2,262 sites × 12 conditions) and five known positives. On the original test machine the maximum absolute difference across the five methods was below 5 × 10⁻¹², with zero cutoff flips. The replay checks a porting tolerance of `1e-7 + 1e-10 × |stored score|` and requires identical strict decisions. Stored full-precision scores drive the cutoffs and paired tables, avoiding changes to original ordering under tiny floating-point differences.

| File or group under `data/` | Meaning |
|---|---|
| `splits.csv`, `transfer_quality.csv` | Known group, role, UTC dates, opportunities, counts and original injection seeds. “Training” includes interval calibration for the two bank experiments. Quality includes seeing, matched stars and midpoint consistency. |
| `scores.csv` | One row per anonymous site and condition. Key is field, pair, condition. Pair is a nonspatial rank assigned by a digest of untouched-sky scores. Clean and lit denote the SEP selection and reference threshold. Strength and distance describe the assigned neighbor stress, including when the neighbor is absent. |
| `information.csv` | Fixed template normalizations K1, K2, D1, D2 and P, then 20 dimensionless stationary/moving overlaps. Pair zero is reserved for five known held controls. |
| `moments.csv` | Same K/D/P column names for **responses**, two off-night maxima, and selected W variance additions per site. |
| `static_scores.csv` | Standardized projections used by J. Ten per site, central then eight equally weighted alternatives sorted by overlap, then broad. No physical angle is encoded. |
| `known_scores.csv`, `known_controls.csv`, `image_crosscheck.csv` | Original scores, night-level scalar checks and absolute score differences on known controls under the new stamp implementation. Radii are arcsec. |
| `frozen_cuts.json`, `block_counts.csv` | Locked low/high cuts and per-block totals, in resampling order, without membership coordinates. The replay checks sums against each method, field and positive condition. |
| `position_checks.csv` | Original per-night fit disposition and unsigned radial error in arcsec. Empty radius means invalid fit. Those failures remain in the recovery denominator. |
| `early.csv`, `early_known.csv`, `sparse.csv` | Earlier treatment counts, known-pair dispositions and sparse detector scores summarized by sample and operating point. “Matched” denotes retrospective comparisons. Clock-stress rows are background-only. |
| `galaxy.csv`, `galaxy_common.csv`, `galaxy_matched.csv` | Site hits, total path evaluations and threshold exceedances, centered hits, fits, joint localization and coverage counts. Separate common fits and matched-budget results. |
| `noise.csv`, `noise_matched.csv` | Triggers per site, path counts, mask and veto counts, joint pair fits and close pairs, plus covered/eligible counts by region. Matched pairs require two valid positions within 1.5 arcsec. |
| `reference_stars.csv` | Same anonymized stars on two dates. Unsigned offset, absolute median fractional discrepancy, supporting frames and count above five modeled noise units. |
| `followup_inputs.json`, `recorded_checks.json` | Calibration summaries, hardware-dependent timings, saved interval endpoints, known-source scalar diagnostics and the original Boolean outcomes used only for agreement checks. |

For bank analyses, `draw` is one assigned treatment per clean site for coverage. `union` counts any of eight negative treatments at the same location, once. `all` and `natural` refer to supported and neighbor-flagged subsets. Empty cells indicate an inapplicable quantity. The replay recomputes the decisions of these supplementary studies from their reduced tables. It does not rerun the bank optimizations, estimate new confidence ellipses, or rebuild the reference images. The [negative ledger](followups.md) gives their interpretation.

## Resources and version context

The original numerical environment included CPython 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Astropy 8.0.3, astropy-iers-data 0.2026.12.14.0.39.43, pyerfa 2.0.1.5, SEP 1.4.1 and fitsio 1.4.2 for cross-checks. These packages are not distributed or required for this replay.

| Historical calculation | Wall seconds | CPU seconds | Peak RSS, MiB |
|---|---:|---:|---:|
| Transfer training | 19.54 | 19.46 | 229.8 |
| Transfer held, all treatments | 52.59 | 52.19 | 304.5 |
| G comparison, held | 63.37 | 62.95 | 246.2 |
| N comparison, held | 136.13 | 134.88 | 490.1 |
| PS1 stationary calibration | 21.93 | 21.66 | 390.9 |

Times concern cached local image analysis. For one original-sky transfer pass, D took 18.07 s setup and 0.0209 s warm evaluation, W 18.12 and 0.0386 s. The N study's separate single searches including common setup took 39.14 s for W, 40.49 s for C and 49.60 s for N. PS1 reference retrieval took another 70.47 s and 55,705,074 bytes in that experiment. The table gives no hardware-independent speed advantage. Replay time measures a different task.

## Methods cited

* Whidden et al. (2019), [Fast Algorithms for Slow Moving Asteroids](https://doi.org/10.3847/1538-3881/aafd2d), and Smotherman et al., [DEEP VI](https://arxiv.org/abs/2310.03678), for digital tracking and the likelihood baseline.
* Lang & Hogg, [point-source detection](https://arxiv.org/abs/2012.15836), Zackay, Ofek & Gal-Yam, [proper subtraction](https://arxiv.org/abs/1601.02655), and Alard & Lupton, [kernel fitting](https://arxiv.org/abs/astro-ph/9712287), for context. The comparisons are local implementations, with no claim to have benchmarked full KBMOD or ZOGY software.
* [O'Neill's PCG recurrence](https://www.pcg-random.org/paper.html) and [Lemire's bounded draws](https://arxiv.org/abs/1805.10941) describe the arithmetic used to regenerate the bootstrap indices.
