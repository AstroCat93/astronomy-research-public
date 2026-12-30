# Two-night moving-source detection in Catalina images

**Control study · version 1.0 · 30 December 2026 UTC**

How often does suppressing steady light help recover a faint moving source at a supplied trajectory? In five held-out Catalina fields the adaptive detector **W** passed **21/21** prespecified checks. It recovered 56 more faint injections on clean backgrounds and 64 more near planted stars than the dense static-scene baseline **D**, out of 1,589 trials per condition.

| Fixed training cutoffs | D | W | W − D in percentage points | Paired 95% block interval |
|---|---:|---:|---:|---:|
| Faint, clean | 1,331 | 1,387 | +3.52 | +1.62 to +5.47 |
| Faint, near a star | 1,188 | 1,252 | +4.03 | +1.91 to +6.14 |
| Stronger, clean | 1,574 | 1,567 | −0.44 | −0.96 to +0.06 |
| Stronger, near a star | 1,562 | 1,560 | −0.13 | −0.76 to +0.50 |

The denominators reuse the same sky. Only two distinct named bodies supplied the five held-out positive controls. These descriptive contrasts use different realized background rates. The prespecified paired tests compared W with the sparse model **J**. The [research note](STUDY.md) explains that choice, the matched-error diagnostics and the consequences.

**Where it failed.** W triggered on 108 extended stationary profiles versus 51 for D. Only 75 of 240 faint injections near stars passed both detection and the two-night position test. Subsequent extended-source, noise and deep-reference validations all failed required checks. This work establishes neither a discovery nor survey completeness or reporting-grade astrometry.

## Reproduce locally

Use Python 3.11 or newer, tested with 3.12.16. No installation, credentials, internet, GPU or third-party packages are required. From this directory run

```sh
python3 -I -B reproduce.py --check-files
python3 -I -B -m unittest discover -s tests -v
python3 -I -B reproduce.py --full
```

For machine-readable results run `python3 -I -B reproduce.py --full --json` and redirect stdout to a new file outside the release. Omitting `--full` keeps all decisions and intervals and checks the slower J arithmetic on a fixed subset of 101 records. Full mode recomputes 27,149 scores for each of five methods. Both modes verify the listed files before analysis. The tests and replay do not modify the release.

| Stage | Passed | Interpretation |
|---|---:|---|
| Earlier sparse detector | 1/6 | One usable field, high background rate |
| Transfer of W | 21/21 | Narrow fixed-trajectory result |
| Extended-source model | 31/33 | Correlated light and increased galaxy triggers |
| Correlated-noise model | 31/40 | Missed position, recovery and coverage requirements |
| Independent reference subtraction | 13/16 | Stopped at stationary-star calibration |

Successful execution means the archived outcomes were reproduced, including the failures. The first feasibility comparison predates these checklists. Counts of checks are decision rules, not estimates of accuracy.

## Scope of reproduction

* [Methods and detector interface](docs/methods.md) describe the original image preparation and a standalone [stamp projector](src/project.py) for already registered, calibrated input. The [score functions](src/detector.py) use coordinate-free sufficient statistics.
* [All 21 checks](docs/checks.md) list each threshold and measured value. The [negative-results ledger](docs/followups.md) covers all six studies, including incomplete access and conditional outcomes.
* [Data dictionary and provenance](docs/provenance.md) give source versions, public product IDs, fingerprint scope, units, input instructions and the exact replay boundary. The core experiment recomputes the five scores from derived projections, fits cutoffs on the original training split, and repeats the paired resampling. Later studies start from reduced counts and archived summaries.
* [Rights and attribution](LICENSE.md) describe the release contents and licensing status. Survey images, raw metadata, third-party source code and sky locations are excluded. There is no facility for discovering or submitting objects.

For integration and versioning, see the [maintainer note](docs/maintenance.md).

The primary data source is Seaman et al. (2022), [Catalina Sky Survey Bundle V1.0](https://doi.org/10.26033/80fq-dn90), NASA Planetary Data System. The reference test used Pan-STARRS1 data archived at STScI. To cite this study, identify the title, version, date and exact repository revision or release checksum, and cite the survey data separately.
