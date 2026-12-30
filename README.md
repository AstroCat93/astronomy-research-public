# Astronomy research

**Project curator · Nathan Durfee**

This collection presents reproducible astronomy methods, numerical checks and negative results. The studies document what the tests establish and what remains open.

## Study guide

Each directory contains its own methods, controls, uncertainty limits, provenance and checksums. Start with the question you want to test.

| Study | What the checks support | Where the evidence stops |
| --- | --- | --- |
| [Catalina](studies/catalina/) | On five held fields, selective removal of stationary light passed 21/21 fixed-trajectory checks. Faint recovery gained 3.52 percentage points on clean backgrounds and 4.03 beside planted stars versus the dense baseline. | Error rates differed. Extended light triggered 108 times versus 51. Only 75/240 faint trials beside stars met both nightly position checks. |
| [PICASO 4.1](studies/picaso/) | One 513,825-state cold grid ran **10.75× faster than direct reduction** and **1.22× faster than native matrix evaluation**. Both comparators already reused gas paths. | One smaller warm run favored the native matrix. General retrieval speed, atmospheric abundances and the value of an adaptive observing policy remain unestablished. |
| [LUTRA](studies/lutra/) | A synthetic repeated exposure produced a 0.75 residual. The proposed two-line change reduced it to approximately 1.14 × 10⁻¹⁶ and preserved an off-center signal. | Counts normalization still returned −1.8 for an input of −9 in a separate test. The package contains only the software experiment. |

## Reproduce the checks

With Python 3.12 and assertions enabled, run the following from the repository root.

```sh
python3 -I -B verify.py
python3 -I -B verify.py --replay
```

The first command checks the [collection](SHA256SUMS) and study manifests using the standard library. The second runs all three offline checks and needs NumPy and SciPy in the active interpreter. See [validation and optional checks](VALIDATION.md) for tested versions, the isolated upstream comparison and the boundary between replay and regeneration. No network access or remote data is needed for either command.

## Scope and credit

[Licensing and attribution](LICENSE.md) · [Sources](PROVENANCE.md) · [Citation guide](CITATION.md) · [Validation limits](VALIDATION.md)

The independent verifier, Catalina code and LUTRA regression kit use [MIT](LICENSES/MIT.txt). PICASO study software retains [GPL-3.0-only](studies/picaso/LICENSE). Only original writeups are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) where rights permit. [Exclusions and third-party terms](LICENSE.md) apply. External survey products, original LUTRA code, generated LUTRA diffs, observational supplements and unpublished sky locations are excluded. No new astronomical discovery is claimed.

AI assistance was used for study design, code, calculations, test execution, interpretation, documentation and repository assembly. The evidence records what was executed and what failed. The work awaits human scientific and rights review.

## Publication policy

Release only after reviewing claims, reproducibility, licenses, attribution, and permissions. Share practical changes with upstream maintainers; archive public releases for citation. Repository content is not peer-reviewed unless explicitly identified as such.
