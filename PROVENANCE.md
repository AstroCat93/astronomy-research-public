# Provenance and rights by directory

**Integration review · 30 December 2026 UTC.** The [licensing guide](LICENSE.md) defines the grants by material. The rights statements below are deliberately separate. A public archive or a publicly readable Git repository alone does not authorize copying its contents.

| Study | Rights and scope | Source checks |
| --- | --- | --- |
| [Catalina](studies/catalina/LICENSE.md) | MIT for the independent code. CC BY 4.0 applies to eligible original prose only. Derived measurements are outside the new grants. Keep the survey citations and Pan-STARRS1 acknowledgment. No original image, raw header, candidate list or external program is distributed. | Seaman et al., [NASA PDS DOI 10.26033/80fq-dn90](https://doi.org/10.26033/80fq-dn90). The [product manifest](studies/catalina/data/products.csv) covers 184 planned products, including unavailable ones. See [verification limits](studies/catalina/docs/provenance.md) for the exact scope of the 175 crop checksums, 148 prefix checks and six PS1 header checks. |
| [PICASO](studies/picaso/SOURCES.md) | The study code and optional helper use [GPL version 3 only](studies/picaso/LICENSE). Keep corresponding source, notices and change information. The license does not confer rights to externally sourced astrophysical data. | [PICASO commit 16b428f](https://github.com/natashabatalha/picaso/tree/16b428fb299bcf6663a29b828c0fdef376c6af66) and [PyPI 4.1](https://pypi.org/project/picaso/4.1/). Checked both against the retained manifests. See details below. |
| [LUTRA](studies/lutra/NOTICE.md) | MIT for the independent synthetic tests, algebra check, runner and patch generator. CC BY 4.0 applies to eligible original prose only. No upstream source, generated diff, observational supplement or observational claim is included. | At [commit 6bd00c0](https://github.com/Zackay-Lab/LUTRA/tree/6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce) the complete 28-entry tree contained no license file. Neither pinned numerical file had a license header. Both hashes matched. No separate permission to redistribute was verified. |

## Pinned software

The [PICASO 4.1 wheel](studies/picaso/wheel.json) is 429,306 bytes with SHA-256 `b1fb0fc862e848d9410acbe26ca949cad2bb75cf239116978a6fd91cd4864b52`. Its metadata and the pinned [project declaration](https://github.com/natashabatalha/picaso/blob/16b428fb299bcf6663a29b828c0fdef376c6af66/pyproject.toml) both say GPL-3.0. The included full license text matched the [commit](https://github.com/natashabatalha/picaso/blob/16b428fb299bcf6663a29b828c0fdef376c6af66/LICENSE) and wheel byte for byte. The study specifies GPL-3.0-only for its own code. The wheel and Git snapshot differ in three of the 35 Python files, as recorded in the [code manifest](studies/picaso/code.json). All 35 wheel SHA-256 values, 35 Git blob IDs and 11 [reference blob IDs](studies/picaso/reference-files.json) matched the respective manifests. The wheel is the historical execution reference. Only the license text is copied from that distribution.

The [PICASO input guide](studies/picaso/SOURCES.md) identifies the molecular opacity tables, instrument products and physical parameters. Retain individual data credits. Live query results can change. A hash mismatch requires a versioned investigation. Full source datasets, opacity payloads and the upstream wheel are outside this collection.

The [LUTRA generator](studies/lutra/make_patch.py) reads a permitted external copy, checks identifiers and generates the diff locally. The generated diff necessarily contains upstream text. Keep it outside this collection. Rights for the independent regression do not extend to its external dependencies.

## Assembly record

These SHA-256 values identify the input packages before integration and the 30 December 2026 attribution update. The inputs are omitted from the repository. The [root manifest](SHA256SUMS) and the three study manifests identify the actual staged bytes.

| Input package | SHA-256 | Integration changes |
| --- | --- | --- |
| Catalina detector study 1.0 | `530f28bbf6fdd6186822a315b69f090c41361553efc5872c12cd1324bec69dc2` | Preserved software, input fingerprints, survey acknowledgments and numerical results. Updated the rights notice, maintainer instructions and [manifest](studies/catalina/SHA256SUMS). |
| PICASO 4.1 transmission study | `e2ad10fd25f44af060a07bef737ffc90e3a078db118f9f64112f3f55ced5e266` | Mounted as `studies/picaso`. Clarified licensing and balanced both timing baselines in the README and recast the optional helper proposal as local usage notes. Refreshed the [manifest](studies/picaso/SHA256SUMS). Preserved license, code, patch, figure and numerical evidence. |
| LUTRA correctness 1.0 | `5189940ddb7849abd09e9baa3c4d132caa7a7437437568bb46b83869df701520` | Omitted issue and pull-request drafts. Updated links, rights and local usage instructions and refreshed the [manifest](studies/lutra/MANIFEST.sha256). Preserved every Python file unchanged. |

## Before any public release

Verify the scope of the selected licenses, the [curator credit](CITATION.md) and every third-party notice. Keep observational validation separate until its attribution and release permissions are resolved. Review the [failure cases and validation scope](VALIDATION.md) together with any public claim. No upstream acceptance or scientific peer review is implied.
