# Attribution and licensing

## Upstream

[Schlanger & Zackay, *Co-addition and Subtraction of Undersampled Images*, arXiv:2607.18054v1](https://arxiv.org/abs/2607.18054v1) and [Zackay-Lab/LUTRA, pinned revision](https://github.com/Zackay-Lab/LUTRA/tree/6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce). The test uses the public API and the subtraction identity in Appendix D.

The complete [pinned recursive tree](https://api.github.com/repos/Zackay-Lab/LUTRA/git/trees/6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce?recursive=1) had 28 entries and no license file. Neither numerical module carried an explicit license header. No separate permission was verified. [GitHub’s licensing guidance](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/licensing-a-repository) explains the distinction between public access and permission to redistribute. All rights in upstream code remain with its owners.

This folder supplies a new fixture, analysis, and local patch generator. It contains no upstream Python file, notebook, downloaded example, generated diff or survey data. Generated diffs include upstream context. Keep them local pending permission or an appropriate upstream contribution process. The independent Python files `block_check.py`, `constant_sky.py`, `phase_limit.py`, `replay.py` and `make_patch.py` are offered under MIT. The grant excludes any external source read by those programs and the generated diffs. Original project prose is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) where rights permit. Credit *Astronomy Research*, name Nathan Durfee as project curator, link the source and license, and identify changes. No permission is asserted for paper text, upstream LUTRA code, observations or other third-party work.

## Verified SHA-256 values

| File | Digest |
|---|---|
| [Library/common_funcs.py](https://github.com/Zackay-Lab/LUTRA/blob/6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce/Library/common_funcs.py) | `72be4f0ee7f1e2ab2faba0bb9629fd75953b98c98e8ad90c3656caab43564898` |
| [Library/undersampled_summary.py](https://github.com/Zackay-Lab/LUTRA/blob/6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce/Library/undersampled_summary.py) | `bf790b026ebf56e77a92734b6f5865610d15b049d87df8f88d6c11502c396aa3` |
| Patched numerical module | `3f0789c320632aaf751bcbec1f155030c42fbefcdb8ba0b25fb8c57d53481786` |
| Local diff, two lines only | `c099154786a4c9686c7c391b6183bc7579ae90b9e0d6a6e704ed77759338df0c` |
| Local diff including the regression | `d83c380c0ac3ffb9870ce8c1fb7dd9e066862c5f4ba0393850c2b3cfe2ba5cb5` |

Use LF line endings. Python, Git and external Python packages retain their own terms. No dependency is bundled.

## MIT License for the independent software

```text
MIT License

Copyright (c) 2026 Astronomy Research contributors

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
associated documentation files (the "Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the
following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial
portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT
LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO
EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER
IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
USE OR OTHER DEALINGS IN THE SOFTWARE.
```
