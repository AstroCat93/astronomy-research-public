# When a repeated image fails to subtract

A regression with four reference images and one repeated exposure for [LUTRA](https://github.com/Zackay-Lab/LUTRA/tree/6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce), revision `6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce`. An unchanged point source produces a score of **0.75** where the model requires zero. A two-line change to the alias-block matrix products restores cancellation at machine precision.

| Deterministic check | Expected | Observed |
|---|---:|---:|
| Unchanged source, original | 0 | 0.75 |
| Unchanged source, two-line fix | 0 | 1.14 × 10⁻¹⁶ |
| Separate +1 change away from center, fixed | +0.5 | +0.5 |
| Different-phase flux with counts normalization, fixed | −9 | −1.8 |

The first three rows use `normalization="none"` and undo the inverse FFT's 1/64 scaling. The last row illustrates a **remaining calibration limitation**. This is a software correctness test. It establishes neither the performance of a survey detector nor any effect on a published result.

## Reproduce

From this directory, `python block_check.py` checks the exact fractions using just Python. For the actual source test, set the shell variable `LUTRA_ROOT` to an external directory containing the two [pinned files](NOTICE.md) under `Library/`. No automatic download occurs. Run from an ordinary shell with Python assertions enabled.

```bash
python block_check.py
: "${LUTRA_ROOT:?Set LUTRA_ROOT to the external source directory}"
python replay.py "$LUTRA_ROOT" --isolated --phase-limit
```

The runner checks both input digests, requires an assertion failure with **0.75** on the unpatched module, generates and applies a patch to a temporary copy with Git, then runs the added test and checks the patched digest. An import failure cannot substitute for the expected assertion failure. The checkout remains unchanged. External network access is unnecessary.

Tested on Linux with Python 3.12.14, Git 2.56.1 and the versions in [requirements.txt](requirements.txt). The `--isolated` option skips the unused `find_peaks` import in the temporary copies of the helper module because photutils was unavailable. Without that option, the runner requires the upstream dependencies including photutils. A full upstream installation and suite remain unverified. The optional `--phase-limit` diagnostic runs after the regression and is excluded from the proposed change.

## Generate a patch locally

Set `PATCH_DIR` to an existing, empty directory outside both repositories. Keep the generated diffs there.

[Proposed unit test](constant_sky.py) · [Attribution and rights](NOTICE.md)

```bash
: "${LUTRA_ROOT:?Set LUTRA_ROOT}" "${PATCH_DIR:?Set PATCH_DIR}"
python make_patch.py "$LUTRA_ROOT" "$PATCH_DIR/lutra-d1-test.patch"
python make_patch.py "$LUTRA_ROOT" "$PATCH_DIR/lutra-d1-only.patch" --code-only
git -C "$LUTRA_ROOT" apply --check "$PATCH_DIR/lutra-d1-test.patch"
```

Choose unused output paths outside the checkout. The first patch includes `tests/test_constant_sky.py`. The second only changes lines 692–693. The generator contains the new contraction and reads the removed lines and context locally. Only the generator ships here because upstream redistribution rights are unverified. Do not commit generated diffs to a separate repository without reviewing those rights.

## Derivation

In [Schlanger & Zackay (2026), Appendix D, Eq. D1](https://arxiv.org/html/2607.18054v1#A4), write the two information blocks as A and B, the corresponding score vectors as a and b, and C = A+B. For nonsingular C the change score is

$$A C^{-1} b - B C^{-1} a.$$

An unchanged sky t gives a = At, b = Bt and

$$A C^{-1} B = A - A C^{-1} A = B C^{-1} A.$$

The two terms cancel, even when the matrices do not commute. The original expression ties both indices across the two matrices, multiplying corresponding entries. The replacement performs ordinary matrix products and pairs its last conjugation with the existing conjugation after the Fourier bins are reordered.

The fixture observes each phase of an 8 × 8 sky once and repeats the first dither. Its four-mode blocks have A = I/64, B = P/64, with each entry of P equal to 1/4. P is a projector, so C⁻¹ = 64(I − P/2) and the condition number is two. The componentwise products have column sums 7/8 and 1/8. The residual peak is 3/256 before restoring the FFT scaling, hence 3/4. With unit noise variances, a unit change on a repeated pixel has score 1/(1+1) = 1/2.

The optional flux check has variances 5 and 25 on two phases. Normalizing both by the first phase's information leaves the second change scaled by 5/25. The patch leaves the inverse cutoff, the global counts denominator, handling of missing data and all detection thresholds unchanged. It does not include a new solver or a speed claim.
