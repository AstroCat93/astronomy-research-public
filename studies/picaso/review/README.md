# Optional channel integration for separable grey transmission sweeps

For a fixed atmosphere with a wavelength-independent increment to slant optical depth, all cloud amplitudes share the same gas transmission. The usual annular sum can then be evaluated with two matrix products. The local [patch](grey-channel.patch) adds one opt-in helper and focused tests. It changes no existing API, default solver, opacity table, or retrieval behavior.

### Interface and limits

```python
from picaso.grey_channel import grey_channel

depth_ppm = grey_channel(log_gas, unit_slant, area_ppm, base_ppm,
                         amplitude, response)
```

The caller supplies float64 log gas transmission on the full shell × wavelength grid, a fixed one-dimensional aerosol slant vector for unit mass opacity, annular weights and the base depth. Amplitudes are nonnegative **linear** coefficients, not their logarithms. Channel weights are a fixed nonnegative, normalized CSR matrix. No input is mutated. The output shape is amplitudes × channels.

The helper cannot infer physical separability. The caller must regenerate inputs after changes in temperature, composition, gravity, occulting radius, shell geometry, cloud location or channel response. A chromatic component must remain fixed and already be included in the input log transmission. Multiple scattering, non-separable clouds, nonlinear channel statistics, or a requirement for the individual native spectra should stay on the existing path. Very large annular weights relative to base depth can amplify subtraction error. Retain direct expm1 reduction for ill-scaled inputs.

### What was checked

A separate restricted 4.1 adapter supplied actual gas paths for five atmospheric states, each at three grey amplitudes. The helper agreed with channel integration of unmodified public PICASO spectra to within 3 × 10⁻¹¹ ppm. The corresponding maximum absolute difference in 60 matched log likelihoods on the Ahrer et al. product was below 2.2 × 10⁻¹² nat. These are implementation checks on a specific discrete model.

The study's pre-existing channel-first calculation was 10.75× faster than a shared-path per-amplitude reduction and 1.22× faster than a native matrix product on one large quadrature run. One smaller warm run favored the native product. The add-only helper has extra validation and no timing claim of its own. It does not by itself create gas paths or accelerate an existing retrieval loop.

### Review and tests

From an isolated, clean source tree corresponding to PICASO 4.1, point `PATCH` to this directory's `grey-channel.patch` and use an environment with NumPy and SciPy.

```bash
git apply --check "$PATCH"
git apply "$PATCH"
python -B -m unittest discover -s tests -p test_grey_channel.py -v
```

The patch adds only `picaso/grey_channel.py` and `tests/test_grey_channel.py`. Equivalent readable source is included here. A disposable copy of the installed 4.1 wheel contents passed these checks. No supported upstream hook to export the required slant arrays has been established. The full upstream suite, additional physical columns and a benchmark of an actual caller would be needed to evaluate integration. The study can use this local helper on its own.
