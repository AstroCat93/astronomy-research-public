# SPDX-License-Identifier: GPL-3.0-only
"""Opt-in integration helper for separable, non-negative grey optical depth."""
import numpy as np
from scipy.sparse import isspmatrix_csr


def grey_channel(log_gas, unit_slant, area, base, amplitude, response):
    """Integrate transmission for one fixed column and several grey amplitudes.

    log_gas has shape (shells, wavelengths) and is natural log transmission.
    The optical depth increment is amplitude[:, None] * unit_slant[None, :].
    The 1-D area and constant base have the desired depth unit, e.g. ppm.
    response is a normalized float64 CSR matrix (channels, wavelengths).
    Return a dense (amplitudes, channels) array. No state is cached or changed.

    The caller must guarantee that opacity is separable in this form and
    the column, geometry, gas and channel weights do not vary with amplitude.
    Do not pass wavelength-dependent clouds or change pressure masks here.
    """
    for a in (log_gas, unit_slant, area, amplitude):
        if type(a) is not np.ndarray or a.dtype != np.float64 or not np.isfinite(a).all():
            raise ValueError("Expected finite float64 arrays")
    if log_gas.ndim != 2 or not log_gas.size or np.any(log_gas > 0):
        raise ValueError("Invalid log transmission")
    shells, waves = log_gas.shape
    if unit_slant.shape != (shells,) or area.shape != (shells,):
        raise ValueError("Expected one optical depth and area per shell")
    if amplitude.ndim != 1 or not amplitude.size:
        raise ValueError("Expected a nonempty vector of amplitudes")
    if min(unit_slant.min(), area.min(), amplitude.min()) < 0:
        raise ValueError("Negative depth, area or amplitude")
    if type(base) not in (float, np.float64) or not np.isfinite(base) or base <= 0:
        raise ValueError("Expected a positive, finite base depth")
    if (not isspmatrix_csr(response) or response.dtype != np.float64
            or not response.shape[0] or response.shape[1] != waves
            or not np.isfinite(response.data).all() or np.any(response.data < 0)):
        raise ValueError("Expected a nonnegative float64 CSR channel matrix")
    norm = response @ np.ones(waves)
    if not np.allclose(norm, 1.0, rtol=0., atol=1e-10):
        raise ValueError("Channel response does not integrate to unity")
    with np.errstate(over="raise", invalid="raise", under="ignore"):
        gas = response @ np.exp(log_gas).T
        trans = np.exp(-amplitude[:, None] * unit_slant) * area
        depth = (base + area.sum()) * norm - trans @ gas.T
    if not np.isfinite(depth).all() or (depth <= 0).any():
        raise FloatingPointError("Nonphysical depth")
    return depth
