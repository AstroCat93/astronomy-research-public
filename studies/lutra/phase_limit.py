"""Separate limitation check, excluded from the proposed upstream patch."""
import numpy as np
from undersampled_summary import undersampled_summary_image

psf = np.zeros((8, 8))
psf[0, 0] = 1.0
signal = np.zeros_like(psf)
signal[4, 4], signal[3, 3] = 7.0, -9.0
ref_shifts = [(0, 0), (0, 1), (1, 0), (1, 1)]
new_shifts = [ref_shifts[0], ref_shifts[3]]
science = np.stack([np.roll(signal, d, (0, 1))[::2, ::2] for d in new_shifts])
q = undersampled_summary_image((4, 4), 2, rng=0)
q.add_images_to_summary(np.zeros((4, 4, 4)), psf, np.array([1., 2., 1., 3.]),
                        ref_shifts, centered_psf=False)
m = q.find_transients(science, psf, np.array([2., 4.]), new_shifts,
                      centered_psf=False, normalization='counts')
observed = m[[4, 3], [4, 3]]
# The zero-phase variance is 1^2 + 2^2 = 5. At odd/odd it is 3^2 + 4^2 = 25.
# A single global denominator scales the second returned value by 5 / 25.
np.testing.assert_allclose(observed, [7., -1.8], atol=1e-11, rtol=0)
print('Separate counts limitation reproduced. Input [7, -9], output', observed)
