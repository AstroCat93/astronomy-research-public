"""Run from the LUTRA root with PYTHONPATH=Library python tests/test_constant_sky.py."""
import numpy as np

from undersampled_summary import undersampled_summary_image


def test_constant_sky():
    psf = np.zeros((8, 8))
    psf[0, 0] = 1.0
    sky = np.zeros_like(psf)
    sky[4, 4] = 1.0
    shifts = [(0, 0), (0, 1), (1, 0), (1, 1)]  # high-resolution pixels
    ref = np.stack([np.roll(sky, d, axis=(0, 1))[::2, ::2] for d in shifts])
    q = undersampled_summary_image((4, 4), 2, rng=0)
    q.add_images_to_summary(ref, psf, np.ones(4), shifts, centered_psf=False)

    def score(new):
        raw = q.find_transients(
            new, psf, np.ones(1), shifts[:1], centered_psf=False, normalization="none"
        )
        return sky.size * raw  # Undo inverse FFT normalization.

    # A repeat of the first dither should cancel everywhere.
    same = score(ref[:1])
    print("Unchanged score at (4, 4)", same[4, 4])
    np.testing.assert_allclose(same, 0.0, atol=1e-12, rtol=0)

    # Independent unit variances give Var(new - ref) = 2 on this phase.
    # An off-center change also checks the sign and Fourier conjugation.
    new = ref[:1].copy()
    new[0, 1, 3] += 1.0
    expected = np.zeros_like(sky)
    expected[2, 6] = 0.5
    np.testing.assert_allclose(score(new), expected, atol=1e-12, rtol=0)


if __name__ == "__main__":
    test_constant_sky()
