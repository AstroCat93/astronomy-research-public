# SPDX-License-Identifier: GPL-3.0-only
import unittest
import numpy as np
from scipy.sparse import csr_matrix

if __package__ == 'review':
    from .grey_channel import grey_channel
else:
    from picaso.grey_channel import grey_channel


class TestGrey(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(805031)
        g = -10. ** rng.uniform(-14, 5, (43, 91))
        a = 10. ** rng.uniform(-7, 4, 43)
        v = rng.uniform(0, 7, 43)
        w = rng.uniform(0, 1, (13, 91))
        w[w < .8] = 0.
        self.args = [g, a, v, 23000., np.array([1e-5, 0., 0.3, 0.3, 1e-9]),
                     csr_matrix(w / w.sum(axis=1)[:, None])]

    def check_values(self):
        g, a, v, base, k, w = self.args
        copies = [x.copy() if hasattr(x, 'copy') else x for x in self.args]
        expected = np.array([w @ (base - v @ np.expm1(g-(u*a)[:, None])) for u in k])
        got = grey_channel(*self.args)
        self.assertEqual(got.shape, expected.shape)
        np.testing.assert_allclose(got, expected, rtol=0., atol=1e-8)
        for x, y in zip(self.args[:-1], copies[:-1]):
            np.testing.assert_array_equal(x, y)
        self.assertEqual((w != copies[-1]).nnz, 0)

    def test_direct_equivalence(self):
        self.check_values()

    def test_transparent_and_opaque(self):
        self.args[0].fill(0.)
        self.args[1].fill(0.)
        self.check_values()
        self.args[0].fill(-1.e4)
        self.check_values()

    def test_reject_invalid(self):
        g, a, v, _, k, w = self.args
        for i, x in [(0,-g), (0,g.astype('f4')), (0,g+np.nan), (1,a[:,None]),
                     (1,-a), (1,a[::-2]), (2,-v), (3,0.), (4,-k), (4,k[:0]),
                     (5,w.toarray()), (5,w[:, :-1]), (5,-w), (5,2*w)]:
            with self.subTest(i=i, shape=np.shape(x)):
                args = self.args.copy()
                args[i] = x
                with self.assertRaises(ValueError):
                    grey_channel(*args)
