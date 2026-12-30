# SPDX-License-Identifier: GPL-3.0-only
"""Generate the same six injections using the installed public forward method."""
import numpy as np
from posterior.config import TRUTH, observed, sigma, held
from posterior.model import Stock, GreyBatch, profile, inputs
from review.grey_channel import grey_channel
from assess import write


def likelihood(y, model, keep):
    # A fresh direct Gaussian calculation on the same public measurements.
    l = sigma(model)
    cov = (l @ l.T + 750.**2)[np.ix_(keep,keep)]
    c = np.linalg.cholesky(cov)
    z = np.linalg.solve(c, (observed() - y)[:,keep].T)
    return -.5 * (np.sum(z*z, axis=0) + len(c)*np.log(2*np.pi)) - np.log(np.diag(c)).sum()


def main():
    stock = Stock()
    shared = GreyBatch('binfirst')
    names = ['slope'] * 4 + ['inversion', 'haze']
    native = []
    errors = []
    differences = []
    for x, family in zip(TRUTH, names):
        y = stock.sweep(x[:3], x[3:4], family, native=True)[0]
        native.append(y)
        if family != 'haze':
            b = stock.W @ y
            _, col = inputs(shared._o, shared._s, profile(x[0], family), *x[1:3])
            g, a, v, base = shared._paths(col)
            k = np.array([-5.,x[3],-.3])
            z = stock.sweep(x[:3], k, family, native=True)
            direct = shared.sweep(x[:3], k, family, native=True)
            core = grey_channel(g, a, v, base, 10.**k, shared._W)
            batch = shared.sweep(x[:3], k, family)
            for model in (0, 1):
                for keep in (np.ones(102, bool), ~held):
                    a_ll = likelihood(core, model, keep)
                    b_ll = likelihood(np.stack([stock.W @ y0 for y0 in z]), model, keep)
                    differences.append(np.max(abs(a_ll-b_ll)))
            errors.append([np.max(abs(y-z[1])), np.max(abs(z-direct)),
                           np.max(abs(core-z@stock.W.T)), np.max(abs(core-batch)),
                           np.max(abs(core[1]-b))])
        else:
            try:
                shared.sweep(x[:3], x[3:4], family)
            except ValueError as exc:
                if 'non-grey' not in str(exc):
                    raise
            else:
                raise AssertionError('Unexpected acceptance of a non-grey column')
    assert max(np.max(errors),max(differences)) < 1e-6
    native = np.array(native)
    np.savez('posterior/truth.npz', native=native, truth=np.stack([stock.W @ y for y in native]))
    info = dict(columns=['stock_self','native_vs_stock','helper_vs_stock',
                         'helper_vs_batch','central_vs_stock'], units='ppm', errors=errors,
                spectra=len(errors)*3, non_grey_refused=True, real_nll_max_nat=max(differences),
                likelihood_count=3*len(differences))
    write('work/stock-check.json', info)
    print(info)


if __name__ == '__main__':
    main()
