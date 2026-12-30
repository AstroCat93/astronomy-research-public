# SPDX-License-Identifier: GPL-3.0-only
"""Optional, separate 64-case convergence challenge using the full native-factor cube."""
import json
from pathlib import Path
import numpy as np
from converge.cases import data
from converge.likelihood import ll_matrix, summary, compare
from posterior.config import ORDERS


def checks(fits):
    rows = []
    for small, fine in zip(fits['dense3'], fits['dense4'], strict=True):
        result = compare(small, fine, True)
        result['screen'] = fine['screen']
        result['accepted'] = bool(result['passed'] and result['screen'])
        rows.append(result)
    return rows


def main():
    from posterior import solve
    from posterior.model import GreyBatch
    fine = np.load('work/paired/full/factor_b.npy', mmap_mode='r')
    assert fine.shape == (513825, 102)
    small, _ = solve.products(3, GreyBatch('factor'), 'factor')
    y = data()[1]
    fits = {}
    for level, b in [(3, small), (4, fine)]:
        values = []
        for i in range(0,64,4):
            ys = y[i:i+4]
            values.extend(summary(level, b, ys, ll_matrix(b,ys), np.arange(len(b)//ORDERS[level][-1])))
        fits['dense'+str(level)] = values
    rows = checks(fits)
    Path('work/qualification.json').write_text(json.dumps(rows,indent=2))
    print('converged, accepted', sum(r['passed'] for r in rows), sum(r['accepted'] for r in rows))


if __name__ == '__main__':
    main()
