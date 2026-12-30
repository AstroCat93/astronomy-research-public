# SPDX-License-Identifier: GPL-3.0-only
"""Exercise the HDF5 slicing branch using authorized subsets in local sparse files."""
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
from prepare import GAS, read, unpack


def check(root):
    if not __debug__:
        raise ValueError('Assertions required')
    for gas in GAS:
        info = read('sources.json')[gas]
        src = unpack(root, gas, info)
        p, t, w, x = src
        ix = slice(*info['wave'])
        size = info['shape']
        with tempfile.TemporaryDirectory() as tmp:
            name = Path(tmp) / info['url'].split('/')[-1]
            with h5py.File(name, 'w') as f:
                def dataset(key, shape, chunks=True):
                    return f.create_dataset(key, shape, chunks=chunks, dtype='<f8', fillvalue=np.nan)
                dataset('p', size[:1])[:16] = p
                dataset('t', size[1:2])[4:11] = t
                dataset('bin_edges', size[2:])[ix] = w
                dataset('xsecarr', size, (1,1,1024))[:16,4:11,ix] = x
            rebuilt = unpack(Path(tmp), gas, info)
            assert all(np.array_equal(a,b) for a,b in zip(rebuilt,src,strict=True))
            with h5py.File(name, 'r+') as f:
                index = (15,10,ix.stop-1)
                f['xsecarr'][index] = f['xsecarr'][index] + 1.0
            try:
                unpack(Path(tmp), gas, info)
            except ValueError as exc:
                if 'Opacity mismatch' not in str(exc):
                    raise
            else:
                raise AssertionError('Unexpected acceptance of a changed row')
            print(gas, '112 rows round-tripped and a changed value refused')


if __name__ == '__main__':
    check(Path(sys.argv[1]))
