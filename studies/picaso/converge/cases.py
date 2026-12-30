# SPDX-License-Identifier: GPL-3.0-only
"""Fresh conditional trials. No table access in the offline observer."""
from pathlib import Path
import numpy as np
from posterior.config import LO,HI,wave,held,sigma,observed
ROOT=Path('converge')
WORK=Path('work/paired')
NAMES=['A','B','C','D','inversion','haze','observed','stress']
def coordinates():
    rng=np.random.default_rng(31007197)
    z=LO+rng.random((64,4))*(HI-LO)
    return np.vstack([np.column_stack([z,rng.normal(0,750,64)]),[924.6,-3.30,-5.36,-2.74,101],[943.9,-2.66,-5.78,-2.06,-208]])
def data():
    ar=np.load(ROOT/'cases.npz')
    assert np.array_equal(ar['truth'],coordinates())
    noisy=np.array([row+x[4]+sigma(i%2)@np.random.default_rng(31030000+i).standard_normal(102)
                for i,(row,x) in enumerate(zip(ar['pred'],ar['truth']))])
    return np.vstack([noisy[:4],noisy[64:],observed(),observed()]),noisy[:64]
def generate():
    from posterior.model import Stock,GreyBatch
    from time import perf_counter
    t=perf_counter()
    s=Stock();f=GreyBatch('factor')
    inputs=coordinates();out=[]
    for j,x in enumerate(inputs):
        kind='slope' if j<64 else ('inversion' if j==64 else 'haze')
        out.append(s.sweep(x[:3],x[3:4],kind)[0])
        if j in (0,1,2,3,64):
            err=np.max(abs(out[-1]-f.sweep(x[:3],x[3:4],kind)[0]));print('API agreement',j,err)
            assert err<1e-6
        if j==65:
            try:f.sweep(x[:3],x[3:4],kind)
            except ValueError as exc:print('proper refusal',exc)
            else:raise AssertionError('non-grey must refuse')
        if j%10==0:print(j,perf_counter()-t)
    np.savez_compressed(ROOT/'cases.npz',truth=inputs,pred=np.array(out))
    print('public generation pass',len(out),perf_counter()-t)
if __name__=='__main__':generate()
