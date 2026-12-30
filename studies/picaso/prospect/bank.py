# SPDX-License-Identifier: GPL-3.0-only
"""Atmospheric support only. Independent of generated data and decisions."""
import time, sys, shutil
start=time.perf_counter()
from prospect.support import *
def path(i,j):return W/f'bank{i}_{j}.npy'
def worker(level,h,out=None):
    from prospect.physical import Shared
    now=time.perf_counter()
    b=Shared()
    assert level in [0,1] and h in [0,1] and get('dev')['per']*5488<3000
    ax,_=loadgrid(level);n,m,l=shapes[level]
    form=(4,n,m,l,nb)
    if out is None:
        assert not path(level,h).exists()
        assert shutil.disk_usage(W).free>np.prod(form)*8+384*2**20
        out=np.lib.format.open_memmap(path(level,h),mode='w+',dtype='float64',shape=form)
    assert out.shape==form
    first=time.perf_counter()
    for i,a in enumerate(ax[0]):
        for j,c in enumerate(ax[1]):
            out[:,i,j]=b.run(np.array([a,c]),ax[2],h)
        if i%5==0:print(level,h,i,'elapsed',round(time.perf_counter()-start,1),'rss',rss(),flush=True)
    assert b.nfill==1 and b.nhit==n*m-1
    if isinstance(out,np.memmap):out.flush()
    test=out[:,[0,n//2,n-1],[0,m//2,m-1]].copy()
    assert np.isfinite(test).all()
    np.savez_compressed(D/f'witness{level}_{h}.npz',spectra=test,gas=np.stack([x[[0,len(x)//2,-1]] for x in ax[:2]]),grey=ax[2])
    wall=time.perf_counter()-start
    d=dict(level=level,profile=h,wall=wall,imports=now-start,init=first-now,forward=time.perf_counter()-first,cpu=time.process_time(),rss=rss(),affinity=binding(),gas=n*m,spectra=int(np.prod(form[:-1])))
    put(f'bank{level}_{h}',d);print(d)
if __name__=='__main__':worker(*map(int,sys.argv[1:]))
