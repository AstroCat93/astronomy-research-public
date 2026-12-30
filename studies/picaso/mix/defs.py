# SPDX-License-Identifier: GPL-3.0-only
"""Independent conditional physics and model hypotheses, see PLAN.md."""
import json,sys,time,resource,os
from pathlib import Path
import numpy as np
from scipy.special import logsumexp,ndtr
from aeros.common import score,noise,held,ERR,tic,rss
D=Path('mix');W=Path('work/mix')
N=96;R=8;M=256
lo=np.array([-3.35,-8.,-3.8]);hi=np.array([-2.15,-5.8,-1.4])
T0=927.35
fractions=np.array([0.,1.e-9,7.5e-5,5.e-4])
models=['S0','St','Sm','Ss','I0','It','Im','Is']
def weights(p0=.5,pI=.5,w=np.ones(3)/3):
    return np.kron([1-pI,pI],np.r_[p0,(1-p0)*np.array(w)])
priors={'average':weights(),'dry':weights(.80,.20),'rich':weights(.20,.80),'heavy':weights(w=[.05,.25,.70])}
def put(name,o):
    def convert(k):
        if isinstance(k,np.ndarray):return k.tolist()
        if isinstance(k,np.generic):return k.item()
        raise TypeError(str(k))
    (D/(name+'.json')).write_text(json.dumps(o,default=convert,allow_nan=False,separators=(',',':'))+'\n')
def read(name):return json.loads((D/(name+'.json')).read_text())
def gl(d,j):
    a,b=np.polynomial.legendre.leggauss(d)
    return lo[j]+.5*(a+1)*(hi[j]-lo[j]),b*.5
def grid(arm):
    q={'q1':(18,24,56),'q2':(29,39,96)}[arm]
    (a,x),(b,y),(c,z)=[gl(d,j) for j,d in enumerate(q)]
    return np.column_stack((a.repeat(len(b)),np.tile(b,len(a)))),np.kron(x,y),c,z
def bank():
    return np.array([lo[:2]+(hi[:2]-lo[:2])*np.random.default_rng(42021100+r).random((4,M,2)) for r in range(R)])
def design():
    rng=np.random.default_rng(42010177)
    x=rng.uniform(lo,hi,(N,3))
    i=rng.integers(0,2,size=N)
    haz=rng.choice(4,size=N,p=weights()[:4]*2)
    mu=rng.normal(size=N)*750
    n=rng.normal(size=(N,102))*ERR
    return x,4*i+haz,mu,n
def data():return np.load(D/'observations.npz')['y']
def kl(v):
    w=noise(0)[1];V=noise(0)[2]
    d=np.sqrt(np.maximum(0,(v*v)@w-V*(v@w)**2))
    return np.stack([d,.5*d*d,2*ndtr(d/2)-1,ndtr(-d/2)],axis=-1)
