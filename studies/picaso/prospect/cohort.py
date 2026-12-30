# SPDX-License-Identifier: GPL-3.0-only
from prospect.meta import *
from mix.defs import fractions,lo,hi,weights
N=192
main=128
def contrast(i):
 w=meta[i][0]
 def band(a,b):
    x=(w>=a)&(w<b);assert x.sum()>=4
    return x/x.sum()
 return (band(3.23,3.43)-.5*band(3.05,3.19)-.5*band(3.56,3.70) if i==0
      else band(4.22,4.44)-.5*band(4.02,4.14)-.5*band(4.56,4.70))
A=block_diag(contrast(0),contrast(1),np.zeros((0,sizes[2])))
sig=np.array([(contrast(j)@cov(j)@contrast(j))**.5 for j in (0,1)])
def generate(part):
    r=np.random.default_rng(61531131+part)
    n=(main,N-main)[part]
    x=r.uniform(lo,hi,(n,3));t=r.integers(0,2,n);j=r.choice(4,size=n,p=weights()[:4]*2)
    if part:alt=np.column_stack((r.uniform(-4.35,-3.65,n),r.uniform(.16,.32,n),fractions[j]*10**r.uniform(-.18,.18,n),r.uniform(-30,30,n),18+67*t))
    else:alt=np.column_stack((np.full(n,-4.),np.full(n,.225),fractions[j],np.zeros(n),130*t))
    e=[r.normal(size=(n,sizes[k]))@np.linalg.cholesky(cov(k)).T for k in (0,0,1,2)]
    v=r.normal(size=(n,2))*sig
    return (x,4*t+j,alt,e[0],np.hstack(e[1:]),v)
def cohort():
 return [np.concatenate(z) for z in zip(generate(0),generate(1))]
