# SPDX-License-Identifier: GPL-3.0-only
"""Declared grids and physical stress tests. All posterior coordinates are continuous in the prior."""
import numpy as np
from pathlib import Path
from thermal.inference import observed,sigma
from thermal.constants import ERR
from scipy.stats import chi2
r=Path('posterior')
NAMES=('T0','water','methane','grey','zero')
LO=np.array([815.,-3.65,-8.,-5.]);HI=np.array([1030.,-1.85,-3.2,-.30])
ORDERS=[(2,2,2,2),(3,3,3,3),(7,9,15,33),(11,13,23,49),(15,17,31,65)]
TRUTH=np.array([[913.7,-2.71,-6.21,-2.33,-225],[850.2,-3.28,-4.71,-1.03,185],
 [1013.3,-2.14,-7.07,-3.91,341],[977.4,-2.97,-5.18,-1.82,-475],[908.1,-3.09,-4.38,-2.65,-47],[957.8,-2.38,-6.70,-1.28,139]],dtype=float)
SAMPLES=('A','B','C','D','inversion','haze','measured','alternative')
wave=np.loadtxt('cam.dat')[2:-3,0]
held=((wave>=2.64)&(wave<=2.79))|((wave>=3.25)&(wave<=3.40))
assert held.sum()==20
def prior(level):
    axes=[];weights=[]
    for n,l,h in zip(ORDERS[level],LO,HI):
        t,w=np.polynomial.legendre.leggauss(n)
        axes.append(l+(h-l)*(.5+.5*t));weights.append(w/2.)
    vals=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,4)
    mass=np.prod(np.stack(np.meshgrid(*weights,indexing='ij')),axis=0).ravel()
    assert abs(mass.sum()-1)<1e-12
    return vals,np.log(mass)
def datasets(archive=None):
    raw=archive if archive is not None else np.load(r/'truth.npz')
    out=[]
    for j,x in enumerate(TRUTH):
        s=int(j in [1,3,5])
        y=raw['truth'][j]+x[4]+sigma(s)@np.random.default_rng(761021+j).standard_normal(102)
        out.append((SAMPLES[j],y,s))
    return out+[(SAMPLES[k],observed(),k-6) for k in (6,7)]
