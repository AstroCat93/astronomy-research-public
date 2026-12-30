# SPDX-License-Identifier: GPL-3.0-only
import os,json,sys,time,resource
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from scipy.stats import qmc
from posterior.config import ERR,LO,HI,held
from functools import lru_cache

@lru_cache(None)
def noise(tr):
    ix=np.flatnonzero(~held if tr else np.ones(102,bool))
    w=1/ERR[ix]**2
    V=1./(1/750.**2+w.sum())
    norm=len(ix)*np.log(2*np.pi)+2*np.log(ERR[ix]).sum()+np.log(750.**2/V)
    return ix,w,V,norm
def score(y,b,tr):
    """Rank-one marginalized Gaussian. Y cases × 102, B points × 102."""
    ix,w,V,norm=noise(tr)
    x=y[:,ix]-21000.
    a=b[:,ix]-21000.
    f=x@w;g=a@w
    # Remove the fitted common mode before forming the Gram matrix.
    x-=f[:,None]*V;a-=g[:,None]*V
    f*=V;g*=V
    d=(f[:,None]-g)**2/750.**2
    d+=(np.einsum('ij,j,ij->i',x,w,x)[:,None]+np.einsum('ij,j,ij->i',a,w,a)[None,:])-2*((x*w)@a.T)
    return -.5*(d+norm),f,g

def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
def tic():
    return time.perf_counter()
