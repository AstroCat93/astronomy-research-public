# SPDX-License-Identifier: GPL-3.0-only
from prospect.cohort import *
import os,resource
from mix.defs import gl
shapes=[(24,32,52),(38,52,76)]
gasSD=(hi-lo)/np.sqrt(12)
wt=np.array([.50,.20,.15,.15])
sd=np.r_[gasSD[1],gasSD[0],np.sqrt(2./9.),.5]
def loadgrid(level):
    vec,prob=zip(*(gl(n,j) for j,n in enumerate(shapes[level])))
    return vec,prob
def support(level):
    axes,p=loadgrid(level)
    shape=(8,*shapes[level]);n=np.prod(shape)
    idx=np.unravel_index(np.arange(n),shape)
    coords=np.column_stack([f[i] for f,i in zip(axes,idx[1:])])
    cl=idx[0]
    logp=np.log(weights())[cl]
    for q,k in zip(p,idx[1:]):logp+=np.log(q[k])
    assert abs(np.exp(logp).sum()-1)<1e-10
    T=np.column_stack([coords[:,1],coords[:,0],(cl%4>=2),cl>=4])
    return shape,axes,p,logp,coords,T
def rss():return resource.getrusage(0).ru_maxrss/1024.
def binding():return sorted(os.sched_getaffinity(0))
