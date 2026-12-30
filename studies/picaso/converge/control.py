# SPDX-License-Identifier: GPL-3.0-only
import numpy as np
from posterior import solve
from posterior.config import prior
def quantiles(level,ll):
    x,lw=prior(level)
    t=np.array([.05,.16,.84,.95])
    u=lw+ll
    mass=np.exp(u-u.max(axis=1,keepdims=True))
    mass/=mass.sum(axis=1,keepdims=True)
    order=solve.ORDERS[level]
    W=mass.reshape(len(u),*order)
    vals=[]
    for i in range(4):
        v=np.unique(x[:,i]); ww=W.sum(axis=tuple(1+k for k in range(4) if i!=k))
        vals.append([v[np.searchsorted(np.cumsum(s),t)] for s in ww])
    return np.asarray(vals).transpose(1,0,2)
