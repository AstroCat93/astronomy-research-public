# SPDX-License-Identifier: GPL-3.0-only
"""Use initial observed spectrum only. Never read follow-up noise or truth."""
from prospect.support import *
from scipy.linalg import cho_solve,cho_factor
def bli(m,t,channels,scaled=sd):
    # Linear Bayes risk gain for standardized posterior targets under each covariance.
    x=(t-t.mean(axis=0))/scaled
    b=m-m.mean(axis=0)
    rows=[]
    for c,S in zip(sl,channels):
        y=b[:,c]
        cc=S+(y.T@y)/len(y)
        a=(y.T@x)/len(y)
        u=cho_solve(cho_factor(cc,lower=True,check_finite=False),a,check_finite=False)
        rows.append((u*a).sum(0))
    v=np.asarray(rows)
    assert np.all(v>=-1e-12) and np.max(v-x.var(axis=0))<1e-9
    return v
def fisher(der,precision):
    f=[(der[c].T@p)@der[c] for p,c in zip(precision,sl)]
    prior=np.diag(gasSD**-2)
    K=prior+f[0]
    return np.array([(.5*(np.linalg.slogdet(K+r)[1]-np.linalg.slogdet(K)[1]),np.linalg.inv(K)[1,1]-np.linalg.inv(K+r)[1,1]) for r in f])
def select1(p,table):
    shape,axes=table.shape,table.axes
    # MAP class. Center on its conditional mean, with a symmetric grid-index difference.
    k=p.reshape(8,-1).sum(1).argmax()
    z=np.prod(shape[1:]);a=slice(z*k,z*(k+1))
    u=p[a]@table.X[a]/p[a].sum()
    ix=np.array([k]+[np.clip(abs(t-b).argmin(),1,len(t)-2) for t,b in zip(axes,u)])
    dirs=np.eye(4,dtype=int)[1:]
    left=np.ravel_multi_index((ix-dirs).T,shape)
    right=np.ravel_multi_index((ix+dirs).T,shape)
    jac=((table.rows(right)-table.rows(left))/np.diag(table.X[right]-table.X[left])[:,None]).T
    return jac,ix
def resample(p,n):
    f=np.cumsum(p)
    assert abs(f[-1]-1)<1e-9
    return np.searchsorted(f,(np.arange(n)+.5)/n)
def act(p,table):
    import time
    st=time.perf_counter()
    jac,ix=select1(p,table)
    f=fisher(jac,table.P)
    t=time.perf_counter()
    a=resample(p,2048);m=table.rows(a)
    large=bli(m,table.T[a],table.C)
    u=time.perf_counter()
    b=resample(p,512)
    small=bli(table.rows(b),table.T[b],table.C)
    v=time.perf_counter()
    return np.array([*f.argmax(axis=0),(large@wt).argmax(),(small@wt).argmax()]),dict(jac=jac,ix=ix,big=large,small=small,fish=f,cost=[t-st,u-t,v-u])
