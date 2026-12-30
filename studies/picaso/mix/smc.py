# SPDX-License-Identifier: GPL-3.0-only
"""Annealed SMC with systematic resampling and independent-prior Metropolis steps."""
from mix.defs import *
BETA=np.array([.08,.25,.60,1.])
def sampler(ll,seed):
    """ll [replicate,cases,4,m]. Pre-evaluate fresh prior proposals, no surrogate scores."""
    r,c,j,m=ll.shape
    assert j==4 and np.isfinite(ll).all()
    res=np.empty((r,c));wgt=np.empty((r,c,m));use=np.empty((r,c,m),int)
    accept=np.zeros((r,c,3),int);n_eff=np.empty((r,c,j))
    for z in range(r):
        rng=np.random.default_rng(seed+z)
        y=ll[z,:,0].copy();idx=np.tile(np.arange(m),(c,1))
        logZ=np.zeros(c);prev=0.
        for step,b in enumerate(BETA):
            l=(b-prev)*y
            inc=logsumexp(l,axis=1)
            logZ+=inc-np.log(m)
            p=np.exp(l-inc[:,None]);n_eff[z,:,step]=1/np.sum(p*p,axis=1)
            if step==3:break
            # Independent of the pre-generated proposal spectra.
            u=(rng.random((c,1))+np.arange(m))/m
            cs=p.cumsum(axis=1);cs[:,-1]=1.
            ix=np.array([np.searchsorted(v,q,side='right') for v,q in zip(cs,u)])
            idx=np.take_along_axis(idx,ix,axis=1);y=np.take_along_axis(y,ix,axis=1)
            prop=ll[z,:,step+1]
            ok=np.log(rng.random((c,m)))<b*(prop-y)
            accept[z,:,step]=ok.sum(axis=1)
            y=np.where(ok,prop,y)
            idx=np.where(ok,np.arange(m)+(step+1)*m,idx)
            prev=b
        assert np.array_equal(y,np.take_along_axis(ll[z].reshape(c,-1),idx,axis=1))
        res[z]=logZ;wgt[z]=p;use[z]=idx
    return res,use,wgt,accept,n_eff
def pilot():
    from scipy.stats import truncnorm
    mean=np.array([.34,.72]);sd=np.array([.12,.078]);a=-mean/sd;b=(1-mean)/sd
    true=np.log(ndtr(b)-ndtr(a)).sum()
    mu,variance=truncnorm.stats(a,b,loc=mean,scale=sd,moments='mv')
    x=np.random.default_rng(42019000).random((32,4,512,2))
    ll=-.5*((((x-mean)/sd)**2).sum(axis=3)+2*np.log(sd*np.sqrt(2*np.pi)).sum())
    L,U,Wt,A,ess=sampler(ll[:,None],42019010)
    g=(logsumexp(L)-np.log(32))
    norm=Wt[:,0]*np.exp(L-logsumexp(L))
    s=x.reshape(32,-1,2)[np.arange(32)[:,None],U[:,0]]
    post=np.einsum('ij,ijk->k',norm,s)
    print('log integral and standardized mean errors',g-true,(post-mu)/np.sqrt(variance))
    assert abs(g-true)<.08 and max(abs(post-mu)/np.sqrt(variance))<.05
    const=sampler(np.full((5,3,4,64),-662.22),42100000)
    assert np.max(abs(const[0]+662.22))<1e-10 and np.all(const[3]==64)
    print('PASS constant and normalized Gaussian')
if __name__=='__main__':pilot()
