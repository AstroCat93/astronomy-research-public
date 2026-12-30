# SPDX-License-Identifier: GPL-3.0-only
"""Positive-measure conditional quadrature and full Gaussian predictive mixtures."""
import numpy as np
from scipy.special import logsumexp,ndtr
from scipy.optimize import brentq
from posterior.config import ERR,LO,HI,held,sigma,prior,ORDERS
from functools import lru_cache
QS=np.array([.05,.16,.84,.95])
@lru_cache(None)
def measure(level):
    x,l=prior(level)
    axes=[np.unique(v,return_inverse=True) for v in x.T]
    cells=[]
    for j,(axis,ix) in enumerate(axes):
        edges=np.r_[0,np.cumsum(np.polynomial.legendre.leggauss(len(axis))[1]/2)]
        edges[-1]=1.
        cells.append((LO[j]+(HI[j]-LO[j])*edges,ix))
    return x,l,cells
@lru_cache(None)
def instrument(noise,train):
    L=sigma(noise)
    S=L@L.T+750.**2
    ix=np.where(~held if train else np.ones(102,bool))[0]
    G=S[np.ix_(ix,ix)]
    H=np.linalg.cholesky(G)
    inv=np.linalg.solve(H,np.eye(len(ix)))
    norm=len(ix)*np.log(2*np.pi)+2*np.log(H.diagonal()).sum()
    off=750.**2*(inv.T@(inv@np.ones(len(ix))))
    var=750.**2*(1-off.sum())
    if train:
        B=S[held][:,ix]@inv.T@inv
        V=S[held][:,held]-B@S[ix][:,held]
    else:B=V=None
    return ix,inv,norm,off,var,B,V
def ll_matrix(b,Y):
    s=np.empty((2,len(Y),len(b)))
    for tr in (0,1):
        for n in (0,1):
            ix,inv,norm,*_=instrument(n,tr)
            a=(Y[n::2][:,ix]-21000)@inv.T
            u2=np.einsum('ij,ij->i',a,a)
            for lo in range(0,len(b),16384):
                r=slice(lo,lo+16384)
                z=(b[r][:,ix]-21000)@inv.T
                s[tr,n::2,r]=-.5*(norm+u2[:,None]+np.einsum('ij,ij->i',z,z)-2*a@z.T)
    return s
def max_whitened(residual):
    # Both complete metrics. Restricting to a principal block cannot increase the norm.
    out=[]
    for n in (0,1):
        R=instrument(n,0)[1]
        z=residual@R.T
        out.append(np.einsum('ij,ij->i',z,z))
    return np.sqrt(np.maximum(*out))
def intervals(cells,rows,w,off,v,order):
    q=[]
    for edges,ix in cells:
        mass=np.bincount(ix[rows],weights=w,minlength=len(edges)-1)
        f=np.r_[0,np.cumsum(mass)]
        f[-1]=1.
        q.append(np.interp(QS,f,edges))
    # Integrate the Gaussian offset conditional distribution. At |z|>12 the tail is <2e-33.
    sd=np.sqrt(v);x=off[order];p=w[order];f=np.r_[0,np.cumsum(p)]
    def cdf(t):
        i,j=np.searchsorted(x,[t-12*sd,t+12*sd])
        return f[i]+p[i:j]@ndtr((t-x[i:j])/sd)
    q.append([brentq(lambda t:cdf(t)-a,x[0]-12*sd,x[-1]+12*sd,xtol=1e-8) for a in QS])
    return np.array(q)
def summary(level,b,Y,ll,groups,logfactor=None):
    x,L,cell=measure(level)
    nc=ORDERS[level][-1]
    rows=(np.asarray(groups)[:,None]*nc+np.arange(nc)).ravel()
    X=x[rows];lp=L[rows]
    if logfactor is not None:lp+=np.repeat(logfactor,nc)
    assert len(rows)==len(b)==ll.shape[-1]
    answer=[{} for _ in Y]
    for tr,name in enumerate(['all','train']):
        for n in (0,1):
            ix,inv,norm,coef,V,B,Vh=instrument(n,tr)
            cbase=b[:,ix]@(-coef)
            cs=np.argsort(cbase)
            if tr:hm=b[:,held]-b[:,ix]@B.T
            for j in range(n,len(Y),2):
                y=Y[j];llj=ll[tr,j]
                k=lp+llj
                z=logsumexp(k);pivot=k.argmax()
                w=np.exp(k-k[pivot]);w/=w.sum()
                off=cbase+y[ix]@coef
                origin=np.r_[X[pivot],off[pivot]]
                delta=np.column_stack([X,off])-origin
                center=w@delta
                mu=origin+center
                delta-=center
                cov=(delta.T*w)@delta
                cov[4,4]+=V
                sd=np.sqrt(cov.diagonal())
                assert np.all(sd>0)
                fit=w@b+mu[4]
                edge=max(np.max(w@(X<(LO+.05*(HI-LO)))),np.max(w@(X>(HI-.05*(HI-LO)))))
                ints=intervals(cell,rows,w,off,V,cs)
                v=dict(mean=mu,sd=sd,interval=ints,fit=fit,logZ=z,best=-2*llj.max()-norm,edge=edge)
                if tr:
                    ave=w@hm
                    resid=hm-ave
                    C=Vh+(resid.T*w)@resid
                    pred=ave+B@y[ix]
                    dh=y[held]-pred
                    v.update(held_prediction=pred,held_cov=C,held_sd=np.sqrt(np.diag(C)),held_quad=dh@np.linalg.solve(C,dh))
                answer[j][name]=v
    for a in answer:
        a['score']=a['all']['logZ']-a['train']['logZ']
        a['screen']=bool(a['all']['best']<=145.789 and a['train']['held_quad']<=45.315 and a['all']['edge']<=.5)
    return answer
def mx(x):return float(np.max(abs(x)))
def compare(z,ref,reference=False):
    a={}
    for key in ('all','train'):
        u=z[key];v=ref[key]
        m=dict(mean=mx((np.asarray(u['mean'])-v['mean'])/v['sd']),
               width=mx(np.asarray(u['sd'])/v['sd']-1),
               intervals=mx((np.asarray(u['interval'])-v['interval'])/np.array(v['sd'])[:,None]),
               prediction=mx((np.asarray(u['fit'])-v['fit'])/ERR),logZ=abs(u['logZ']-v['logZ']))
        if key=='train':
            m.update(held=mx((np.asarray(u['held_prediction'])-v['held_prediction'])/ERR[held]),
               held_width=mx(np.asarray(u['held_sd'])/v['held_sd']-1),held_quad=abs(u['held_quad']-v['held_quad']))
        for k,s in m.items():a[k]=max(a.get(k,0.),float(s))
    a['score']=abs(z['score']-ref['score'])
    lim=dict(mean=.03,width=.03,intervals=.1,logZ=.03,score=.03,prediction=.03,held=.03,held_width=.03,held_quad=.25)
    if reference:lim=dict(mean=.1,width=.05,intervals=.2,logZ=.1,score=.1,prediction=.1,held=.1,held_width=.05)
    a['passed']=bool(all(a[k]<=v for k,v in lim.items()))
    return a
