# SPDX-License-Identifier: GPL-3.0-only
"""Exact Gaussian elimination of a common offset and nonlinear tensor quadrature."""
from posterior.config import *
from scipy.special import logsumexp
from scipy.linalg import solve_triangular
from time import perf_counter as now
from pathlib import Path
from assess import write
import json
MAX=1400.
def mx(x):return float(np.max(np.abs(x)))
def products(level,engine,method,native=False):
    pars,lw=prior(level)
    nc=ORDERS[level][-1];k=pars[:nc,3]
    b=np.empty((len(pars),102))
    full=np.empty((len(pars),7712)) if native else None
    if method!='stock':
        engine.clear();engine.method=method
    t0=now()
    for i in range(0,len(pars),nc):
        x=pars[i,:3]
        # No retained output between products. The source tables remain warm.
        if native:
            v=engine.sweep(x,k,native=True)
            full[i:i+nc]=v
            b[i:i+nc]=(engine._W@v.T).T
        else:b[i:i+nc]=engine.sweep(x,k)
        if i%int(nc*np.prod(ORDERS[level][1:3]))==0:
            if level>=2:print('temperature',level,method,i,len(pars),round(now()-t0,3),flush=True)
        if now()-t0>MAX:raise TimeoutError((level,method,i+nc,now()-t0))
    return b,full

def conditional(X,lp,models,obs,noise,train):
    # Shift before whitening to avoid large physical offsets in dot products.
    ii=np.where(~held if train else np.ones(102,bool))[0]
    hh=np.flatnonzero(held)
    L=sigma(noise);E=L@L.T
    S=E+750.**2
    G=S[np.ix_(ii,ii)];ch=np.linalg.cholesky(G)
    inv=np.linalg.inv(G)
    offset=750.**2 * inv.sum(axis=1)
    condvar=750.**2*(1-offset.sum())
    assert condvar>0
    u=solve_triangular(ch,(models[:,ii]-21000).T,lower=True,check_finite=False)
    umag=np.einsum('ij,ij->j',u,u)
    norm=np.log(2*np.pi)*len(ii)+2*np.log(np.diag(ch)).sum()
    v=solve_triangular(ch,np.stack([y[ii]-21000 for _,y in obs]).T,lower=True,check_finite=False)
    kernel=v.T@u
    common=offset@(models[:,ii]-21000).T
    del u
    if train:
        B=S[np.ix_(hh,ii)]@inv
        Si=S[np.ix_(hh,hh)]-B@S[np.ix_(ii,hh)]
        mean0=models[:,hh]-models[:,ii]@B.T
    res={};scores=[]
    for i,(tag,y) in enumerate(obs):
        chi=umag+(v[:,i]@v[:,i])-2*kernel[i]
        ll=-.5*(chi+norm)
        scores.append(ll)
        Z=logsumexp(lp+ll)
        pivot=np.argmax(lp+ll)
        wt=np.exp((lp+ll)-(lp+ll)[pivot]);wt/=wt.sum()
        doff=(y[ii]-21000)@offset-common
        origin=np.r_[X[pivot],doff[pivot]]
        delta=np.column_stack((X,doff))-origin
        center=wt@delta
        mu=origin+center
        delta-=center
        covariance=(delta.T*wt)@delta
        covariance[4,4]+=condvar
        sd=np.sqrt(np.diag(covariance))
        pred=wt@models+mu[4]
        edge=np.column_stack((wt@(X<LO+.05*(HI-LO)),wt@(X>HI-.05*(HI-LO))))
        # Check the marginal likelihood independently via a penalized offset profile and determinant lemma.
        verify=np.unique([0,len(chi)//2,len(chi)-1,np.argmin(chi)])
        LE=np.linalg.cholesky(E[np.ix_(ii,ii)])
        z=solve_triangular(LE,np.ones(len(ii)),lower=True)
        a=solve_triangular(LE,(y[ii]-models[verify][:,ii]).T,lower=True)
        V=1/(1/750.**2+z@z)
        d=V*(z@a)
        q=np.sum((a-z[:,None]*d)**2,axis=0)+(d/750.)**2
        direct=-.5*(q+np.log(2*np.pi)*len(ii)+2*np.log(np.diag(LE)).sum()+np.log(750.**2/V))
        assert mx(ll[verify]-direct)<=1e-6 and mx(d-doff[verify])<1e-6 and abs(condvar-V)<1e-5
        a0=chi.argmin()
        res[tag]=dict(mean=mu,sd=sd,cov=covariance,fit=pred,logZ=Z,edge=edge,best=float(chi[a0]),
                      top=wt.max(),check=mx(ll[verify]-direct),V=condvar,minimum_point=np.r_[X[a0],doff[a0]])
        if train:
            hm=wt@mean0
            cent=mean0-hm
            covh=Si+(cent.T*wt)@cent
            yh=hm+B@y[ii]
            delta=y[hh]-yh
            res[tag].update(held_prediction=yh,held_cov=covh,held_quad=delta@np.linalg.solve(covh,delta))
    return res,np.stack(scores)

def infer(level,models,obs):
    pars,lp=prior(level)
    results={k:{} for k in SAMPLES};ll=[]
    for train in [False,True]:
        for noise in range(2):
            use=[(tag,y) for tag,y,s in obs if s==noise]
            v,s=conditional(pars,lp,models,use,noise,train)
            for key,row in v.items():results[key]['train' if train else 'all']=row
            ll.append(s)
    for key,z in results.items():
        z['predictive_logp']=z['all']['logZ']-z['train']['logZ']
        z['edge_ok']=bool(np.max(z['all']['edge'])<=.5)
        z['fit_ok']=bool(z['all']['best']<=chi2.ppf(.999,97))
        z['held_ok']=bool(z['train']['held_quad']<=chi2.ppf(.999,held.sum()))
    return results,np.vstack(ll)
def metrics(a,b):
    # b is the finer order / reference.
    return dict(mean=mx((np.array(a['mean'])-b['mean'])/np.array(b['sd'])),sd=mx(np.array(a['sd'])/b['sd']-1),
             prediction=mx((np.array(a['fit'])-b['fit'])/ERR),logZ=abs(a['logZ']-b['logZ']))
def compare(a,b):
    out={}
    for tag in SAMPLES:
        d={k:metrics(a[tag][k],b[tag][k]) for k in ('all','train')}
        d['held_score']=abs(a[tag]['predictive_logp']-b[tag]['predictive_logp'])
        d['converged']=all(v['mean']<=.1 and v['sd']<=.05 and v['prediction']<=.1 and v['logZ']<=.1 for v in [d['all'],d['train']])
        d['equivalent']=d['held_score']<=1e-6 and all(v['mean']<=1e-7 and v['sd']<=1e-7 and v['logZ']<=1e-6 for v in [d['all'],d['train']])
        out[tag]=d
    return out
def score_pair(a,b):
    c=compare(a,b)
    err={k:max(v[tag][k] for v in c.values() for tag in ('all','train')) for k in ('mean','sd','prediction','logZ')}
    err['held_score']=max(float(v['held_score']) for v in c.values())
    err['ok']=all(v['equivalent'] for v in c.values())
    return err
def dump(q):return json.loads((r/(q+'.json')).read_text())
