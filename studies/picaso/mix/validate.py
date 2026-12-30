# SPDX-License-Identifier: GPL-3.0-only
"""Additional independent reference checks, no changes to inference."""
from mix.measure import *
from mix.smc import sampler
from mix.engine import weights
from scipy.stats import truncnorm
def analytic():
    rng=np.random.default_rng(42091278)
    centers=rng.uniform(-.05,1.05,(64,2))
    sd=np.exp(rng.uniform(np.log(.037),np.log(.41),(64,2)))
    a=-centers/sd;b=(1-centers)/sd
    mu,v=truncnorm.stats(a,b,loc=centers,scale=sd,moments='mv')
    logz=np.log(ndtr(b)-ndtr(a)).sum(1)
    x=rng.random((R,64,4,M,2))
    ll=-.5*((((x-centers[None,:,None,None])/sd[None,:,None,None])**2).sum(4)+2*np.log(sd*np.sqrt(2*np.pi)).sum(1)[None,:,None,None])
    ln,idx,w,acc,eff=sampler(ll,42088080)
    est=logsumexp(ln,axis=0)-np.log(R)
    particles=x.reshape(R,64,-1,2)[np.arange(R)[:,None,None],np.arange(64)[None,:,None],idx]
    logw=ln-logsumexp(ln,axis=0)
    rho=np.exp(logw)
    mean=(particles*w[:,:,:,None]).sum(axis=2)
    ctr=(mean*rho[:,:,None]).sum(axis=0)
    sq=(((particles-ctr[None,:,None])**2)*w[:,:,:,None]).sum(2)
    width=np.sqrt((sq*rho[:,:,None]).sum(0))
    estimate_se=se(est+np.log((1-rho)*R/(R-1)))
    m_se=se((ctr[None]-rho[:,:,None]*mean)/(1-rho[:,:,None]))
    out=dict(logz=logz,posterior=mu,reference_sigma=np.sqrt(v),mean=ctr,width=width,estimate=est,
             est_se=estimate_se,mean_se=m_se,error=est-logz,
             median_abs_error=np.median(abs(est-logz)),max_abs_error=max(abs(est-logz)),
             median_abs_z=np.median(abs(ctr-mu)/np.sqrt(v),axis=0),mean_se_hits_2=np.sum(abs(ctr-mu)<=2*m_se,axis=0),
             width_median_error=np.median(abs(width/np.sqrt(v)-1.),axis=0),evidence_hits_2=int(np.sum(abs(est-logz)<=2*estimate_se)))
    put('analytic',out)
    print('analytic controls',out['median_abs_error'],out['max_abs_error'],out['evidence_hits_2'],out['mean_se_hits_2'])
def check(arm):
    q=np.load(D/(arm+'_witness.npz'))
    b=q['b'][:,:,:len(q['gw'])]
    spectra=b.reshape(-1,102)
    y=data()
    worst=[]
    for t in [0,1]:
        ix=np.flatnonzero(~held if t else np.ones(102,bool))
        C=np.diag(ERR[ix]**2)+750.**2
        L=np.linalg.cholesky(C)
        m=np.linalg.solve(L,np.eye(len(ix)))
        z=(spectra[:,ix]-21000.)@m.T
        o=(y[:,ix]-21000.)@m.T
        ll=-.5*(np.linalg.slogdet(C)[1]+len(ix)*np.log(2*np.pi)+np.sum(o*o,axis=1)[:,None]+np.sum(z*z,axis=1)[None]-2*o@z.T)
        s=ll.reshape(N,8,3,-1)+np.log(q['gw']);u=logsumexp(s,axis=-1)
        worst.append(np.max(abs(u-q['ll'][:,t].transpose(1,0,2))))
        if t:
            A=np.linalg.solve(C,np.full(len(ix),750.**2))
            V=750.**2*(1-A.sum())
            offset=(y[:,ix]@A)[:,None]-spectra[:,ix]@A
            for j,mask in enumerate(weights):
                z=(y@mask)[:,None]-spectra@mask-offset
                p=ndtr(z/np.sqrt(V+np.sum((ERR*mask)**2))).reshape(N,8,3,-1)
                metric=np.sum(p*np.exp(s-u[...,None]),axis=3)
                worst.append(np.max(abs(metric-q['pit'][:,j].transpose(1,0,2))))
    a=get(arm);c=a['components']
    for key,p in priors.items():
        est=a[key];L=c['logZ']+np.log(p)[:,None,None];Z=logsumexp(L,axis=0)
        worst.append(np.max(abs(Z-est['logZ'])))
        pr=np.exp(L[:,0]-Z[0])[:,:,None]
        mean=np.sum(c['mu']*pr,axis=0)
        var=np.sum((c['sd']**2+(mean-c['mu'])**2)*pr,axis=0)
        worst.extend([np.max(abs(mean-est['mu'])),np.max(abs(np.sqrt(var)-est['sd']))])
    assert max(worst)<1e-6
    print(arm,'max independent',max(worst))
    return max(worst)
if __name__=='__main__':
    analytic()
    if '--kernel' not in sys.argv:
        z={arm:check(arm) for arm in ('q1','q2','smc')}
        put('validation',z)
