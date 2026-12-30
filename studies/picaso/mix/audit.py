# SPDX-License-Identifier: GPL-3.0-only
"""Small audit slice, including an implementation-independent replay of nested resampling indices."""
from mix.measure import *
from mix.smc import BETA
from mix.validate import analytic,check
from mix.interpret import run
hsel=np.array([0,27,52,95])
def store():
    for mode in ['smc','q1','q2']:
        z=np.load(W/(mode+'.npz'))
        np.savez_compressed(D/(mode+'_integrals.npz'),ids=hsel,L=z['ll'][:,:,hsel,:],P=z['pit'][:,:,hsel,:])
def audit(mode):
    z=np.load(D/(mode+'_integrals.npz'));assert np.array_equal(hsel,z['ids'])
    ell=z['L'];pit=z['P'];ans=get(mode);cases=ans['components']
    if mode!='smc':
        x,p,*_=grid(mode)
        ln=ell+np.log(p);h=logsumexp(ln,axis=-1);w=np.exp(ln-h[...,None])
    else:
        x=bank().reshape(-1,2)
        r=np.load(D/'sampling.npz');el=ell.reshape(-1,R,4,M)
        chain=np.arange(8*2*N).reshape(8,2,N)[:,:,hsel].ravel()
        logs=np.empty((len(el),R));w=np.zeros((len(el),R,4*M))
        for rep in range(R):
            g=np.random.default_rng(42031100+rep)
            u=[(g.random((8*2*N,1))[chain,0],g.random((8*2*N,M))[chain]) for j in range(3)]
            for i,v in enumerate(el[:,rep]):
                def flat(k):return v.ravel()[k]
                idx=np.arange(M);tot=0.;prev=0.
                for j,beta in enumerate(BETA):
                    # Independent scalar resampling, normalized after removing max.
                    sub=flat(idx)*(beta-prev)
                    z0=sub.max();a=np.exp(sub-z0)
                    tot+=np.log(a.mean())+z0
                    a/=a.sum()
                    if j<3:
                        cutoff=(u[j][0][i]+np.arange(M))/M
                        cs=np.cumsum(a);cs[-1]=1.
                        idx=idx[np.searchsorted(cs,cutoff,side='right')]
                        prop=(1+j)*M+np.arange(M)
                        use=u[j][1][i]<np.exp(np.minimum(0.,beta*(flat(prop)-flat(idx))))
                        idx=np.where(use,prop,idx)
                    prev=beta
                logs[i,rep]=tot
                w[i,rep]=np.bincount(idx,weights=a,minlength=4*M)
        ref=r['logZ'][:,:,:,hsel].reshape(R,-1).T
        assert np.max(abs(logs-ref))<1e-7
        w*=np.exp(logs-logsumexp(logs,axis=1,keepdims=True))[:,:,None]
        w=w.reshape(ell.shape);h=(logsumexp(logs,axis=1)-np.log(R)).reshape(ell.shape[:3])
    assert np.max(abs(h-cases['logZ'][:,:,hsel]))<1e-7
    conditional=(w[:,1,None]*pit).sum(axis=-1)
    assert np.max(abs(conditional-cases['pit'][:,:,hsel]))<1e-7
    p=priors['average'];j=h[:,0]+np.log(p)[:,None]
    t=np.exp(j-logsumexp(j,axis=0))
    wt=np.sum(t[:,:,None]*w[:,0],axis=0)
    prediction=wt@x
    assert np.max(abs(prediction-ans['average']['mu'][hsel]))<1e-7
    print('Independent integral slice OK',mode,hsel)
def confirm():
    from mix.defs import kl
    a=np.load(D/'weak.npz')
    assert np.array_equal((np.diff(a['temp'])<0).sum(axis=1),[0,20])
    i,j=a['ix'].T
    assert np.allclose(kl(a['b'][j]-a['b'][i]),a['effect'],atol=1e-10)
    test=design();q=np.load(D/'generating.npz')
    for k,o in zip(['truth','model','offset','noise'],test):assert np.array_equal(q[k],o)
    assert np.max(abs(q['stock']-q['spectra'][np.arange(N),test[1]]))<1e-6
    analytic()
    for mode in ['smc','q1','q2']:check(mode);audit(mode)
    a=read('outcome');b=run()
    assert a['qualified']==b['qualified'] and a['decisions']==b['decisions']
    for key in ('CH4','H2O'):
        assert a['coverage']['average'][key]['coverage'][:2]==b['coverage']['average'][key]['coverage'][:2]
    print('Stored numerical decisions verified')
if __name__=='__main__':
    if '--collect' in sys.argv:store()
    confirm()
