# SPDX-License-Identifier: GPL-3.0-only
"""Independent registrations. One data-blind atmospheric bank per method, no shared likelihoods."""
from mix.defs import *
from posterior.config import wave
regions=np.vstack([held&(wave<3),held&(wave>3)])
assert np.array_equal(held,regions.any(0)) and np.all(regions.sum(1)>0)
weights=regions/regions.sum(1)[:,None]
def reduced(b,y,gw,features=True):
    n,c,w=b.shape
    assert w==102 and gw.shape==(c,)
    z=b.reshape(n*c,w)
    m=np.empty((2,len(y),n))
    p=np.empty_like(m) if features else None
    for t in [0,1]:
        raw,f,g=score(y,z,t)
        s=raw.reshape(len(y),n,c)+np.log(gw)
        m[t]=logsumexp(s,axis=2)
        if t and features:
            cond=np.exp(s-m[t,:,:,None]).reshape(len(y),-1)
            for i,A in enumerate(weights):
                sigma=np.sqrt(noise(1)[2]+((A*ERR)**2).sum())
                pit=ndtr(((y@A-f)[:,None]-(z@A-g)[None,:])/sigma)
                p[i]=(pit*cond).reshape(len(y),n,c).sum(2)
    return m,p
def run(arm,op):
    y=data()
    if arm=='smc':
        gas=bank().reshape(-1,2);k,gw=gl(80,2);prior=np.ones(len(gas))/len(gas)
    else:gas,prior,k,gw=grid(arm)
    ce=np.r_[k,gl(80,2)[0]] if arm=='q2' else k
    ll=np.empty((8,2,N,len(gas)))
    pit=np.empty_like(ll)
    extra=np.empty_like(ll) if arm=='q2' else None
    witness=[];op.clear();p0=tic()
    ftime=0.;rtime=0.
    for th in [0,1]:
        for start in range(0,len(gas),48):
            pos=slice(start,min(start+48,len(gas)))
            t=tic()
            spectra=np.array([op.run(x,ce,th) for x in gas[pos]])
            ftime+=tic()-t;t=tic()
            if not start:witness.append(spectra[:3].copy())
            for kappa in range(4):
                h=4*th+kappa
                a=spectra[:,kappa,:len(k)]
                ll[h,:,:,pos],pit[h,:,:,pos]=reduced(a,y,gw)
                if arm=='q2':
                    extra[h,:,:,pos]=reduced(spectra[:,kappa,len(k):],y,gl(80,2)[1],False)[0]
            rtime+=tic()-t
            if start%960==0:print(arm,th,start,'elapsed',round(tic()-p0,1),flush=True)
    assert np.isfinite(ll).all() and np.all((pit>=-1e-10)&(pit<=1+1e-10)) and op.nfill==2
    t=tic()
    sample=np.array(witness).transpose(0,2,1,3,4).reshape(8,3,len(ce),102)
    np.savez_compressed(D/(arm+'_witness.npz'),b=sample,gas=gas[:3],x=ce,gw=gw,ll=ll[:,:,:,:3],pit=pit[:,:,:,:3])
    np.savez(W/(arm+'.npz'),ll=ll,pit=pit,gas=gas,prior=prior)
    if extra is not None:
        a=logsumexp(ll+np.log(prior),axis=-1)
        b=logsumexp(extra+np.log(prior),axis=-1)
        np.savez_compressed(D/'grey.npz',evidence96=a,evidence80=b,max_point=np.max(abs(extra-ll),axis=-1))
    r=dict(shapes=2,spectra=len(gas)*8*len(ce),slant=2*len(gas),L=2*N*len(gas)*8*len(ce),
           fills=op.nfill,hits=op.nhit,forward=ftime,scoring=rtime,output=tic()-t,subtotal=tic()-p0,rss=rss())
    put(arm+'_physical',r)
    print('DONE',arm,r)
