# SPDX-License-Identifier: GPL-3.0-only
"""Positive posteriors. Keep held labels out of every solve."""
import time
start=time.perf_counter()
from mix.defs import *
from mix.smc import sampler
def estimate(l,arm,prior):
    # l[h,mask,data,gas]. Return normalized model gas distributions and log Z.
    if arm!='smc':
        p=l+np.log(prior)
        norm=logsumexp(p,axis=3)
        return norm,np.exp(p-norm[...,None])
    raw=l.reshape(-1,R,4,M).transpose(1,0,2,3)
    rZ,i,w,acc,ess=sampler(raw,42031100)
    nk=logsumexp(rZ,axis=0)
    values=np.zeros((len(nk),R*4*M))
    for z in range(R):
        zz=w[z]*np.exp(rZ[z]-nk)[:,None]
        # Several resampled particles can occupy the same exact gas state.
        np.add.at(values,(np.arange(len(nk))[:,None],i[z]+4*z*M),zz)
    assert np.allclose(values.sum(1),1.,atol=1e-10)
    shape=l.shape[:3]
    np.savez_compressed(D/'sampling.npz',logZ=rZ.reshape(R,*shape),accepted=acc.reshape(R,*shape,3),
               ess=ess.reshape(R,*shape,4),totaleff=1./(values**2).sum(1).reshape(shape))
    out=dict(proposed=int(acc.size*M),rejected=int(acc.size*M-acc.sum()),accepted=int(acc.sum()),
             accept_stage=acc.mean(axis=(0,1))/M,minimum_incremental_ess=float(ess.min()),
             seed=42031100,particles=M,runs=R)
    put('sample',out)
    return (nk-np.log(R)).reshape(shape),values.reshape(l.shape)
class Distribution:
    def __init__(self,x,arm):
        self.x=x
        self.arm=arm
        self.delta=x-(lo+hi)[:2]*.5
        if arm=='smc':
            self.order=np.argsort(x,axis=0)
        else:
            self.axis=[np.unique(x[:,j]) for j in range(2)]
            self.edges=[np.r_[lo[j],lo[j]+(hi[j]-lo[j])*np.cumsum(gl(len(a),j)[1])] for j,a in enumerate(self.axis)]
    def summary(self,p):
        assert p.ndim==2 and abs(p.sum(axis=1)-1).max()<1e-8 and p.min()>=0.
        s=p@self.delta
        mu=s+(lo+hi)[:2]*.5;sd=np.sqrt(p@(self.delta**2)-s*s)
        q=np.empty((len(p),2,2))
        if self.arm=='smc':
            for j in range(2):
                ix=self.order[:,j]
                a=np.cumsum(p[:,ix],axis=1)
                vals=self.x[ix,j]
                q[:,j]=[vals[np.searchsorted(v,[.05,.95])] for v in a]
        else:
            d=p.reshape(len(p),*(len(g) for g in self.axis))
            for j in range(2):
                f=np.column_stack((np.zeros(len(p)),np.cumsum(d.sum(axis=2-j),axis=1)))
                q[:,j]=[np.interp([.05,.95],v,self.edges[j]) for v in f]
        return dict(mu=mu,sd=sd,q=q)
def solve(arm):
    u=tic()
    archive=np.load(W/(arm+'.npz'))
    L,P,X,prior=[archive[k] for k in ('ll','pit','gas','prior')]
    ip=tic()
    Z,post=estimate(L,arm,prior)
    ts=tic()
    dist=Distribution(X,arm)
    size=X.shape[0]
    pity=np.einsum('hbsn,hsn->hbs',P,post[:,1])
    assert np.all((pity>=-1e-10)&(pity<=1.+1e-10))
    d=dist.summary(post[:,0].reshape(8*N,-1))
    t={k:v.reshape(8,N,*v.shape[1:]) for k,v in d.items()}
    t.update(logZ=Z,score=Z[:,0]-Z[:,1],pit=pity)
    ans={'components':t}
    if arm=='smc':
        rlog=np.load(D/'sampling.npz')['logZ']
        # q = unnormalized mass in each replica wrt pooled integral, shape R x 8 x 2 x N
        q=np.exp(rlog-(np.log(R)+Z))
        assert np.max(abs(q.sum(0)-1.))<1e-10
        assert np.max(abs(q-post.reshape(8,2,N,R,-1).sum(4).transpose(3,0,1,2)))<1e-10
    for name,l in priors.items():
        w=Z+np.log(l)[:,None,None]
        norm=logsumexp(w,axis=0)
        prob=np.exp(w-norm)
        wt=np.einsum('hsn,hs->sn',post[:,0],prob[:,0])
        out=dist.summary(wt)
        out.update(prob=prob,logZ=norm,score=norm[0]-norm[1],pit=np.einsum('hbs,hs->bs',pity,prob[:,1]))
        ans[name]=out
        if name=='average':
            # Select models using the data in that mask only.
            mode=np.argmax(w,axis=0)
            xx=np.arange(N)
            v={k:t[k][mode[0],xx] for k in ('mu','sd','q')}
            v.update(model=mode,pit=np.einsum('hbs,hs->bs',pity,np.eye(8)[mode[1]].T))
            # Held conditional score must use one model, chosen by training only.
            v['score']=t['score'][mode[1],xx]
            ans['select']=v
            if arm=='smc':
                jk=[]
                for r in range(R):
                    den=1-q[r]
                    assert np.min(den)>0
                    Z0=Z+np.log(den*R/(R-1.))
                    w0=Z0+np.log(l)[:,None,None]
                    z0=logsumexp(w0,axis=0)
                    p0=np.exp(w0-z0)
                    raw=wt.copy();raw[:,r*4*M:(r+1)*4*M]=0
                    raw/=raw.sum(1,keepdims=True)
                    h=dist.summary(raw)
                    h.update(logZ=z0,prob=p0,score=z0[0]-z0[1],comp_Z=Z0)
                    cond=post[:,0].copy()
                    cond[:,:,r*4*M:(r+1)*4*M]=0
                    cond/=den[:,0,:,None]
                    h['comp_mu']=cond@X
                    jk.append(h)
                ans['delete']={k:np.array([v[k] for v in jk]) for k in jk[0]}
    # Equal weights within each thermal class on its relative aerosol prior.
    for tag,which in [('S',[0,1,2,3]),('I',[4,5,6,7]),('zero',[0,4]),('nonzero',[1,2,3,5,6,7])]:
        lw=priors['average'][which];lw=lw/lw.sum()
        w=Z[which]+np.log(lw)[:,None,None];e=logsumexp(w,axis=0)
        prob=np.exp(w-e)
        p=dist.summary(np.einsum('hsn,hs->sn',post[which,0],prob[:,0]))
        p.update(logZ=e,score=e[0]-e[1],pit=np.einsum('hbs,hs->bs',pity[which],prob[:,1]))
        ans[tag]=p
    put(arm+'_fits',ans)
    info=dict(wall=tic()-u,cpu=time.process_time(),load=ip-u,posterior_weights=ts-ip,summaries=tic()-ts,rss=rss())
    put(arm+'_fitTime',info);print('fit',arm,info)
if __name__=='__main__':
    for a in sys.argv[1:]:solve(a)
    print('including imports',tic()-start)
