# SPDX-License-Identifier: GPL-3.0-only
"""Two positive numerical references. Read further measurements only after policy lock."""
import time
start=time.perf_counter()
from prospect.support import *
from prospect.bank import path
from prospect.decision import act,resample
from scipy.special import logsumexp,ndtr
from scipy.linalg import cho_solve,cho_factor
import sys
witness_ids=(0,63,128,191)
offset=23000.
batchsize=16
class Support:
 def __init__(self,level,raw):
    self.level=level
    self.shape,self.axes,self.probs,self.lp,self.X,self.T=support(level)
    self.n=len(self.lp)
    self.b=[u.reshape(-1,nb) for u in raw]
    assert all(x.shape==(self.n//2,nb) for x in self.b)
    self.C=[cov(i) for i in range(3)]
    self.P=[cho_solve(cho_factor(C,lower=True),np.eye(len(C))) for C in self.C]
    self.norm=np.array([.5*(np.linalg.slogdet(C)[1]+len(C)*np.log(2*np.pi)) for C in self.C])
    # Store the data-independent part of the kernel. Centre for cancellation.
    self.L=np.empty((3,self.n))
    self.bary=np.empty((self.n,2))
    for h,b in enumerate(self.b):
        for j in range(0,len(b),8192):
            ii=h*len(b)+j;x=b[j:j+8192]
            self.bary[ii:ii+len(x)]=x@A.T
            for k,c in enumerate(sl):
                t=x[:,c]-offset
                self.L[k,ii:ii+len(x)]=-.5*np.einsum('ij,ij->i',t@self.P[k],t)
    assert np.isfinite(self.L).all() and np.isfinite(self.bary).all()
    self.grid_edge=[np.r_[lo[i],lo[i]+(hi[i]-lo[i])*np.cumsum(v)] for i,v in enumerate(self.probs)]
 def rows(self,ix):
    ans=np.empty((len(ix),nb));u=len(self.b[0])
    for k in [0,1]:
        v=(ix//u==k)
        ans[v]=self.b[k][ix[v]-k*u]
    return ans
 def ll(self,y,k):
    q=y-offset;z=q@self.P[k]
    base=-.5*np.einsum('ij,ij->i',q,z)-offset*z.sum(1)-self.norm[k]
    val=np.empty((len(y),self.n))
    for h,x in enumerate(self.b):
        block=val[:,h*len(x):(h+1)*len(x)]
        np.matmul(z,x[:,sl[k]].T,out=block)
    val+=base[:,None]
    val+=self.L[k]
    return val
 def marginal(self,p):
    # sum in float64 directly on the original cells for gas, grey and class
    z=p.reshape(self.shape)
    m=z.sum(3)
    q=np.empty((3,2));mom=[];mass=[]
    for axis,(t,b) in enumerate(zip(self.axes,self.grid_edge)):
        t1=z.sum((0,1,2)) if axis==2 else m.sum((0,2) if axis==0 else (0,1))
        t1/=t1.sum();mass.append(t1)
        mean=t1@t
        mom.append((mean,np.sqrt(t1@(t-mean)**2)))
        q[axis]=np.interp([.05,.95],np.r_[0.,np.cumsum(t1)],b)
    return dict(mass=np.concatenate(mass),prob=m.sum((1,2)),mom=mom,q=q)
 def posterior(self,ll):
    ell=ll+self.lp
    z=logsumexp(ell)
    p=np.exp(ell-z)
    a=self.marginal(p)
    a['logz']=z
    assert abs(a['prob'].sum()-1)<1e-8
    return p,a
 def held(self,p,d):
    # fresh independent validation noise, conditional on noiseless contrasts
    delta=(d-self.bary)/sig
    pit=p@ndtr(delta)
    lp=p@np.exp(-.5*(delta[:,0]**2+delta[:,1]**2))
    assert lp>0
    return dict(pred=pit,score=np.log(lp)-np.log(2*np.pi*sig.prod()))
def stack(items):return {k:np.array([x[k] for x in items]) for k in items[0]}
def policy(tab):
    y=np.load(D/'initial.npz')['y']
    result=[];choices=[]
    a=time.perf_counter()
    for j in range(0,N,batchsize):
        base=tab.ll(y[j:j+batchsize],0)
        for i,l in enumerate(base):
            p,v=tab.posterior(l)
            choice,f=act(p,tab)
            choices.append(choice);result.append(v|f)
            if j+i==0:
                ix=resample(p,2048)
                np.savez_compressed(D/f'designcheck{tab.level}.npz',spectra=tab.rows(ix),features=tab.T[ix],ix=ix)
        if (j+batchsize)%48==0:print('design, rows',j+batchsize,'s',round(time.perf_counter()-a,2),flush=True)
        del base
    p=stack(result);p['actions']=np.array(choices)
    np.savez_compressed(D/f'policy{tab.level}.npz',**p)
    choicehash=hashlib.sha256(p['actions'].astype('<i8').tobytes()).hexdigest()
    put(f'lock{tab.level}',dict(choices=choicehash,shape=p['actions'].shape,stage=time.perf_counter()-a,cost=p['cost'].sum(0)))
    print('locked',choicehash,flush=True)
def assess(tab):
    level=tab.level
    u=np.load(D/f'policy{level}.npz')
    assert hashlib.sha256(u['actions'].astype('<i8').tobytes()).hexdigest()==get(f'lock{level}')['choices']
    y=np.load(D/'initial.npz')['y']
    other=np.load(D/'further.npz')
    v,d=other['y'],other['pred']
    rows=[[] for _ in range(4)];saved=[];a=time.perf_counter()
    for j in range(0,N,batchsize):
        base=tab.ll(y[j:j+batchsize],0)
        for k in range(4):
            ell=base if not k else tab.ll(v[j:j+batchsize,sl[k-1]],k-1)
            if k:ell+=base
            for i,l in enumerate(ell):
                idx=j+i
                p,r=tab.posterior(l)
                if k==0:assert abs(r['logz']-u['logz'][idx])<1e-6
                rows[k].append(r|tab.held(p,d[idx]))
                if idx in witness_ids:
                    z=p.reshape(tab.shape)
                    saved.append((idx,k,z.sum(axis=-1),np.take(l,tab.indices)))
            del ell
        del base
        if (j+batchsize)%48==0:print('posteriors, rows',j+batchsize,'s',round(time.perf_counter()-a,2),flush=True)
    ans=stack([stack(r) for r in rows])
    np.savez_compressed(D/f'fit{level}.npz',**ans)
    np.savez_compressed(D/f'proof{level}.npz',ids=np.array([v[:2] for v in saved]),marginal=np.array([v[2] for v in saved]),ll=np.array([v[3] for v in saved]),indices=tab.indices,spectra=tab.rows(tab.indices))
def run(level,raw):
    a=time.perf_counter()
    tab=Support(level,raw)
    tab.indices=np.linspace(0,tab.n-1,129,dtype=int)
    init=time.perf_counter()-a
    print('ready',level,tab.n,init,'RSS',rss(),flush=True)
    policy(tab)
    b=time.perf_counter()
    assess(tab)
    times=dict(level=level,wall=time.perf_counter()-start,cpu=time.process_time(),rss=rss(),pre=init,policy=b-a-init,score=time.perf_counter()-b,affinity=binding())
    put(f'time{level}',times);print(times)
if __name__=='__main__':
 i=int(sys.argv[1]);run(i,[np.load(path(i,h),mmap_mode='r') for h in (0,1)])
