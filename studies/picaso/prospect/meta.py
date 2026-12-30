# SPDX-License-Identifier: GPL-3.0-only
import numpy as np, hashlib, json, csv
from pathlib import Path
from scipy.linalg import block_diag
D=Path('prospect');W=Path('work/prospect');S=D/'meta'
def put(k,d):
 def cv(x):
    if hasattr(x,'tolist'):return x.tolist()
    raise TypeError
 (D/(k+'.json')).write_text(json.dumps(d,default=cv,allow_nan=False,indent=1)+'\n')
def get(k):return json.loads((D/(k+'.json')).read_text())
order=['cam','hi','lo']
def fetch(k):
 f=S/(k+'.csv'); r=json.loads((S/'modes.json').read_text())[f.name]
 assert hashlib.sha256(f.read_bytes()).hexdigest()==r['sha256']
 q=list(csv.DictReader(f.read_text().splitlines()))
 assert all(t['plntname']=='WASP-39 b' and t['plntransdeplim'] in ('0','') for t in q)
 assert all(dict(cam='AHRER',hi='ALDERSON',lo='RUSTAMKULOV')[k] in t['plntranreflink'] for t in q)
 x=lambda name:np.array([float(r[name]) for r in q])
 w=x('centralwavelng');e=x('plntransdeperr1')*1e4
 assert np.all(np.diff(w)>0) and np.min(e)>0 and np.array_equal(e,-x('plntransdeperr2')*1e4)
 if k=='lo':
    assert all(t['bandwidth']=='' for t in q)
    b=np.r_[0.,.5*(w[1:]+w[:-1]),10.]
    a,c=b[:-1],b[1:]
 else:
    a,c=w-x('bandwidth')*.5,w+x('bandwidth')*.5
 v=(a>=2.41)&(c<=5.19)
 if k!='lo':assert v.all()
 assert np.all(np.diff(np.where(v)[0])==1)
 return np.stack([w,a,c,e])[:,v]
meta=[fetch(k) for k in order];sizes=[m.shape[1] for m in meta];edges=np.cumsum([0]+sizes);nb=sum(sizes)
sl=[slice(a,b) for a,b in zip(edges[:-1],edges[1:])]
prec=np.array([(1/m[3]**2).sum() for m in meta])
factor=np.sqrt(prec/prec.min())
def cov(i,matched=True,r=.25):
 w,a,b,s=meta[i]
 if matched:s=s*factor[i]
 def one(z):
    ix=np.arange(len(z))
    return z[:,None]*z*r**np.abs(ix[:,None]-ix)+750.**2
 if i==1:return block_diag(one(s[w<3.8]),one(s[w>3.8]))
 return one(s)
def grid(op):
 x=1e4/op.wno[::-1]
 want=np.hstack(meta)
 w,a,b=want[:3];assert a.min()>x[0] and b.max()<x[-1]
 v=np.zeros((len(w),len(x)))
 for i,(l,h) in enumerate(zip(a,b)):
    ix=np.arange(x.searchsorted(l)-1,x.searchsorted(h))
    d=x[ix+1]-x[ix]
    p=np.maximum(0.,(l-x[ix])/d);q=np.minimum(1.,(h-x[ix])/d)
    z=.5*(p+q)
    v[i,ix]+=(1-z)*(q-p)*d/(h-l)
    v[i,ix+1]+=z*(q-p)*d/(h-l)
 assert v.min()>=-1e-10 and abs(v.sum(1)-1).max()<1e-10 and np.allclose(v@x,(a+b)/2)
 return v[:,::-1].copy()
if __name__=='__main__':
 b={}
 for i,(w,a,c,s) in enumerate(meta):
    v=c-a
    b[order[i]]=dict(n=len(s),support=[a.min(),c.max()],center=[w.min(),w.max()],median_bin_R=np.median(w/v),median_error=np.median(s),factor=factor[i],scaled_error=np.median(s)*factor[i],prec=prec[i],matched=(1/(factor[i]*s)**2).sum())
 print(b);put('modes',b)
