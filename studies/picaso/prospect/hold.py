# SPDX-License-Identifier: GPL-3.0-only
import time,resource,os,sys
start=time.perf_counter()
from prospect.cohort import *
def run(part):
    from prospect.physical import Public, Shared
    x,h,alt,*_=cohort()
    assert part in [0,1]
    ids=np.arange(part,N,2)
    pub=Public();op=Shared()
    errors=[];B=[];native=[]
    for row,i in enumerate(ids):
        y=pub.run(x[i],int(h[i]),None if i<main else alt[i])
        b=pub.W@y
        if i<main:
            p=op.run(x[i,:2],x[i,2:],int(h[i])//4)[h[i]%4,0]
            q=op.run(x[i,:2],x[i,2:],int(h[i])//4,True)[h[i]%4,0]
            a=np.array([np.max(abs(y-q)),np.max(abs(b-p))])
            assert a.max()<1e-6
            errors.append(a)
        if not ((row+1)%12):print(part,row+1,round(time.perf_counter()-start,3))
        B.append(b);native.append(y)
    np.savez_compressed(D/f'ground{part}.npz',b=B,native=native,ids=ids,errors=errors)
    put(f'public{part}',dict(peak=np.max(errors,axis=0),wall=time.perf_counter()-start,cpu=time.process_time(),rss=resource.getrusage(0).ru_maxrss/1024,affinity=list(os.sched_getaffinity(0))))
def combine():
    x,h,alt,e0,e,z=cohort()
    a=[np.load(D/f'ground{i}.npz') for i in (0,1)]
    index=np.argsort(np.concatenate([i['ids'] for i in a]))
    assert np.array_equal(np.concatenate([i['ids'] for i in a])[index],np.arange(N))
    y=np.vstack([i['b'] for i in a])[index]
    assert y.shape==(N,nb) and np.isfinite(y).all()
    np.savez_compressed(D/'initial.npz',y=y[:,sl[0]]+e0)
    np.savez_compressed(D/'further.npz',y=y+e,pred=y@A.T+z)
    print('independent public synthetic outputs',y.shape)
if __name__=='__main__':
 if sys.argv[1]=='join':combine()
 else:run(int(sys.argv[1]))
