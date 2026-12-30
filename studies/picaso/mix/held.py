# SPDX-License-Identifier: GPL-3.0-only
import time
st=time.perf_counter()
from mix.physical import *
def main():
    pub=Public();op=Shared()
    X,h,d,n=design()
    native=[];spec=[];errs=[];fast=[]
    for j,(x,k) in enumerate(zip(X,h)):
        s=pub.run(x,int(k))
        q=op.all(x[:2],x[2:],True)[:,0]
        p=op.all(x[:2],x[2:])[:,0]
        b=pub.W@s
        errs.append([np.max(abs(s-q[k])),np.max(abs(p[k]-b))])
        assert max(errs[-1])<1e-6
        native.append(s);spec.append(p);fast.append(b)
        if j%12==11:print('verified synthetic rows',j+1,tic()-st,flush=True)
    y=np.asarray(fast)+d[:,None]+n
    p=np.array(spec)[np.arange(N),h]
    area=[np.max(abs(score(y,p,t)[0]-score(y,np.asarray(fast),t)[0])) for t in [0,1]]
    assert max(area)<1e-6
    np.savez_compressed(D/'generating.npz',native=native,spectra=spec,truth=X,model=h,offset=d,noise=n,stock=fast)
    np.savez_compressed(D/'observations.npz',y=y)
    z=dict(native=np.max(errs,axis=0),likelihood=area,rss=rss(),elapsed=tic()-st,cpu=time.process_time(),
           n=N,affinity=list(os.sched_getaffinity(0)))
    put('held',z);print('verified all public models',z)
if __name__=='__main__':main()
