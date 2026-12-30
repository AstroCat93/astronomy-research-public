# SPDX-License-Identifier: GPL-3.0-only
import time
start=time.perf_counter()
from prospect.physical import *
from prospect.meta import *
from scipy.integrate import trapezoid
import resource
def direct(wave,y):
    out=[]
    for w,a,b,e in np.hstack(meta).T:
        k=(wave>a)&(wave<b)
        z=np.r_[a,wave[k],b]
        out.append(trapezoid(np.interp(z,wave,y),z)/(b-a))
    return np.array(out)
def go():
    pub=Public();fast=Shared()
    x=np.array([-2.7483,-6.9142,-2.7985])
    a=fast.all(x[:2],x[2:],True)[:,0];b=fast.all(x[:2],x[2:])[:,0]
    raw=[];err=[]
    for j in range(8):
        y=pub.run(x,j)
        v=direct(1e4/pub._wno[::-1],y[::-1])
        e=[np.max(abs(y-a[j])),np.max(abs(v-b[j])),np.max(abs(pub.W@y-v))]
        print(j,e,flush=True)
        assert np.max(e)<1e-6
        err.append(e);raw.append(y)
    k=np.linspace(-3.78,-1.42,76)
    t=time.perf_counter()
    for h in [0,1]:
        for i in range(4):fast.run(x[:2]+.01*i,k,h)
    per=(time.perf_counter()-t)/8
    np.savez_compressed(D/'dev.npz',x=x,stock=raw,fast=a,b=b)
    stats=dict(error=err,per=per,elapsed=time.perf_counter()-start,RSS=resource.getrusage(0).ru_maxrss/1024)
    put('dev',stats);print('seconds per gas/profile',per)
if __name__=='__main__':go()
