# SPDX-License-Identifier: GPL-3.0-only
"""Isolated process per method, then compare exactly the same likelihood grid."""
from time import perf_counter as clock, process_time
start=clock()
cpu=process_time()
import sys,os,resource,json
from pathlib import Path
import numpy as np
from posterior import solve
from posterior.model import GreyBatch
from posterior.config import datasets, prior
from converge.control import quantiles
from assess import write
from scipy.special import logsumexp

def run(mode,size):
    if size=='repeat':
        solve.ORDERS[4]=(3,5,7,65)
    elif size!='full':
        raise ValueError('expected repeat or full')
    out=Path('work/paired')/size
    out.mkdir(exist_ok=True,parents=True)
    def file(method,s):
        return out/(method+'_'+s)
    if mode=='compare':
        metrics={}
        def arr(m,k):
            return np.load(file(m,k+'.npy'),mmap_mode='r')
        for m in ('factor','binfirst'):
            a,b=[json.loads(file(v,'fits.json').read_text()) for v in (m,'direct')]
            d=solve.score_pair(a,b)
            d['seconds']=json.loads(file(m,'timing.json').read_text())['cold']
            for key in ('b','ll','q'):
                x,y=arr(m,key),arr('direct',key)
                assert x.shape==y.shape
                d[key]=max(float(np.max(abs(x[i:i+4096]-y[i:i+4096]))) for i in range(0,len(y),4096))
            # Last row of each noise block is the retrospective spectrum.
            rows=[3,7,11,15]
            ll,dd=arr(m,'ll')[rows],arr('direct','ll')[rows]
            assert ll.shape==(4,np.prod(solve.ORDERS[4]))
            d['real_ll_max']=float(np.max(abs(ll-dd)))
            d['real_argmax_equal']=bool(np.array_equal(ll.argmax(1),dd.argmax(1)))
            d['real_logZ_max']=float(max(abs(a[k][s]['logZ']-b[k][s]['logZ']) for k in ('measured','alternative') for s in ('train','all')))
            d['real_mean_sd_max']=float(max(solve.metrics(a[k][s],b[k][s])['mean'] for k in ('measured','alternative') for s in ('train','all')))
            assert d['ok'] and d['q']==0 and max(d['b'],d['ll'])<=1e-6 and d['real_argmax_equal']
            metrics[m]=d
        print(metrics)
        write(out/'parity.json',metrics)
        return
    solve.MAX=10800
    t=clock()
    op=GreyBatch(mode)
    i=clock()
    op.sweep(np.array([906.6,-3.,-5.3]),np.array([-2.6]))
    u=clock()
    cases=datasets()
    w=clock()
    b,_=solve.products(4,op,mode)
    f=clock()
    fits,ll=solve.infer(4,b,cases)
    q=quantiles(4,ll)
    p=clock()
    assert np.isfinite(b).all() and np.isfinite(ll).all()
    write(file(mode,'fits.json'),fits)
    np.save(file(mode,'q.npy'),q)
    end=clock()
    info=dict(N=len(b),gas=op.nfill+op.nhit,fill=op.nfill,hit=op.nhit,first_sweep_extra=1,
              imports=t-start,init=i-t,first=u-i,inputs=w-u,physical=f-w,posterior=p-f,
              store=end-p,warm=end-u,cold=end-start,cpu=process_time()-cpu,
              rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
              affinity=list(os.sched_getaffinity(0)))
    np.save(file(mode,'b.npy'),b)
    np.save(file(mode,'ll.npy'),ll)
    info['archive']=clock()-end
    write(file(mode,'timing.json'),info)
    print(info)
if __name__=='__main__':run(*sys.argv[1:])
