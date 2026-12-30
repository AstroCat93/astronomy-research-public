# SPDX-License-Identifier: GPL-3.0-only
"""Numerical gates defined on unlabeled synthetic spectra. Summarize coverage separately."""
import time
start=time.perf_counter()
from mix.defs import *
from mix.fit import solve
def get(arm):
    return {h:{k:np.array(v) for k,v in a.items()} for h,a in read(arm+'_fits').items()}
def se(a):
    return np.std(a,axis=0)*np.sqrt(R-1.)
def maximum(a):return abs(a.reshape(N,-1)).max(1)
def categories(p,axis=0):
    return np.stack([np.take(p,[0,4],axis=axis).sum(axis=axis),np.take(p,[4,5,6,7],axis=axis).sum(axis=axis)],axis=axis)
def deviations(a,b,divide):
    u=a['average'];v=b['average']
    if divide:
        t=a['delete']
        d={k:se(t[k]) for k in ['mu','sd','q','logZ','score']}
        d['model']=se(categories(t['prob'][:,:,0],1))
        d['comp_Z']=se(t['comp_Z'])
        d['comp_mu']=se(t['comp_mu'])
    else:
        d={k:abs(u[k]-v[k]) for k in ['mu','sd','q','logZ','score']}
        d['model']=abs(categories(u['prob'][:,0])-categories(v['prob'][:,0]))
        d['comp_Z']=abs(a['components']['logZ']-b['components']['logZ'])
        d['comp_mu']=abs(a['components']['mu']-b['components']['mu'])
    return dict(mu=maximum(d['mu']/v['sd']),width=maximum(d['sd']/v['sd']),
                endpoint=maximum(d['q']/v['sd'][:,:,None]),evidence=d['logZ'].max(0),held=d['score'],
                probability=d['model'].max(0),cz=d['comp_Z'],cm=d['comp_mu']/b['components']['sd'])
thresholds={'smc':[.08,.05,.15,.08,.08,.04,.12],'quad':[.05,.05,.15,.05,.08,.025,.10],
            'cross':[.15,.10,.25,.15,.18,.08,.25]}
def assess(mode,out):
    q=thresholds[mode]
    flags={k:out[k]<=t for k,t in zip(['mu','width','endpoint','evidence','held','probability'],q)}
    pm=np.all(np.array(list(flags.values())),axis=0)
    single=out['cz']<=q[-1]
    cond=out['cm']<=q[0]
    d=dict(errors=out,counts={k:int(v.sum()) for k,v in flags.items()},passed=pm,evidence=single,mu=cond)
    put(mode+'_gates',d)
    return d
def time_arm(method):
    a=read(method+'_setup')
    elapsed=tic()-start
    data=dict(postwall=elapsed,postcpu=time.process_time(),rss_post=rss(),total=elapsed+a['wall'],
              totalcpu=a['cpu']+time.process_time(),rss=max(rss(),a['rss']),post_affinity=list(os.sched_getaffinity(0)))
    put(method+'_timed',data)
    print(method,data)
def run(method):
    if method=='smc':
        solve(method)
        a=get(method);assess('smc',deviations(a,a,True))
    elif method=='quad':
        for h in ['q1','q2']:solve(h)
        a=get('q1');b=get('q2');assess('quad',deviations(a,b,False))
    else:raise ValueError
    time_arm(method)
if __name__=='__main__':run(sys.argv[1])
