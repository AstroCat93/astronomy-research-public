# SPDX-License-Identifier: GPL-3.0-only
"""Frozen scoring. Each independent atmosphere counts once."""
import time
from prospect.support import *
from scipy.stats import binomtest
def fraction(v):
    n=len(v);k=int(sum(v))
    if not n:return [0,0,0.,1.]
    return [k,n,*binomtest(k,n).proportion_ci(.95,method='wilson')]
def check():
    a,b=[np.load(D/f'fit{i}.npz') for i in [0,1]]
    sd0=b['mom'][:,:,:2,1]
    prob=lambda x:np.concatenate([x,x[:,:,[2,3,6,7]].sum(2,keepdims=True),x[:,:,4:].sum(2,keepdims=True)],axis=2)
    error=dict(logZ=abs(a['logz']-b['logz']),mu=(abs(a['mom'][:,:,:2,0]-b['mom'][:,:,:2,0])/sd0).max(2),
        sd=abs(a['mom'][:,:,:2,1]/sd0-1).max(2),q=(abs(a['q'][:,:,:2]-b['q'][:,:,:2])/sd0[...,None]).max((2,3)),
        classProb=abs(prob(a['prob'])-prob(b['prob'])).max(2),score=abs(a['score']-b['score']))
    passes={k:v<=t for (k,v),t in zip(error.items(),(.05,.05,.05,.15,.025,.08))}
    allpass=np.logical_and.reduce(list(passes.values()))
    qa=allpass.all(0)
    ac=[np.load(D/f'policy{j}.npz')['actions'] for j in (0,1)]
    agree=np.c_[ac[0][:,:3]==ac[1][:,:3],ac[1][:,2]==ac[1][:,3]]
    qc=dict(error=error,passes=passes,allpass=allpass,qa=qa,agree=agree)
    return b,ac[1],qc
def score():
    b,ac,qc=check()
    x,k,*_=cohort();i=np.arange(N);group=k%4
    y=x[:,:2]
    act=dict(base=np.zeros(N,int),C=np.ones(N,int),H=np.full(N,2),P=np.full(N,3),
             D=ac[:,0]+1,F=ac[:,1]+1,B=ac[:,2]+1)
    roles={'main':i<main,'mismatch':i>=main,'weak':(i<main)&(x[:,1]<-7.3),
           'clear':(i<main)&(group==0),'trace':(i<main)&(group==1),'loaded':(i<main)&(group>=2),
           'inverted':(i<main)&(k>=4),'mainQA':(i<main)&qc['qa'],'mismatchQA':(i>=main)&qc['qa']}
    raw={};loss={};ref={}
    for tag,g in act.items():
        extract=lambda name:b[name][g,i]
        post=extract('mom');p=extract('prob')
        bias=post[:,:2,0]-y
        sd1=post[:,:2,1]
        ps=p[:,[2,3,6,7]].sum(1);pt=p[:,4:].sum(1)
        t=np.c_[bias[:,1],bias[:,0],ps-(group>=2),pt-(k>=4)]
        loss[tag]=((t[:main]/sd)**2)@wt
        q=extract('q')[:,:2]
        width=q[:,:,1]-q[:,:,0]
        hit=(q[:,:,0]<=y)&(y<=q[:,:,1])
        bad=abs(bias)>3*sd1
        pit=extract('pred');ph=(pit>=.05)&(pit<=.95)
        hd=extract('score')
        if tag=='base':ref=dict(width=width,score=hd,sd=sd1)
        record={}
        for name,r in roles.items():
            if not r.any():continue
            d=dict(n=int(sum(r)),choices=np.bincount(g[r],minlength=4),coverage=[fraction(v[r]) for v in hit.T],
              false3sd=[fraction(v[r]) for v in bad.T],mae=abs(bias[r]).mean(0),bias=bias[r].mean(0),mean_sd=sd1[r].mean(0),
              mean_width=width[r].mean(0),deltaSD=(sd1[r]-ref['sd'][r]).mean(0),reduction=1-width[r].mean(0)/ref['width'][r].mean(0),
              predictive=[fraction(v[r]) for v in ph.T],score=hd[r].mean(),gain=(hd[r]-ref['score'][r]).mean(),
              gain_se=(hd[r]-ref['score'][r]).std(ddof=1)/np.sqrt(r.sum()))
            if np.max(i[r])<main:
                d.update(loss=loss[tag][r[:main]].mean(),brier=(t[r,2:]**2).mean(0),
                    large_haze_accuracy=fraction((ps[r]>=.5)==(group[r]>=2)),inv_accuracy=fraction((pt[r]>=.5)==(k[r]>=4)),
                    median_haze=np.median(1-p[r][:,[0,4]].sum(1)))
            record[name]=d
        raw[tag]=record
    j=np.random.default_rng(61531139).integers(0,main,(10000,main))
    pairs={}
    for g in list(act)[:-1]:
        d=loss['B']-loss[g];q=np.quantile(d[j].mean(1),[.025,.975])
        pairs[g]=dict(delta=d.mean(),interval=q,reduction=-d.mean()/loss[g].mean(),
         changed=int((act[g][:main]!=act['B'][:main]).sum()))
    best=min('CHP',key=lambda g:loss[g].mean())
    report=raw['B']['main'];alternative=raw[best]['main']
    guards=dict(grids=all(a>=t for a,t in zip([qc['qa'][:main].mean(),qc['qa'][main:].mean()],[.95,.90])),
      actions=all((q[:,2:].mean(0)>=.95).all() for q in (qc['agree'][:main],qc['agree'][main:])),
      risk=all(pairs[g]['interval'][1]<0 and pairs[g]['reduction']>=.05 for g in 'CHPDF'),
      coverage=all(a<=.9<=b for n,k,a,b in report['coverage']+report['predictive']),
      score=report['score']>=alternative['score'],
      errors=all(q[0]-r[0]<=.02*main for q,r in zip(report['false3sd'],alternative['false3sd'])),
      miss=raw['B']['mismatch']['mae'][1]<=1.05*raw[best]['mismatch']['mae'][1])
    put('gates',qc)
    out=dict(best=best,guards=guards,adopt=all(guards.values()),pairs=pairs,strategies=raw)
    put('results',out)
    import csv
    with open(D/'table.csv','w') as f:
        c=csv.writer(f)
        c.writerow('policy group n C H P loss water_width methane_width water_mae methane_mae water_hits methane_hits water_gt3sd methane_gt3sd methane_contrast_hits red_contrast_hits held_joint_logp'.split())
        for name,record in raw.items():
            for role,r in record.items():
                c.writerow([name,role,r['n'],*r['choices'][1:],r.get('loss',''),*r['mean_width'],*r['mae'],*[q[0] for k in ('coverage','false3sd','predictive') for q in r[k]],r['score']])
    print('Decision',guards,'best fixed',best,'qualified',qc['qa'][:main].sum(),qc['qa'][main:].sum())
    return out
if __name__=='__main__':score()
