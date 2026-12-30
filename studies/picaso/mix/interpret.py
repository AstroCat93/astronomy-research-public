# SPDX-License-Identifier: GPL-3.0-only
"""Open the held truth labels only following both methods, assess all draws and failures."""
from mix.measure import *
from scipy.stats import binomtest
def proportion(h):
    z=int(np.sum(h));n=len(h)
    return [z,n,*binomtest(z,n).proportion_ci(.95,method='wilson')] if n else [0,0,None,None]
def hit(m,x):
    return (x>=m['q'][:,:,0])&(x<=m['q'][:,:,1])
def paired(a,b):
    x=int(np.sum(a&~b));y=int(np.sum(b&~a))
    return [x,y,1. if x+y==0 else binomtest(x,x+y,.5).pvalue]
def maximum_delta(u,other):
    return np.max(abs((u['mu']-other['mu'])/other['sd']),axis=1)
def run():
    a=get('smc');b=get('q2');c=get('q1')
    f=[assess(k,deviations(u,v,d)) for k,u,v,d in [('smc',a,a,True),('quad',c,b,False),('cross',a,b,False)]]
    joints={k:np.logical_and.reduce([q[k] for q in f]) for k in ['passed','evidence','mu']}
    ok=joints['passed'];ev=joints['evidence'];cond=joints['mu']
    x,l,mu,n=design();v=x[:,:2]
    obs=np.load(D/'generating.npz');g=obs['spectra']
    assert np.array_equal(x,obs['truth']) and np.array_equal(l,obs['model'])
    assert np.allclose(data(),obs['stock']+mu[:,None]+n,atol=1e-9,rtol=0.)
    # Simple paired tests at matched state. No template selection.
    idx=np.arange(N);i=l//4;h=l%4
    effect=dict(thermal=kl(g[idx,h+4]-g[idx,h]),trace=kl(g[idx,i*4+1]-g[idx,i*4]),
                middle=kl(g[idx,i*4+2]-g[idx,i*4]),strong=kl(g[idx,i*4+3]-g[idx,i*4]))
    # Fixed-atmosphere direct prior predictive diagnostics across 96 independent cases
    residual=data()-obs['stock']
    pcheck={}
    for t in (0,1):
        ix,w,var,_=noise(t)
        d1=residual[:,ix];maha=(d1*d1)@w-var*(d1@w)**2
        from scipy.stats import chi2
        pcheck[str(t)]=dict(mean_quad=maha.mean(),channels=len(ix),middle90=proportion((maha>=chi2.ppf(.05,len(ix)))&(maha<=chi2.ppf(.95,len(ix)))))
    def single(which):
        z=b['components']
        return {k:z[k][which,idx] for k in ['mu','sd','q','score']}|{'pit':z['pit'][which,:,idx].T}
    base=single(np.zeros(N,int));oracle=single(l)
    avg=b['average']
    fits={key:b[key] for key in ['average','dry','rich','heavy','select','S','I','zero','nonzero']}
    fits.update(grey=base,oracle=oracle)
    hb=hit(base,v)
    rows={}
    for key,m in fits.items():
        inc=hit(m,v)
        opt=dict(logscore=m['score'].mean(),loggain=(m['score']-base['score']).mean(),
                 logse=(m['score']-base['score']).std(ddof=1)/np.sqrt(N),
                 pit=[proportion((q>=.05)&(q<=.95)) for q in m['pit']])
        for d,gas in enumerate(('H2O','CH4')):
            diff=m['mu'][:,d]-v[:,d]
            opt[gas]=dict(coverage=proportion(inc[:,d]),selected=proportion(inc[ok,d]),
                coverage_vs_grey=paired(inc[:,d],hb[:,d]),bias=diff.mean(),mae=abs(diff).mean(),
                width=np.median(m['q'][:,d,1]-m['q'][:,d,0]),sd_to_prior=np.median(m['sd'][:,d])*(12.**.5)/(hi[d]-lo[d]),
                over3=int(np.sum(abs(diff)>3*m['sd'][:,d])))
        rows[key]=opt
    # Match model-specific validated means only when making conditional statements.
    allm=b['components'];ref=a['components']
    sensitivity=np.max([abs(q['mu']-avg['mu'])/avg['sd'] for q in [b[k] for k in ('dry','rich','heavy')]],axis=0)
    prob=avg['prob'][:,0]
    hits=hit(avg,v)
    sub={}
    for tag,membership in {'zero':h==0,'trace':h==1,'middle':h==2,'strong':h==3,'inverted':i==1,'S':i==0}.items():
        z=membership
        sub[tag]=dict(n=int(z.sum()),qualified=int(ok[z].sum()),inc=[proportion(q[z]) for q in hits.T],
                      grey=[proportion(q[z]) for q in hb.T],
                      p_haze=np.median(1-categories(prob)[0,z]),p_inv=np.median(categories(prob)[1,z]),
                      dg=np.median((avg['mu']-base['mu'])[z],axis=0),score=(avg['score']-base['score'])[z].mean())
    gas='CH4';r=rows['average'][gas];s=rows['grey'][gas]
    success=dict(coverage=r['coverage'][0]-s['coverage'][0]>=.05*N and r['coverage_vs_grey'][2]<.05,
           within=r['coverage'][2]<=.9<=r['coverage'][3],width=r['width']<=1.25*s['width'],
           absolute=r['mae']<=s['mae'],held=rows['average']['loggain']>=0,accuracy=int(ok.sum())>=90,
           sensitivity=np.quantile(sensitivity[:,1],.95)<=.5)
    # All case diagnostics remain in the archive even on nonconvergence.
    goodbase=cond[0]&ok[:,None]&ev[0].all(0)[:,None]
    discrepancy=avg['mu']-base['mu']
    traceodds=np.log(prob[[1,5]].sum(0)/prob[[0,4]].sum(0)*3)
    out=dict(coverage=rows,groups=sub,decisions=success,protection=all(success.values()),
             joint=joints,evidence_all=bool(ev.all()),qualified=int(ok.sum()),effect=effect,prior_check=pcheck,
             sensitivity95=np.quantile(sensitivity,.95,axis=0),sensitivity=sensitivity,zero_trace_logbf=traceodds,
             thermal_prob=categories(prob)[1],no_haze_prob=categories(prob)[0],valid_contrast=goodbase,
             gas_contrast=discrepancy,delta_valid_median=[np.median(discrepancy[goodbase[:,j],j]) if goodbase[:,j].any() else None for j in (0,1)],
             mean_qualified_masks=cond,equal_prob=np.bincount(l,minlength=8),truth=x,labels=l,
             sampling_hits=hit(a['average'],v),grid_hits=hits,base_hits=hb)
    put('outcome',out)
    print('usable',sum(ok),'qualified evidences',ev.sum(),'of',ev.size,'passed gates',success)
    return out
if __name__=='__main__':run()
