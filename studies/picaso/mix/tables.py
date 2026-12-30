# SPDX-License-Identifier: GPL-3.0-only
"""Compact conditional and model-averaged data tables for independent review."""
from mix.interpret import *
import csv
def save(f,rows):
    with (D/(f+'.csv')).open('w',newline='') as q:
        wr=csv.DictWriter(q,fieldnames=list(rows[0].keys()))
        wr.writeheader();wr.writerows(rows)
def table():
    result=read('outcome');x,t,_,_=design()
    zb=np.array(result['joint']['evidence'])
    mm=np.array(result['joint']['mu'])
    good=np.array(result['joint']['passed'])
    summary=[];per=[];method={};sensitivity=[]
    for arm in ['q2','smc']:
        d=get(arm);o=d['average']
        p=o['prob'][:,0]
        tab={}
        for key,truth,v in [('inversion',t>=4,p[4:].sum(0)),('haze',t%4>0,1-p[[0,4]].sum(0)),('substantial',t%4>=2,p[[2,3,6,7]].sum(0))]:
            okay=(v>=.5)==truth
            prob=np.where(truth,v,1-v)
            prior={'inversion':.5,'haze':.5,'substantial':1./3}[key]
            tab[key]=dict(accuracy=proportion(okay),wrong90=int(sum(prob<=.10)),brier=np.mean((v-truth)**2),
                  constant=np.mean((prior-truth)**2),baseline_half=np.mean((.5-truth)**2),
                  contrast=[np.median(v[truth]),np.median(v[~truth])])
        for m in ['average','dry','rich','heavy','select','components']:
            v=d[m]
            for j in range(N):
                for l in range(8 if m=='components' else 1):
                    def val(k):
                        if m=='components':return v[k][l,j]
                        return v[k][j]
                    rec=dict(method=arm,case=j,truth=models[t[j]],fit=models[l] if m=='components' else m,
                       pass_mix=int(good[j]),logz=v['logZ'][l,0,j] if m=='components' else (v['logZ'][0,j] if m!='select' else ''),
                       logscore=val('score'),pass_evidence=int(zb[l,:,j].all()) if m=='components' else '',
                       probability=p[l,j] if m=='components' else '',selected=models[v['model'][0,j]] if m=='select' else '')
                    for g,k in enumerate(['h2o','ch4']):
                        rec.update({k+'_truth':x[j,g],k+'_mean':val('mu')[g],k+'_SD':val('sd')[g],
                                    k+'_q05':val('q')[g,0],k+'_q95':val('q')[g,1],
                                    k+'_pass_mean':int(mm[l,j,g]) if m=='components' else ''})
                    per.append(rec)
        for tag,h in [('average',hit(o,x[:,:2])),('grey',hit({k:d['components'][k][0] for k in ['q','mu']},x[:,:2]))]:
            tab[tag]=[proportion(h[:,g]) for g in [0,1]]
        method[arm]=tab
    for tag,d in result['coverage'].items():
        for g in ['H2O','CH4']:
            q=d[g];cov=q['coverage']
            summary.append(dict(method=tag,parameter=g,hits=cov[0],n=cov[1],wilson_lo=cov[2],wilson_hi=cov[3],
               selected_hits=q['selected'][0],selected_n=q['selected'][1],median_width=q['width'],mae=q['mae'],bias=q['bias'],
               worse3sd=q['over3'],mean_held=d['logscore'],gain_held=d['loggain'],se_gain=d['logse'],
               region1=d['pit'][0][0],region2=d['pit'][1][0]))
    save('coverage',summary);save('abundances',per)
    put('binary',method)
    return method
if __name__=='__main__':table()
