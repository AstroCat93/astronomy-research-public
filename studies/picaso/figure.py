# SPDX-License-Identifier: GPL-3.0-only
"""Generate the README graphic directly from the evidence records."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import binomtest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent/'evidence'
def read(name): return json.loads((root/(name+'.json')).read_text())
ink='#15354b'
grey='#596f7e'
blue='#215697'
jade='#00766c'
gold='#aa4f1d'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,
                     'xtick.color':grey,'ytick.color':ink,'axes.spines.top':False,
                     'axes.spines.left':False,'axes.spines.right':False,'axes.edgecolor':'#a8bcc5'})
fig=plt.figure(figsize=(12.5,4.3))
axes=[fig.add_axes([l,.24,.224,.48]) for l in (.092,.425,.758)]
for i,(ax,title,sub) in enumerate(zip(axes,
        ['Conditional grid','Interval coverage','Adaptive policy risk'],
        ['513,825 states • one CPU thread','96 simulated atmospheres','128 in-family simulations'])):
    ax.text(0,1.32,title,color=ink,weight='bold',fontsize=13,transform=ax.transAxes)
    ax.text(0,1.18,sub,color=grey,transform=ax.transAxes)
    ax.tick_params(axis='y', length=0, pad=7)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color='#e4eaec',linewidth=.7)
a,b,c=axes
r=read('original')['results']
t=[r[m]['times']['cold'] for m in ('direct','factor','binfirst')]
a.barh([2,1,0],t,height=.51,color=[grey,blue,jade])
for y,sec in zip([2,1,0],t):
    a.text(sec+90,y,f'{sec:,.0f}',va='center',fontsize=10,weight='bold')
a.set(yticks=[2,1,0],yticklabels=['Direct','Native','Channel first'],xlim=(0,6100),
      xticks=[0,2000,4000,6000],xlabel='Cold wall time (s)')
f=read('family')
x=np.array(f['x'])[:,:2]
b.axvline(90,color=grey,ls='--',lw=.9)
for j,(method,col) in enumerate([('grey',grey),('average',jade)]):
    q=np.array(f[method])
    hits=np.sum((q[:,:,0]<=x)&(x<=q[:,:,1]),0)
    for i,n in enumerate(hits):
        y=1-i+.14-.28*j
        ci=np.array(binomtest(n,96).proportion_ci(.95,method='wilson'))*100
        b.plot(ci,[y,y],color=col,lw=2)
        b.plot([n*100/96],[y],marker=['s','o'][j],color=col,ms=7)
b.set(yticks=[1,0],yticklabels=['Water','Methane'],xlim=(60,100),ylim=(-.52,1.52),
      xlabel='Truth in 90% interval (%)')
a.text(-.26,-.38,'All methods share gas paths.',color=grey,transform=a.transAxes,fontsize=9)
b.text(-.13,-.38,'■  Fixed slope, grey only',color=grey,transform=b.transAxes,fontsize=9)
b.text(.56,-.38,'●  Mixture',color=jade,transform=b.transAxes,fontsize=9)
z=read('design')
idx=np.arange(128)
truth=np.array(z['x'])[:128,:2]
m=np.asarray(z['labels'])[:128]
def risk(act):
    e=np.array(z['mom'])[act,idx,:2,0]-truth
    p=np.array(z['prob'])[act,idx]
    delta=np.c_[e[:,1],e[:,0],p[:,[2,3,6,7]].sum(1)-(m%4>=2),p[:,4:].sum(1)-(m>=4)]
    return ((delta/np.array([2.2/12**.5,1.2/12**.5,(2./9.)**.5,.5]))**2)@np.array([.5,.2,.15,.15])
acts=np.array(z['actions'])[:128]+1
draws=np.random.default_rng(61531139).integers(0,128,(10000,128))
c.axvline(0,color=grey,ls='--',lw=.9)
for j,k in enumerate((1,2,3,acts[:,0],acts[:,1])):
    delta=risk(acts[:,2])-risk(k)
    lo,hi=np.quantile(delta[draws].mean(1),[.025,.975])
    c.plot([lo,hi],[4-j]*2,color=gold,lw=2)
    c.plot(delta.mean(),4-j,'o',color=gold)
c.set(yticks=[4,3,2,1,0],yticklabels=['NIRCam','G395H','Red PRISM','Fisher D','Fisher CH₄'],
      xlabel='Loss difference vs comparator',xlim=(-.08,.10),ylim=(-.5,4.5))
c.text(-.2,-.38,'Negative values favor the adaptive policy.',color=grey,transform=c.transAxes,fontsize=9)
fig.savefig(root/'overview.png',dpi=145,facecolor='white')
