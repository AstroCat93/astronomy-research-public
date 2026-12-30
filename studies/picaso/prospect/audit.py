# SPDX-License-Identifier: GPL-3.0-only
"""Separate small dense checks for the instrument, posterior and decision algebra."""
from prospect.support import *
from scipy.linalg import solve_triangular
from scipy.integrate import trapezoid
from prospect.results import score
from types import SimpleNamespace
from scipy.special import logsumexp
def white(i,y):
    return solve_triangular(np.linalg.cholesky(cov(i)),y.T,lower=True).T
def logp(i,y,b):
    l=np.linalg.cholesky(cov(i))
    z=solve_triangular(l,(y-b).T,lower=True)
    return -.5*(z*z).sum(0)-len(l)*.5*np.log(2*np.pi)-np.log(np.diag(l)).sum()
def truth():
    x,h,alt,e0,e,t=cohort()
    assert np.ptp(factor**-2*prec)<1e-15
    a,b=(np.load(D/f'ground{i}.npz') for i in (0,1))
    ix=np.argsort(np.r_[a['ids'],b['ids']])
    c=np.vstack([a['b'],b['b']])[ix]
    y=np.load(D/'initial.npz')['y']
    v=np.load(D/'further.npz')
    assert np.max(abs(c[:,sl[0]]+e0-y))<1e-8
    assert np.max(abs(c+e-v['y']))<1e-8
    assert np.max(abs(c@A.T+t-v['pred']))<1e-8
    w=np.load('posterior/extra_H2O.npz')['wn'];wave=1e4/w[::-1]
    op=SimpleNamespace(wno=w)
    matrix=grid(op)
    native=np.vstack([a['native'],b['native']])[ix]
    bin_err=np.max(abs(native@matrix.T-c))
    assert bin_err<1e-6
    for i in (0,63,128,191):
        for j,(_,l,r,_) in enumerate(np.hstack(meta).T):
            keep=(wave>l)&(wave<r)
            nodes=np.r_[l,wave[keep],r]
            direct=trapezoid(np.interp(nodes,wave,native[i,::-1]),nodes)/(r-l)
            assert abs(direct-c[i,j])<1e-6
    assert np.max(np.r_[a['errors'],b['errors']])<1e-6
    return y,v,dict(binning=bin_err,per_case=np.max(np.r_[a['errors'],b['errors']],axis=1).max())
def assess(l,y,v):
    d=np.load(D/f'fit{l}.npz');u=np.load(D/f'policy{l}.npz')
    for name in ['mass','logz','mom','q','prob']:assert np.max(abs(u[name]-d[name][0]))<1e-9
    sh=shapes[l]
    axes,prior=loadgrid(l)
    prob,mu,q,sd0=d['prob'],d['mom'][...,0],d['q'],d['mom'][...,1]
    assert abs(prob.sum(2)-1).max()<1e-8 and prob.min()>=0
    assert (np.diff(q,axis=-1)>0.).all() and (d['pred']>=0).all() and (d['pred']<=1).all()
    # Reconstruct every reported interval and mean from archived marginal masses.
    for j,(x,m) in enumerate(zip(axes,np.split(d['mass'],np.cumsum(sh)[:-1],axis=-1))):
        assert abs(m.sum(2)-1).max()<1e-8 and abs(m@x-mu[:,:,j]).max()<1e-8
        assert abs(m@(x*x)-mu[:,:,j]**2-sd0[:,:,j]**2).max()<1e-8
        width=prior[j]*(hi[j]-lo[j]);end=lo[j]+width.cumsum()
        f=m.cumsum(axis=-1)
        for k,goal in enumerate([.05,.95]):
            ii,jj=np.indices(f.shape[:2]);index=(f<goal).sum(axis=-1)
            where=ii,jj,index
            z=end[index]-width[index]*(f[where]-goal)/m[where]
            assert abs(z-q[:,:,j,k]).max()<1e-8
    p=np.load(D/f'proof{l}.npz')
    err=0.
    for (i,k),org,z in zip(p['ids'],p['ll'],p['marginal']):
        b=p['spectra']
        t=logp(0,y[i],b[:,sl[0]])
        if k:t+=logp(k-1,v['y'][i,sl[k-1]],b[:,sl[k-1]])
        err=max(err,np.max(abs(t-org)))
        assert abs(z.sum((1,2))-prob[k,i]).max()<1e-9
        assert abs(z.sum((0,2))@axes[0]-mu[k,i,0])<1e-9
        assert abs(z.sum((0,1))@axes[1]-mu[k,i,1])<1e-9
    assert err<1e-6
    # Verify all local determinants and methane reductions after Cholesky whitening.
    fisher=[]
    for j,s in enumerate(sl):
        a=white(j,u['jac'][:,s].transpose(0,2,1).reshape(-1,sizes[j])).reshape(N,3,-1)
        fisher.append(a@a.transpose(0,2,1))
    first=np.linalg.inv(np.diag(gasSD**-2)+fisher[0])
    alt=[]
    for j in range(3):
        updated=np.linalg.inv(np.diag(gasSD**-2)+fisher[0]+fisher[j])
        alt.append(np.c_[np.log(np.linalg.det(first)/np.linalg.det(updated))*.5,first[:,1,1]-updated[:,1,1]])
    fer=np.max(abs(u['fish']-np.stack(alt,axis=1)))
    assert fer<1e-8
    # Independent ridge risk after centering standardized responses, direct rectangular least squares.
    c=np.load(D/f'designcheck{l}.npz')
    x=c['features']/sd;x-=x.mean(0)
    ref=[]
    for j,s in enumerate(sl):
        a=white(j,c['spectra'][:,s])
        a-=a.mean(0)
        AA=np.vstack([a,np.sqrt(len(a))*np.eye(sizes[j])]);T=np.vstack([x,np.zeros((sizes[j],4))])
        beta=np.linalg.lstsq(AA,T,rcond=None)[0]
        ref.append((x*x).mean(0)-((AA@beta-T)**2).sum(0)/len(x))
    xer=abs(u['big'][0]-ref).max()
    assert xer<1e-8
    decisions=np.c_[u['fish'].argmax(1),(u['big']@wt).argmax(1),(u['small']@wt).argmax(1)]
    assert np.array_equal(decisions,u['actions'])
    assert hashlib.sha256(decisions.astype('<i8').tobytes()).hexdigest()==get(f'lock{l}')['choices']
    return dict(likelihood=err,fisher=fer,linear_risk=xer)
def audit():
    y,v,diag=truth()
    for i in (0,1):diag[f'order{i}']=assess(i,y,v)
    baseline=get('results')
    a=score()
    assert baseline['guards']==a['guards'] and a['best']==baseline['best']
    assert abs(baseline['pairs']['C']['delta']-a['pairs']['C']['delta'])<1e-9
    put('qa',diag);print('Verified',diag)
if __name__=='__main__':audit()
