# SPDX-License-Identifier: GPL-3.0-only
"""Exercise calculations using only the eight public development spectra as constant-within-class controls."""
import prospect.meta as pm
import prospect.support as sup
import prospect.evaluate as ev
from prospect.evaluate import *
from tempfile import TemporaryDirectory
from scipy.stats import multivariate_normal
def smoke():
    b=np.load(D/'dev.npz')['b']
    dim=(4,6,8)
    with TemporaryDirectory(dir=W) as tmp:
        pm.D=ev.D=Path(tmp);sup.shapes[0]=dim;ev.N=8
        a=np.repeat(b,np.prod(dim),axis=0)
        grid=Support(0,np.split(a,2))
        for i,s in enumerate(sl):
            delta=grid.ll(b[:,s],i)
            sim=multivariate_normal.logpdf((b[:,None,s]-b[None,:,s]).reshape(-1,sizes[i]),cov=cov(i)).reshape(8,8)
            assert np.max(abs(sim-delta[:,::np.prod(dim)]))<1e-6
        p,r=grid.posterior(grid.ll(b[:1,sl[0]],0)[0])
        assert np.allclose(np.array(r['mom'])[:,0],(lo+hi)/2)
        assert np.allclose(np.array(r['mom'])[:,1],gasSD)
        assert np.allclose(r['q'],lo[:,None]+(hi-lo)[:,None]*np.array([.05,.95]))
        g,c=act(p,grid)
        assert np.max(abs(c['fish']))<1e-12
        assert np.isclose(np.sum(r['prob']),1)
        np.savez(ev.D/'initial.npz',y=b[:,sl[0]])
        np.savez(ev.D/'further.npz',y=b,pred=b@A.T)
        grid.indices=np.arange(25)
        ev.policy(grid);ev.assess(grid)
        print('PASS independent development Gaussian score, continuous flat marginals, Fisher tie, end-to-end paths')
if __name__=='__main__':smoke()
