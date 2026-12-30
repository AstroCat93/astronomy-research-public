# SPDX-License-Identifier: GPL-3.0-only
from prospect.support import *
def diagnostic():
    actions=np.load(D/'policy1.npz')
    outcomes=np.load(D/'fit1.npz')
    expected=actions['big'][:main]@wt
    x,k,*_=cohort()
    q=np.arange(main)
    truth=np.c_[x[:,1],x[:,0],k%4>=2,k>=4][:main]
    result={}
    for tag,ix in [('base',np.zeros(main,int))]+[(key,np.full(main,n+1)) for n,key in enumerate('CHP')]+[(key,actions['actions'][:main,n]+1) for n,key in enumerate('DFB')]:
        z=outcomes['prob'][ix,q]
        v=outcomes['mom'][ix,q]
        est=np.c_[v[:,1,0],v[:,0,0],z[:,[2,3,6,7]].sum(1),z[:,4:].sum(1)]
        err=((truth-est)/sd)**2*wt
        assert abs(err.sum(1).mean()-get('results')['strategies'][tag]['main']['loss'])<1e-8
        if tag=='base':ref=err
        result[tag]=dict(contributions=err.mean(0),expected_gain=0. if tag=='base' else expected[q,ix-1].mean(),realized_gain=(ref-err).sum(1).mean())
    put('diagnostics',result)
if __name__=='__main__':diagnostic()
