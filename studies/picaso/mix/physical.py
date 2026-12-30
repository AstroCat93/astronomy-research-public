# SPDX-License-Identifier: GPL-3.0-only
"""Restricted PICASO native transmission with ideal Mie spheres. GPLv3."""
from mix.defs import *
from posterior.model import GreyBatch,Stock,inputs,profile,need,validate,Q,unit,spectrum
from picaso.wavelength import regrid
import pandas as pd
import miepython
class Dust:
    def __init__(self):
        self.w=np.linspace(2400.,4200.,91);r=.225
        q,qs,_,g=miepython.efficiencies(1.55-.001j,2*r,1e4/self.w)
        self.k=3*q/(4*2.5*r*1e-4);self.omega=qs/q;self.g=g
        assert np.all((self.omega>0)&(self.omega<=1)&(abs(g)<=1)&(self.k>0))
class Public(Stock):
    def __init__(self):
        super().__init__()
        self.d=Dust()
    def run(self,x,h):
        i,j=divmod(h,4)
        a,c=inputs(self._o,self._s,profile(T0,'inversion' if i else 'slope'),*x[:2])
        dust=self.d
        gray=10**x[2]*unit(c)[:,None]
        haze=fractions[j]*c.layer['colden'][:,None]*dust.k
        total=gray+haze
        scatter=.87*gray+haze*dust.omega
        w=np.divide(scatter,total,out=np.zeros_like(total),where=total>0)
        g=np.divide(.55*.87*gray+dust.g*haze*dust.omega,scatter,out=np.zeros_like(total),where=scatter>0)
        need(total.min()>=0. and np.all((w>=0)&(w<=1)&(abs(g)<=1)),'optical input')
        a.clouds(df=pd.DataFrame(dict(pressure=np.repeat(Q,len(dust.w)),wavenumber=np.tile(dust.w,256),
                         opd=total.ravel(),w0=w.ravel(),g0=g.ravel())))
        return spectrum(self._o,a)
class Shared(GreyBatch):
    """Exact channel-first sums for 4 fixed loadings. Return 4 by cloud by channels."""
    def __init__(self):
        super().__init__('binfirst')
        dust=Dust()
        self.kappa=regrid(dust.k[None],dust.w,self._wno)[0]
        self.kappa.flags.writeable=False
    def run(self,x,c,i,native=False):
        need(i in (0,1) and isinstance(x,np.ndarray) and x.dtype==np.float64 and x.shape==(2,),'two log gas fractions')
        xx=np.r_[T0,x]
        need(isinstance(c,np.ndarray) and c.ndim==1 and len(c) in (1,56,80,96,176),'invalid sweep length')
        for j in range(0,len(c),96):validate(xx,c[j:j+96])
        self._check()
        need(np.all(x>=lo[:2]) and np.all(x<=hi[:2]) and c.min()>=lo[2] and c.max()<=hi[2],'unregistered prior')
        _,col=inputs(self._o,self._s,profile(T0,'inversion' if i else 'slope'),*x)
        gas,a,v,base=self._paths(col)
        z=col.level['z'];n=col.level['pressure'][:-1]/col.level['temperature'][:-1]/col.c.k_b
        p=-2*np.diff(np.sqrt(np.maximum(z[None,:]**2-z[1:,None]**2,0.)),axis=1)*n
        h=p@(col.layer['mmw']*col.c.amu)
        B=np.exp(-10.**c[:,None]*a)*v
        # Each wavelength is exponentiated on the original grid before channel integration.
        y=[];tmp=np.empty_like(gas)
        for f in fractions:
            if f==0:np.exp(gas,out=tmp)
            else:
                np.multiply(-h[:,None],f*self.kappa,out=tmp)
                np.add(gas,tmp,out=tmp);np.exp(tmp,out=tmp)
            out=(base+v.sum())-B@tmp if native else (base+v.sum())*self._norm-B@(self._W@tmp.T).T
            y.append(out)
        y=np.array(y)
        need(np.isfinite(y).all() and y.min()>0,'bad output')
        return y
    def all(self,x,c,native=False):
        return np.concatenate([self.run(x,c,i,native=native) for i in (0,1)])
def dev():
    pub=Public();op=Shared();x=np.array([-2.74,-6.73,-2.53])
    y=np.array([pub.run(x,j) for j in range(8)])
    a=op.all(x[:2],x[2:],True)[:,0];p=op.all(x[:2],x[2:])[:,0]
    b=y@pub.W.T
    error=[abs(a-y).max(),abs(b-p).max()]+[abs(score(b,b,t)[0]-score(b,p,t)[0]).max() for t in (0,1)]
    print('DEV delta',error);assert max(error)<=1e-6
    effects=kl(b[[1,3,5,7]]-b[[0,0,4,4]])
    print('effects',effects);assert effects[[1,3],1].max()>=1
    np.savez_compressed(D/'dev.npz',native=y,fast=a,b=b,p=p,effects=effects)
    v=bank().reshape(-1,2)[:8]
    c=gl(80,2)[0]
    op.clear();start=tic()
    for i in (0,1):
        for xx in v:op.run(xx,c,i)
    elapsed=tic()-start
    projected=(8192+18*24+29*39+96)*elapsed/8+480
    print('8 pairs per group',elapsed,'projection CPU s',projected)
    put('dev',dict(error=error,effects=effects,sample=elapsed,projected=projected,mie=miepython.__version__))
    assert projected<4500.
if __name__=='__main__':dev()
