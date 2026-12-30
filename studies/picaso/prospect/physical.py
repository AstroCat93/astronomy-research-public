# SPDX-License-Identifier: GPL-3.0-only
"""GPLv3 local extended discrete transmission operator, restricted to prospect/PLAN.md."""
import numpy as np,pandas as pd,time,copy
from pathlib import Path
import picaso.justdoit as jdi
import astropy.units as U
from inputs import GAS
from scipy.constants import h,c,k
def init(db='work/test.db',tstar=5350.,query='linear'):
    op=jdi.opannection(filename_db=db,query_method=query)
    assert op.nwno==11662 and sorted(op.molecules)==sorted(GAS)
    s=jdi.inputs()
    s.phase_angle(0.)
    s.approx(p_reference=.4,raman='none')
    wave=np.linspace(2.,5.6,30001)
    meter=wave*1e-6
    flux=(np.pi*2*h*c**2/meter**5/np.expm1(h*c/(meter*k*tstar)))*10 # W/m^3 to erg/(cm^3 s)
    fpath=f"work/prospect/star-{tstar}-{__import__('os').getpid()}.txt"
    np.savetxt(fpath,np.c_[wave,flux])
    s.star(op,filename=fpath,w_unit='um',f_unit='erg /(cm3 s)',radius=.94,radius_unit=U.R_sun)
    return op,s

import numpy as np
import pandas as pd
from copy import deepcopy
from pathlib import Path
from scipy.linalg.blas import dtrmm
from scipy.sparse import csr_matrix
from astropy import units as U
from picaso.optics import RetrieveOpacities
from jac.batch import check,require as need,GAS,BULK,PAIRS
from stress.shared import column,mixture_coefficients,onepass
from stress.profiles import P,Q,u
from thermal.engine import ThermalBatch

from prospect.meta import grid
from prospect.db import DB

def stamp():
    s=Path(DB).stat()
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns
def profile(T,kind):
    if kind=='isothermal':return np.full(257,T,dtype=float)
    need(kind in ('slope','inversion','haze'),'unknown profile family')
    t=T+104.*(u-.5)
    if kind=='inversion':t+=130*np.exp(-((u-.17)/.12)**2)
    return t

def inputs(op,star,t,water,methane,co2=-4.):
    need(np.isfinite(t).all() and t.min()>500. and t.max()<1100.,'outside opacity grid')
    need(-10<water<-1. and -10<methane<-1. and np.isfinite([water,methane]).all(),'composition outside supported range')
    q=star.inputs
    need(q['atmosphere']['profile'] is None and q['clouds']['profile'] is None and not q['clouds']['do_holes'] and
         q['approx']['p_reference']==.4 and q['test_mode'] is None and q['approx']['rt_params']['common']['raman']==2
         and q['atmosphere'].get('exclude_mol') in (None,1,{}) and q['star']['radius']==(.939*U.R_sun).to_value(U.cm),'template changed')
    a=deepcopy(star)
    a.gravity(mass=.281,mass_unit=U.M_jup,radius=1.25,radius_unit=U.R_jup)
    vmr=10.**np.array([water,methane,co2]);bulk=1.-vmr.sum()
    a.atmosphere(df=pd.DataFrame(dict(pressure=P,temperature=t,H2=.85*bulk,He=.15*bulk,**dict(zip(GAS,vmr)))))
    return a,column(op,a)
def validate(x,cloud):
    need(isinstance(x,np.ndarray) and x.dtype==np.float64 and x.shape==(3,) and np.isfinite(x).all(),'three finite float64 values')
    need(isinstance(cloud,np.ndarray) and cloud.dtype==np.float64 and cloud.ndim==1 and 0<len(cloud)<=128
         and np.isfinite(cloud).all() and cloud.min()>=-8. and cloud.max()<=.5,'finite float64 log amplitudes')
def unit(a):
    return a.layer['colden']*(Q>=.0003)

class Stock:
    """Public inputs.spectrum with shared configuration and one prepared column per cloud sweep."""
    def __init__(self):
        check()
        self._initial=stamp()
        op,star=init(DB,tstar=5485.)
        star.inputs['star']['radius']=(.939*U.R_sun).to_value(U.cm)
        self.W=grid(op);self.W.flags.writeable=False
        self._W=csr_matrix(self.W)
        self._wno=op.wno.copy()
        self._o=op;self._s=star
        self._check()
    def _check(self):
        o=self._o
        need(self._initial==stamp(),'opacity source changed. Create a new operator')
        need(type(o) is RetrieveOpacities and o.get_opacities.__func__ is RetrieveOpacities.get_opacities and
             o.ngauss==1 and o.resample==1 and np.array_equal(o.wno,self._wno) and len(o.wno)==11662 and
             np.array_equal(o.temps,np.arange(500.,1101.,100.)) and sorted(o.molecules)==sorted(GAS)
             and np.allclose(o.p_log_grid,np.arange(16)/3-5) and len(set(o._pt_ids))==112,'unsupported opacities')
class GreyBatch(Stock):
    """An isolated, single-thread context. No external mutable connection is accepted.
    Call sweep([T, log10 H2O, log10 CH4], log10_kappa) with float64 arrays.
    The default returns ppm in the 569 bins. native=True returns the full 11662-grid spectra.
    """
    def __init__(self,method='factor'):
        need(method in ('direct','factor','binfirst'),'unsupported exact method')
        super().__init__()
        self.method=method
        op=self._o
        self.tc=np.arange(500.,1101.,25.)
        need(np.isin(self.tc,np.unique(op.cia_temps)).all(),'CIA row missing')
        c,db=op.db_connect()
        try:
            lines=op._get_query_molecular(op._pt_ids,GAS,c)
            data=op._get_query_continuum(self.tc,[x+y for x,y in PAIRS],c)
        finally:db.close()
        # Use the pinned compiled PICASO routine on original float64 logs, without HDF5 quantization.
        self._table=np.array([[lines[g+'_'+str(k)] for k in op._pt_ids] for g in GAS],float)
        need(np.isfinite(self._table).all() and self._table.min()>=0,'invalid table')
        self._table[self._table==0]=1e-50
        np.log10(self._table,out=self._table)
        self._cia=np.array([[data[x+y+'_'+str(t)][::op.resample][op.loc] for t in self.tc] for x,y in PAIRS],float)
        self._ray=np.stack([op.rayleigh_opa[g] for g in BULK])
        self._norm=self._W@np.ones(op.nwno)
        for v in (self._table,self._cia,self._ray,self.tc,self._norm):v.flags.writeable=False
        self._lines=np.empty((3,256,op.nwno));self._cont=np.empty_like(self._lines)
        self.clear()
    def clear(self):
        self._key=None;self.nfill=0;self.nhit=0
    def _opacity(self,col):
        t=col.layer['temperature'];p=col.layer['pressure']/col.c.pconv
        key=(p.tobytes(),t.tobytes())
        if key!=self._key:
            # Invalidate first so a failing partial fill cannot be reused.
            self._key=None
            # The parent helper expects _op. Keep it local to this instance.
            self._op=self._o
            ThermalBatch._fill(self,t,p,self._lines,np.ones(256,bool))
            idx=np.argmin(abs(t[:,None]-self.tc),axis=1)
            for j in range(3):np.take(self._cia[j],idx,axis=0,out=self._cont[j],mode='clip')
            self._key=key;self.nfill+=1
        else:self.nhit+=1
    def _paths(self,col):
        self._opacity(col)
        m,c,r=mixture_coefficients(col)
        gas=onepass(m,c,r,self._lines,self._cont,self._ray,None)
        lev=col.level;z=lev['z']
        rad=np.sqrt(np.maximum(z[None,:]**2-z[1:,None]**2,0.))
        n=lev['pressure'][:-1]/lev['temperature'][:-1]/col.c.k_b
        chord=np.asfortranarray(-2*np.diff(rad,axis=1)*n)
        # Negative log transmission of the gas, stored with a negative sign for exp.
        gaslog=dtrmm(-1.,chord,gas.T,side=1,lower=1,trans_a=1,overwrite_b=1).T
        unit_tau=chord@(r*unit(col))
        scale=1e6/self._s.inputs['star']['radius']**2
        area=(2*scale*z[1:])*lev['dz'][1:]
        return gaslog,unit_tau,area,scale*z[-1]**2

from mix.defs import T0,lo,hi,fractions
from picaso.wavelength import regrid
import pandas as pd
import miepython
class Dust:
    def __init__(self,r=.225):
        self.w=np.linspace(1900.,4200.,116)
        q,qs,_,g=miepython.efficiencies(1.55-.001j,2*r,1e4/self.w)
        self.k=3*q/(4*2.5*r*1e-4);self.omega=qs/q;self.g=g
        assert np.all((self.omega>0)&(self.omega<=1)&(abs(g)<=1)&(self.k>0))
class Public(Stock):
    def __init__(self):
        super().__init__()
        self.d=Dust()
    def run(self,x,h,alt=None):
        i,j=divmod(h,4)
        if alt is None:
            t=profile(T0,'inversion' if i else 'slope')
            co2,r,f=-4.,.225,fractions[j]
        else:
            co2,r,f,dt,amp=alt
            t=profile(T0+dt,'slope')+amp*np.exp(-((u-.17)/.12)**2)
        a,c=inputs(self._o,self._s,t,*x[:2],co2)
        dust=self.d if r==.225 else Dust(r)
        gray=10**x[2]*unit(c)[:,None]
        haze=f*c.layer['colden'][:,None]*dust.k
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
        need(isinstance(c,np.ndarray) and c.ndim==1 and len(c) in (1,52,76),'invalid sweep length')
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

def spectrum(op,a):
    r=a.spectrum(op,calculation='transmission',full_output=False)
    assert np.array_equal(r['wavenumber'],op.wno)
    y=r['transit_depth']*1e6
    assert y.shape==(11662,) and np.all(np.isfinite(y)) and np.min(y)>0
    return y
