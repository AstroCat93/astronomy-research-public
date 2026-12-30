# SPDX-License-Identifier: GPL-3.0-only
"""GPLv3. Transmission operator for the frozen NIRCam input family only."""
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
from stress.profiles import P,Q,u,spectrum
from thermal.engine import ThermalBatch
from model import init
from forward import grid
from posterior.db import DB

def stamp():
    s=Path(DB).stat()
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns
def profile(T,kind):
    if kind=='isothermal':return np.full(257,T,dtype=float)
    need(kind in ('slope','inversion','haze'),'unknown profile family')
    t=T+104.*(u-.5)
    if kind=='inversion':t+=130*np.exp(-((u-.17)/.12)**2)
    return t

def inputs(op,star,t,water,methane):
    need(np.isfinite(t).all() and t.min()>500. and t.max()<1100.,'outside opacity grid')
    need(-10<water<-1. and -10<methane<-1. and np.isfinite([water,methane]).all(),'composition outside supported range')
    q=star.inputs
    need(q['atmosphere']['profile'] is None and q['clouds']['profile'] is None and not q['clouds']['do_holes'] and
         q['approx']['p_reference']==.4 and q['test_mode'] is None and q['approx']['rt_params']['common']['raman']==2
         and q['atmosphere'].get('exclude_mol') in (None,1,{}) and q['star']['radius']==(.939*U.R_sun).to_value(U.cm),'template changed')
    a=deepcopy(star)
    a.gravity(mass=.281,mass_unit=U.M_jup,radius=1.25,radius_unit=U.R_jup)
    vmr=10.**np.array([water,methane,-4.]);bulk=1.-vmr.sum()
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
             o.ngauss==1 and o.resample==1 and np.array_equal(o.wno,self._wno) and len(o.wno)==7712 and
             np.array_equal(o.temps,np.arange(500.,1101.,100.)) and sorted(o.molecules)==sorted(GAS)
             and np.allclose(o.p_log_grid,np.arange(16)/3-5) and len(set(o._pt_ids))==112,'unsupported opacities')
    def sweep(self,x,logk,kind='slope',native=False):
        validate(x,logk);self._check()
        a,col=inputs(self._o,self._s,profile(x[0],kind),*x[1:])
        w=np.linspace(2400.,4200.,25 if kind=='haze' else 2)
        tau=unit(col)[:,None]*np.ones(len(w))
        extra=.10*col.layer['colden'][:,None]*(w/3200.)**4 if kind=='haze' else 0.
        spectra=[]
        for k in 10.**logk:
            a.clouds(df=pd.DataFrame(dict(pressure=np.repeat(Q,len(w)),wavenumber=np.tile(w,256),
                opd=(k*tau+extra).ravel(),w0=.87,g0=.55)))
            spectra.append(spectrum(self._o,a))
        yy=np.array(spectra)
        return yy if native else (self._W@yy.T).T

class GreyBatch(Stock):
    """An isolated, single-thread context. No external mutable connection is accepted.
    Call sweep([T, log10 H2O, log10 CH4], log10_kappa) with float64 arrays.
    The default returns ppm in the 102 bins. native=True returns the full 7712-grid spectra.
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
    def sweep(self,x,logk,kind='slope',native=False):
        validate(x,logk);self._check()
        need(kind!='haze','non-grey aerosol. Use the public forward method')
        _,col=inputs(self._o,self._s,profile(x[0],kind),*x[1:])
        g,a,v,base=self._paths(col)
        k=10.**logk
        if self.method=='direct':
            # Strong pointwise control. Both gas and unit aerosol slant were already calculated once.
            y=np.empty((len(k),g.shape[1]));tmp=np.empty_like(g)
            for j,val in enumerate(k):
                np.subtract(g,(val*a)[:,None],out=tmp)
                np.expm1(tmp,out=tmp)
                y[j]=base-v@tmp
        else:
            np.exp(g,out=g)
            B=np.exp(-k[:,None]*a)*v
            if self.method=='binfirst' and not native:
                return (base+v.sum())*self._norm-B@(self._W@g.T).T
            y=(base+v.sum())-B@g
        need(np.isfinite(y).all() and y.min()>0,'invalid depth')
        return y if native else (self._W@y.T).T
