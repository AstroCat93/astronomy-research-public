# SPDX-License-Identifier: GPL-3.0-only
from copy import copy
import numpy as np
from scipy.linalg.blas import dtrmm
from numba import njit
from picaso.justdoit import ATMSETUP
from picaso.optics import RetrieveOpacities, _interpolate_hdf5_log_opacity
from jac.batch import require as need, BULK, GAS, PAIRS
from stress.profiles import P,Q

def column(op,row):
    q=row.inputs
    atm=ATMSETUP(q)
    atm.wavenumber=op.wno
    for k in ['gravity','mass','radius']:setattr(atm.planet,k,q['planet'][k])
    atm.get_profile()
    atm.get_mmw()
    atm.get_density()
    atm.get_altitude(p_reference=.4)
    atm.get_column_density()
    atm.get_needed_continuum(op.rayleigh_molecules,op.avail_continuum,exclude_mol={})
    need(set(map(tuple,atm.continuum_molecules))==set(PAIRS) and set(atm.rayleigh_molecules)==set(BULK),'opacity mixture')
    atm.molecules=np.array([m for m in atm.molecules if m in op.molecules])
    need(list(atm.molecules)==GAS and np.all(np.diff(atm.level['z'])<0) and atm.layer['colden'].min()>0,'lines or geometry')
    return atm


def mixture_coefficients(a):
    lev=a.level;lay=a.layer
    m=np.ascontiguousarray(lay['mixingratios'][BULK].to_numpy())
    p=lev['pressure']/a.c.pconv
    t=lev['temperature'];tl=lay['temperature']
    # Both non-isothermal terms of PICASO optics.compute_opacity.
    factor=tl/(t[:-1]*t[1:])/np.diff(p)
    A=factor*np.diff(t*p)
    B=-factor*np.diff(t)
    c=a.c.rgas*273.15**2*.5e5*(A*np.diff(p**2)+B*(2./3.)*np.diff(p**3))
    c/=1.01325**2*(a.planet.gravity/100.)*tl*lay['mmw']
    r=lay['mmw']*a.c.amu/lay['colden']
    cia=(r*c*m[:,0])[:,None]*m[:,[0,1,3]]
    return m*a.c.amu,np.ascontiguousarray(cia),r


@njit(cache=True)
def onepass(m,c,r,lines,cont,ray,cloud):
    out=np.empty((lines.shape[1],lines.shape[2]))
    for i in range(out.shape[0]):
        for k in range(out.shape[1]):
            val=(m[i,0]*ray[0,k]+m[i,1]*ray[1,k]+m[i,2]*(ray[2,k]+lines[0,i,k])
                 +m[i,3]*(ray[3,k]+lines[1,i,k])+m[i,4]*(ray[4,k]+lines[2,i,k])
                 +c[i,0]*cont[0,i,k]+c[i,1]*cont[1,i,k]+c[i,2]*cont[2,i,k])
            if cloud is not None:val+=r[i]*cloud[i,k]
            out[i,k]=val
    return out
