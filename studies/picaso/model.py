# SPDX-License-Identifier: GPL-3.0-only
import numpy as np,pandas as pd,time,copy
from pathlib import Path
import picaso.justdoit as jdi
import astropy.units as u
from inputs import GAS
from scipy.constants import h,c,k
def init(db='work/test.db',tstar=5350.,query='linear'):
    op=jdi.opannection(filename_db=db,query_method=query)
    assert op.nwno==7712 and sorted(op.molecules)==sorted(GAS)
    s=jdi.inputs()
    s.phase_angle(0.)
    s.approx(p_reference=.4,raman='none')
    wave=np.linspace(2.,4.6,22001)
    meter=wave*1e-6
    flux=(np.pi*2*h*c**2/meter**5/np.expm1(h*c/(meter*k*tstar)))*10 # W/m^3 to erg/(cm^3 s)
    fpath=f'work/star-{tstar}.txt'
    np.savetxt(fpath,np.c_[wave,flux])
    s.star(op,filename=fpath,w_unit='um',f_unit='erg /(cm3 s)',radius=.94,radius_unit=u.R_sun)
    return op,s
