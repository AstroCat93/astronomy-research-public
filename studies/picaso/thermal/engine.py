# SPDX-License-Identifier: GPL-3.0-only
import numpy as np
from picaso.optics import _interpolate_hdf5_log_opacity as interpolate
from jac.batch import require as need
def segments(changed):
    idx=np.flatnonzero(np.diff(np.r_[False,changed,False]))
    for a,b in idx.reshape(-1,2):yield slice(a,b)
class ThermalBatch:
    def _fill(self,t,p,lines,changed):
        v,w,ll,hl,lh,hh=self._op.find_needed_pts(t,p)
        need(min(v.min(),w.min())>=0 and max(v.max(),w.max())<=1,'extrapolated log opacity')
        for sl in segments(changed):
            for j in range(3):
                interpolate(lines[j,sl],self._table[j],ll[sl],hl[sl],hh[sl],lh[sl],
                            v[sl,0],w[sl,0],6.02214086e23)
