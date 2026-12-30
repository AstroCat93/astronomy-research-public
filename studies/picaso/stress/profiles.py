# SPDX-License-Identifier: GPL-3.0-only
from copy import deepcopy
import numpy as np
import pandas as pd
from astropy import units as U
from inputs import GAS
P=np.geomspace(1e-5,.4,257)
Q=np.sqrt(P[1:]*P[:-1])
u=np.log(P/P[0])/np.log(P[-1]/P[0])

def spectrum(op,a):
    r=a.spectrum(op,calculation='transmission',full_output=False)
    assert np.array_equal(r['wavenumber'],op.wno)
    y=r['transit_depth']*1e6
    assert y.shape==(7712,) and np.all(np.isfinite(y)) and np.min(y)>0
    return y
