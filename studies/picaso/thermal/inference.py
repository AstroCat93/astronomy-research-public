# SPDX-License-Identifier: GPL-3.0-only
"""Common local Gaussian comparison. Coordinates standardized by prior SD."""
import csv,hashlib,json
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from thermal.constants import ERR,PRIOR
ROOT=Path('thermal')
def observed():
    filename=ROOT/'cam.csv';sf=ROOT/'star.csv'
    ref=json.load(open('sources.json'))['cam']
    digest=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
    assert digest(filename)==ref['tap']['sha256'] and digest('cam.dat')==ref['sha256']
    assert digest(sf)==json.load(open(ROOT/'stellar.json'))['sha256']
    star=[r for r in csv.DictReader(open(sf)) if 'MANCINI_ET_AL__2018' in r['pl_refname']]
    assert len(star)==1 and [float(star[0][k]) for k in ['pl_bmassj','st_rad','st_teff']]==[.281,.939,5485.]
    rows=list(csv.DictReader(open(filename)))
    assert len(rows)==107 and all(x['plntname']=='WASP-39 b' and 'NIRCam' in x['instrument'] and x['plntranreflink']==ref['link'] and x['plntransdeplim']=='0' for x in rows)
    w,b,y,s,e=np.array([[float(x[k]) for x in rows] for k in ['centralwavelng','bandwidth','plntransdep','plntransdeperr1','plntransdeperr2']])
    assert np.allclose(np.c_[w,b,s*1e4],np.loadtxt('cam.dat'),atol=1e-8,rtol=0.) and np.array_equal(s,-e)
    assert np.isfinite(y).all()
    return y[2:-3]*1e4
def sigma(model):
    if model==0:return np.diag(ERR)
    lag=np.abs(np.subtract.outer(np.arange(102),np.arange(102)))
    return np.linalg.cholesky(ERR[:,None]*ERR[None,:]*(.65*np.eye(102)+.25*.6**lag+.1))
