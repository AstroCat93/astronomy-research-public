# SPDX-License-Identifier: GPL-3.0-only
import json, hashlib
from pathlib import Path
from importlib.metadata import distribution
import numpy as np,pandas as pd
from scipy.linalg.blas import dtrmm
from astropy import units as u
from picaso.justdoit import ATMSETUP
from picaso.optics import RetrieveOpacities
from inputs import GAS
BULK=['H2','He']+GAS
PAIRS=[('H2','H2'),('H2','He'),('H2','CH4')]
def require(z,msg):
 if not z: raise ValueError(msg)
def check():
 pkg=distribution('picaso')
 require(pkg.version=='4.1','require 4.1')
 for p,r in json.load(open('code.json')).items():
  require(hashlib.sha256(Path(pkg.locate_file(p)).read_bytes()).hexdigest()==r['sha256'],'PICASO file changed')
