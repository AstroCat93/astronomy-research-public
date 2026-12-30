# SPDX-License-Identifier: GPL-3.0-only
import json
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag

def numeric(v):
 if isinstance(v,np.ndarray):return v.tolist()
 if isinstance(v,np.generic):return v.item()
 raise TypeError(type(v))
def write(name,ans):
 Path(name).write_text(json.dumps(ans,indent=1,default=numeric,allow_nan=False))
