# SPDX-License-Identifier: GPL-3.0-only
import numpy as np
PRIOR=np.array([.15,.15,.15,.012,20.,20.,.15,.15])
TRUTH=np.array([.14,-.23,.17,.25,.36,-.45,.30,-.22])
ERR=np.loadtxt('cam.dat')[2:-3,2]
def quality(runs):
    a=runs['primary']['K']
    def delta(k,s):
        return np.max(abs((runs[k]['K']-a[:,s])*PRIOR[s]/ERR[:,None]),axis=0)
    w=delta('wide',slice(None));f=delta('half',slice(4,6));b=delta('practical',slice(4,6))
    return dict(wide=w,half=f,practical=b,converged=bool(max(w.max(),f.max())<=.02),broad_ok=bool(b.max()<=.05))
