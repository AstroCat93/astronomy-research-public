# SPDX-License-Identifier: GPL-3.0-only
import numpy as np, json,sys,resource

def grid(op):
 w,b,e=np.loadtxt('cam.dat').T[:,2:-3]
 assert len(w)==102 and (b==.015).all()
 x=1e4/op.wno[::-1]
 edges=np.linspace(w[0]-b[0]/2,w[-1]+b[-1]/2,103)
 assert np.allclose(edges[:-1]+b/2,w) and x[0]<edges[0] and x[-1]>edges[-1]
 # Integral of linear interpolant, in wavelength. Precompute exact trapezoidal weights.
 U=np.maximum((edges[:,None]-x[:-1])/(x[1:]-x[:-1]),0.).clip(max=1.)
 W=np.zeros((len(edges),len(x)))
 W[:,:-1]=(U-.5*U*U)*np.diff(x)
 W[:,1:]+=.5*U*U*np.diff(x)
 W=np.diff(W,axis=0)/b[:,None]
 assert np.allclose(W.sum(1),1.) and np.allclose(W@x,w) and W.min()>-1e-10
 return np.ascontiguousarray(W[:,::-1])
