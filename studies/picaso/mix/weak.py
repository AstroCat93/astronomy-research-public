# SPDX-License-Identifier: GPL-3.0-only
"""Four additional public optical controls. No inference. Prior study unchanged."""
from mix.physical import *
from stress.profiles import u
def main():
    start=tic()
    obj=Public();x=np.array([-2.815,-6.917,-2.797]);out=[];temp=[]
    for amp in [0.,18.]:
        tp=profile(T0,'slope')+amp*np.exp(-((u-.17)/.12)**2)
        temp.append(tp)
        assert bool(np.min(np.diff(tp))<0)==bool(amp)
        for j in (0,1):
            a,c=inputs(obj._o,obj._s,tp,*x[:2]);d=obj.d
            gray=10**x[2]*unit(c)[:,None];haze=fractions[j]*c.layer['colden'][:,None]*d.k
            total=gray+haze;scatter=.87*gray+haze*d.omega
            w=np.divide(scatter,total,out=np.zeros_like(total),where=total>0)
            g=np.divide(.55*.87*gray+d.g*haze*d.omega,scatter,out=np.zeros_like(total),where=scatter>0)
            a.clouds(df=pd.DataFrame(dict(pressure=np.repeat(Q,len(d.w)),wavenumber=np.tile(d.w,256),
                       opd=total.ravel(),w0=w.ravel(),g0=g.ravel())))
            out.append(spectrum(obj._o,a))
    Y=np.array(out)@obj.W.T
    ix=np.array([(a,b) for a in range(4) for b in range(a+1,4)])
    effect=kl(Y[ix[:,1]]-Y[ix[:,0]])
    np.savez_compressed(D/'weak.npz',native=out,b=Y,temp=temp,x=x,ix=ix,effect=effect)
    z=dict(steps=[np.sum(np.diff(q)<0) for q in temp],ix=ix,effect=effect,wall=tic()-start,cpu=time.process_time())
    put('weak',z);print(z)
if __name__=='__main__':main()
