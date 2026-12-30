# SPDX-License-Identifier: GPL-3.0-only
"""Physical runtime. Per-method cold setup and physical bank for the independent solvers."""
import time
start=time.perf_counter()
from mix.physical import *
from mix.engine import run
def main(method):
    pre=tic()
    op=Shared();init=tic()
    op.run(np.array([-2.74,-6.73]),np.array([-2.53]),0)
    first=tic()
    for arm in ['q1','q2'] if method=='quad' else ['smc']:
        run(arm,op)
    z=dict(imports=pre-start,init=init-pre,first=first-init,warm=tic()-first,wall=tic()-start,cpu=time.process_time(),rss=rss(),
           affinity=list(os.sched_getaffinity(0)))
    put(method+'_setup',z)
    print('Finished',method,z)
if __name__=='__main__':main(sys.argv[1])
