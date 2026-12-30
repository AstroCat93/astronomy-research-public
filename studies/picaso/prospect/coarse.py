# SPDX-License-Identifier: GPL-3.0-only
"""Two one-thread workers, shared anonymous RAM for the smaller bank."""
import os, mmap, multiprocessing as mp, time
import numpy as np
from prospect.bank import worker
from prospect.support import *
def build(which,cpu):
    os.sched_setaffinity(0,{cpu})
    worker(0,which,bank[which])
if __name__=='__main__':
    cpus=binding()
    form=(2,4,*shapes[0],nb)
    page=mmap.mmap(-1,int(np.prod(form))*8)
    bank=np.ndarray(form,dtype=np.float64,buffer=page)
    ctx=mp.get_context('fork')
    children=[ctx.Process(target=build,args=(i,cpus[i%len(cpus)])) for i in (0,1)]
    for p in children:p.start()
    for p in children:p.join();assert p.exitcode==0
    os.sched_setaffinity(0,{cpus[0]})
    from prospect.evaluate import run
    assert np.isfinite(bank[:,0,:,0,0,0]).all()
    run(0,bank)
