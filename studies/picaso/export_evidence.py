# SPDX-License-Identifier: GPL-3.0-only
"""Export small derived simulation records. No observed or simulated spectra are copied."""
import json
from pathlib import Path
import sys
import numpy as np


def read(name):
    return json.loads(Path(name).read_text())


def family():
    r = read('mix/outcome.json')
    z = read('mix/q2_fits.json')
    a = {'x':r['truth'], 'labels':r['labels'], 'ok':r['joint']['passed'],
         'evidence':r['joint']['evidence'], 'methane_gates':r['decisions']}
    for key in ['average','zero','select','dry','rich','heavy']:
        a[key] = z[key]['q']
    a['grey'] = z['components']['q'][0]
    a['smc'] = read('mix/smc_fits.json')['average']['q']
    return a


def design():
    from prospect.cohort import cohort
    x, labels, *_ = cohort()
    gate = read('prospect/gates.json')
    d = dict(x=x, labels=labels, ok=gate['qa'], agree=gate['agree'],
             gates=read('prospect/results.json')['guards'],
             max_error={k:float(np.max(v)) for k,v in gate['error'].items()})
    with np.load('prospect/fit1.npz') as a:
        for k in ['mom','prob','q','pred','score']:
            d[k] = a[k]
    with np.load('prospect/policy1.npz') as a:
        for k in ['actions','big','small','fish']:
            d[k] = a[k]
    return d


if __name__ == '__main__':
    mode, dst = sys.argv[1:]
    data = {'design':design,'family':family}[mode]()
    with Path(dst).open('x') as f:
        json.dump(data, f, default=lambda x:x.tolist(), allow_nan=False, separators=(',',':'))
