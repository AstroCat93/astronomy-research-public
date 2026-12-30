# SPDX-License-Identifier: GPL-3.0-only
"""Recalculate the reported decisions from derived, non-spectral evidence."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parent
E = ROOT / 'evidence'


def read(name):
    return json.loads(Path(name).read_text())


def verify_files():
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest, name


def timing():
    rows = read(E/'original.json')['results']
    for name, a in rows.items():
        t = a['times']
        assert a['pass'] and a['shape'] == [16, 513825]
        assert (t['N'],t['gas'],t['fill']) == (513825,7905,15)
        assert t['N'] == t['gas']*65
        assert abs(t['cold'] - sum(t[k] for k in
                   ['imports','init','first','inputs','physical','posterior','store'])) < 1.e-7
        assert max(a[k] for k in ['delta_b','delta_ll','logZ','held_score','quantiles',
                                   'minimum','pred_ppm','held_ppm','held_Q']) <= 1e-6
        assert max(a['mean'],a['sd']) <= 1.e-7
    for tag, times in [('original', {k:r['times'] for k,r in rows.items()})] + [
        (k,read(E/(k+'.json'))['times']) for k in ['repeat','clean']]:
        for key in ['cold','warm']:
            d, f, b = [times[k][key] for k in ('direct','factor','binfirst')]
            print(f'{tag} {key} seconds: {d:.3f}, {f:.3f}, {b:.3f}. Ratios D/B {d/b:.4f}, F/B {f/b:.4f}')
    assert round(rows['direct']['times']['cold']/rows['binfirst']['times']['cold'],2)==10.75
    for tag in ['repeat','clean']:
        record = read(E/(tag+'.json'))
        assert all(k['N']==6825 and k['gas']==105 for k in record['times'].values())
        for v in record['parity'].values():
            assert v['ok'] and v['real_argmax_equal'] and v['q']==0.
            assert max(v[k] for k in ('b','ll','real_ll_max','real_logZ_max'))<1e-6
            assert max(v[k] for k in ('mean','sd','real_mean_sd_max'))<1e-7
    stock = read(E/'stock-check.json')
    assert stock['non_grey_refused'] and stock['likelihood_count']==60
    assert max(np.max(stock['errors']), stock['real_nll_max_nat']) < 1e-6


def check_orders(rows):
    limits = dict(mean=.1,width=.05,intervals=.2,logZ=.1,score=.1,
                  prediction=.1,held=.1,held_width=.05)
    ok = np.array([all(r[k]<=v for k,v in limits.items()) for r in rows])
    accept = ok & [r['screen'] for r in rows]
    assert np.array_equal(accept, [r['accepted'] for r in rows])
    assert (len(rows),ok.sum(),accept.sum()) == (64,18,16)
    print('Separate grid check: 18/64 converged, 16/64 also passed the screen.')


def calibrate(d):
    x = np.array(d['x'])[:,:2]
    assert x.shape == (96,2)
    inc = {}
    for name in ('grey','zero','select','average','smc','dry','rich','heavy'):
        q = np.asarray(d[name])
        inc[name] = (q[:,:,0]<=x) & (x<=q[:,:,1])
        print(name, 'H2O and CH4 hits', inc[name].sum(0),
              'median widths', np.median(q[:,:,1]-q[:,:,0],0))
    a, b = inc['average'], inc['grey']
    assert np.array_equal(a.sum(0),[89,85]) and np.array_equal(b.sum(0),[71,80])
    assert np.array_equal(inc['zero'].sum(0),[70,85])
    assert np.array_equal(inc['select'].sum(0),[89,84])
    high = np.array(d['labels'])%4 >= 2
    assert (high.sum(), b[high,0].sum(), a[high,0].sum()) == (28,7,25)
    assert sum(d['ok'])==90 and np.sum(d['evidence'])==1510
    for i, g in enumerate(['H2O','CH4']):
        plus,minus = int((a & ~b)[:,i].sum()),int((b & ~a)[:,i].sum())
        p = binomtest(plus,plus+minus,.5).pvalue
        print(g, 'gained/lost', plus, minus, 'exact paired p', p,
              'mixture 95% Wilson',binomtest(int(a[:,i].sum()),96).proportion_ci(.95,method='wilson'))
        if i == 1:
            assert (plus,minus)==(6,1) and abs(p-.125)<1.e-12
            assert not d['methane_gates']['coverage']


def design(d):
    x, label = np.array(d['x']), np.array(d['labels'])
    i = np.arange(192)
    sd = np.array([2.2/np.sqrt(12),1.2/np.sqrt(12),np.sqrt(2/9),.5])
    w = np.array([.50,.20,.15,.15])
    chosen = np.asarray(d['actions'])
    actions = {k:np.full(192,j) for j,k in enumerate(['base','C','H','P'])}
    actions.update({k:chosen[:,j]+1 for j,k in enumerate('DFB')})
    assert np.array_equal(chosen[:,:2], np.array(d['fish']).argmax(1))
    for j, size in enumerate(['big','small']):
        assert np.array_equal(chosen[:,j+2],(np.array(d[size])@w).argmax(1))
    assert sum(d['ok'])==192
    loss = {}
    for tag,act in actions.items():
        m,p,q,h = [np.array(d[k])[act,i] for k in ('mom','prob','q','score')]
        error = m[:,:2,0]-x[:,:2]
        errs = np.c_[error[:,1],error[:,0],p[:,[2,3,6,7]].sum(1)-(label%4>=2),
                    p[:,4:].sum(1)-(label>=4)]
        loss[tag] = ((errs[:128]/sd)**2)@w
        cover = (q[:,:,0]<=x) & (x<=q[:,:,1])
        width = q[:,:,1]-q[:,:,0]
        print(tag,'loss',loss[tag].mean(),'main H2O and CH4',cover[:128,:2].sum(0))
        if tag=='base':
            widths = width
            base_score = h
        if tag=='B':
            assert np.array_equal(np.bincount(act[:128]),[0,8,111,9])
            assert np.array_equal(cover[:128,:2].sum(0),[115,116])
            assert np.array_equal(cover[128:,:2].sum(0),[50,59])
            print('Mismatch width reduction',1-width[128:,:2].mean(0)/widths[128:,:2].mean(0))
            print('Main held log score change', (h-base_score)[:128].mean())
    draws = np.random.default_rng(61531139).integers(0,128,(10000,128))
    pass_risk = True
    for k in 'CHPDF':
        delta = loss['B'] - loss[k]
        ci = np.quantile(delta[draws].mean(1),[.025,.975])
        print('B minus', k, 'mean, paired 95% interval',delta.mean(),ci)
        pass_risk &= bool(ci[1]<0 and -delta.mean()>=.05*loss[k].mean())
    assert not pass_risk and not d['gates']['risk']
    assert abs(loss['P'].mean()-.310578521)<1e-8
    assert abs(loss['B'].mean()-.345536184)<1e-8


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Re-enable Python assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ('qualification','family','design'):
        parser.add_argument('--'+k, type=Path, default=E/(k+'.json'))
    opts = parser.parse_args()
    verify_files()
    timing()
    check_orders(read(opts.qualification))
    calibrate(read(opts.family))
    design(read(opts.design))
    print('Verified stored records and recomputed decisions. No physical regeneration in this command.')
