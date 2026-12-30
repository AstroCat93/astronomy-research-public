# SPDX-License-Identifier: GPL-3.0-only
"""Build local PICASO databases using separately acquired, hash-checked files."""
import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path
import numpy as np
from inputs import GAS


def read(name):
    return json.loads(Path(name).read_text())


def checked(src, record, dst):
    if hashlib.sha256(src.read_bytes()).hexdigest() != record['sha256']:
        raise ValueError(f'Input digest changed for {src.name}')
    dst = Path(dst)
    dst.parent.mkdir(exist_ok=True, parents=True)
    if dst.exists():
        if dst.read_bytes() != src.read_bytes():
            raise ValueError(f'Local destination changed for {src.name}')
    else:
        shutil.copyfile(src, dst)


def unpack(root, gas, info):
    # Either an exact local section or the complete externally supplied ExoMolOP HDF5.
    cut = root / (gas + '.npz')
    if cut.exists():
        with np.load(cut, allow_pickle=False) as data:
            p, t, w, x = (data[k] for k in ('p', 'T', 'wn', 'sig'))
    else:
        import h5py
        ix = slice(*info['wave'])
        with h5py.File(root / info['url'].split('/')[-1], 'r') as h:
            assert h['xsecarr'].shape == tuple(info['shape'])
            p, t = h['p'][:16], h['t'][4:11]
            w, x = h['bin_edges'][ix], h['xsecarr'][:16, 4:11, ix]
    assert p.shape == (16,) and np.array_equal(t, np.arange(500, 1101, 100))
    assert w.shape == (11662,) and np.all(np.diff(w) > 0)
    assert x.shape == (16, 7, 11662) and np.isfinite(x).all() and x.min() >= 0

    def digest(a):
        return hashlib.sha256(a.astype('<f8').tobytes()).hexdigest()
    assert info['axes'] == dict(wn=digest(w), p=digest(p))
    for j, row in enumerate(x):
        if [digest(a) for a in row] != info['digest'][j] + info['warm'][j]:
            raise ValueError(f'Opacity mismatch for {gas} at pressure index {j}')
    return p, t, w, x


def build(path, tables, extended):
    import picaso.opacity_factory as of
    w = tables[GAS[0]][2]
    use = np.ones(len(w), bool) if extended else (1e4/w > 2.41) & (1e4/w < 4.03)
    assert use.sum() == (11662 if extended else 7712)
    if path.exists():
        raise FileExistsError(path)
    of.build_skeleton(str(path))
    cur, db = of.open_local(str(path))
    for g in GAS:
        p, t, wn, x = tables[g]
        assert np.array_equal(w, wn)
        for j, temp in enumerate(t):
            for i, pressure in enumerate(p):
                cur.execute('INSERT INTO molecular (ptid,molecule,pressure,temperature,opacity) VALUES(?,?,?,?,?)',
                            (j*16+i+1, g, float(pressure), float(temp), x[i, j, use]))
        db.commit()
        got = cur.execute('SELECT opacity FROM molecular WHERE molecule=? ORDER BY ptid', (g,)).fetchall()
        assert np.array_equal(np.array([r[0] for r in got]).reshape(7,16,-1), x[:,:,use].transpose(1,0,2))
    of.insert_wno_grid(w[use], cur, db)
    of.restruct_continuum('reference/opacities/CIA_DS_aug_2015.dat',
        ['wno','H2H2','H2He','H2H','H2CH4','H2N2'], w[use], str(path), False)
    print('Verified', path.name, 'with', use.sum(), 'native wavelengths')


def prepare(root, extended):
    files = read('reference-files.json')
    for name, meta in files.items():
        checked(root / name, meta, name)
    Path('reference/stellar_grids').mkdir(exist_ok=True)
    for name, info in read('prospect/meta/modes.json').items():
        if extended or name == 'cam.csv':
            checked(root / name, info, 'prospect/meta/'+name)
    manifest = read('sources.json')
    checked(root/'cam.csv', manifest['cam']['tap'], 'thermal/cam.csv')
    checked(root/'star.csv', read('thermal/stellar.json'), 'thermal/star.csv')
    with open('thermal/cam.csv') as handle:
        rows = list(csv.DictReader(handle))
    w, b, s = [[float(row[k]) for row in rows] for k in ('centralwavelng','bandwidth','plntransdeperr1')]
    np.savetxt('cam.dat', np.c_[w,b,np.asarray(s)*1e4], fmt='%.8f', header='um_center um_width ppm_1sigma')
    from thermal.inference import observed
    assert observed().shape == (102,)
    tables = {g: unpack(root, g, manifest[g]) for g in GAS}
    from jac.batch import check
    check()
    for d in ['work/paired','work/mix','work/prospect','cache']:
        Path(d).mkdir(exist_ok=True, parents=True)
    build(Path('work/nonlinear.db'), tables, False)
    if extended:
        np.savez('posterior/extra_H2O.npz', wn=tables['H2O'][2])
        build(Path('work/prospect/extended.db'), tables, True)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[2] not in ('core','all') or not __debug__:
        raise SystemExit('Run with assertions enabled: python prepare.py INPUT_DIR core|all')
    prepare(Path(sys.argv[1]), sys.argv[2]=='all')
