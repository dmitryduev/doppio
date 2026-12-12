#!/usr/bin/env python2
"""Oracle for doppio-fringe: frifit, the fringe fitter of the 2016 Mars Express paper, run as it was.

Source: frifit, commit 622de0c "Update 14.08.2015" of its original repository (the last state before
Duev et al. 2016, A&A 593, A34), checked out under .reference/frifit; the two pypride modules it
imports (vex, and optimalFit of vintlib with the regressions of classes.py) under
.reference/frifit-shim, cut from pypride e5b0659. tools/oracle/fringe_frifit_env.sh builds both and
the Python 2.7 environment of 2015 (numpy 1.9.3, scipy 0.16.0, scikit-learn 0.16.1, astropy 1.0.4).

Input: correlated GR035 visibilities as frifit read them, the pickled .npy files of
.notes/downloads/frifit-gr035-debug/{noion,yesion} (T6Zc, sub-band 5, one-second spectra of 256
channels; the folder names say whether the correlator model had an ionosphere). frifit wrote its own
.delay.txt / .phase.txt there on 2015-06-08.

Check printed by this script: rerunning the 2015 code reproduces every delay and every kept epoch of
those 2015-06-08 files exactly; the phases differ (the unwrapping settings of that run are not
recorded), so the fixtures pin the code of 2015-08-14, not that run.

Writes, under crates/doppio-fringe/tests/:
  data/gr035/<file>/{time,weight,data}.npy   plain arrays of two small inputs (J1222+0413, CAL5)
  fixtures/frifit_fringe.json                per scan: delays, phases, SNR; flags; unwrapped phase
  fixtures/frifit_kalman.json                wrapped Kalman filter and the Chebyshev cross-validation
  fixtures/frifit_solve.json                 image, zoomed image, ambiguity search, Gaussian fit

Run: tools/oracle/fringe_frifit_env.sh python -E -s tools/oracle/fringe_frifit.py
"""
import copy
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, '.reference', 'frifit-shim'), os.path.join(ROOT, '.reference', 'frifit')]

import matplotlib
matplotlib.use('Agg')
import numpy as np

import frilib  # noqa: E402  (frifit 2015)


def _solve_functions():
    """gaussian, moments, fitgaussian (solve.py:55-85) and image, image_max, ambi (solve.py:2101-2183).

    solve.py cannot be imported: at module level it runs the GR035 solution of 2015 on files that are
    gone, and it needs pypride's Fortran library. The functions are executed from its text as they are.
    """
    lines = open(os.path.join(ROOT, '.reference', 'frifit', 'solve.py')).read().split('\n')
    path = os.path.join(ROOT, '.reference', 'frifit-shim', 'frisolve_2015.py')
    with open(path, 'w') as f:  # a real module, so that numba sees its globals
        f.write('# solve.py:55-85 and solve.py:2101-2183 of frifit 622de0c, verbatim\n')
        f.write('import itertools\nimport numpy as np\nfrom numba import jit\nfrom scipy import optimize\n\n')
        f.write('\n'.join(lines[54:85] + [''] + lines[2100:2183]) + '\n')
    import frisolve_2015
    # numba 0.26 refuses some of the calls below ("cannot compute fingerprint of empty list"); the
    # Python functions under @jit are what it compiles, so they are called directly
    for name in ('image', 'image_max', 'ambi'):
        setattr(frisolve_2015, name, getattr(frisolve_2015, name).py_func)
    return frisolve_2015


frisolve = _solve_functions()

DATA = os.path.join(ROOT, '.notes', 'downloads', 'frifit-gr035-debug')
VEX = os.path.join(ROOT, 'crates', 'doppio-io', 'tests', 'data', 'GR035.vix')
OUT = os.path.join(ROOT, 'crates', 'doppio-fringe', 'tests')
BW = 16e6
F0 = 8412e6
N_AV = 20
# the arguments of frifipy.run_frifi_baseline (frifipy.py:101), which wrote the 2015 files
RUN = dict(padd=1, n_av=N_AV, w_cut=0.1, threshold=5e6, filtLines=False, customMask=None,
           compSpec=False, ncut=256, nlpass=32, findMaxAlgo='continuum')
SIGMA_X, SIGMA_V = 15, 1e-3  # frifipy.frifi: phaseUnwrapKalman(sigma_x=15, sigma_v=1e-3)


def fl(a):
    return [float(x) for x in np.asarray(a).ravel()]


def read_txt(path):
    rows = [l.split() for l in open(path) if not l.startswith('#')]
    return [r[0] for r in rows], [float(r[1]) for r in rows]


def load_raw(folder, name):
    return np.load(os.path.join(DATA, folder, name + '.npy')).item()


def run_one(folder, name):
    """frifipy.frifi, step by step, keeping what the steps compute."""
    ff = frilib.FringeFit(f_0=F0, BW=BW, dataFile=name + '.npy', dataDir=os.path.join(DATA, folder),
                          vexFile=VEX, verbose=False)
    scans = []
    for scan in ff.scans:
        d = ff.data[scan]
        csp, ti, wi = d['data'][:, :, 0], d['time'], d['weight'][:, 0]
        rec = dict(scan=str(scan), n_raw=int(len(ti)))
        try:
            fri = frilib.Fringe(csp, ti, wi, F0, BW, padd=1, w_cut=RUN['w_cut'], verbose=False,
                                findMaxAlgo=RUN['findMaxAlgo'])
            fri.specav(nav=N_AV)
            d1 = fri.getFringeDelay()
            fri.rotateSpec(d1[:, 1])
            ph, _ = fri.getPhaseCentLag(d1[:, 2])
            d2 = fri.getFringeDelay()
            rec.update(t=fl(fri.t), delay1_ns=fl(d1[:, 0]), delay1_lag=fl(d1[:, 1]), snr1=fl(d1[:, 2]),
                       delay2_ns=fl(d2[:, 0]), delay2_lag=fl(d2[:, 1]), snr2=fl(d2[:, 2]),
                       phase=fl(ph), tint=float(fri.tint))
        except Exception as err:  # frifit skips such a scan and goes on
            rec['skipped'] = str(err)
        scans.append(rec)
    ff.run(pols=[0], scans='all', plot=False, **RUN)
    kept = [s for s in ff.scans if ff.fripied[s][0]['t'] is not None]
    # the same numbers through run(): fringing() is what the fixtures above repeat
    for key, rec in zip(ff.scans, scans):
        if 't' in rec:
            got = ff.fripied[key][0]
            assert np.array_equal(got['t'], rec['t']), rec['scan']
            assert np.array_equal(got['phase'], rec['phase']), rec['scan']
    before = copy.deepcopy(ff.fripied)
    # flagging, with the classifier's numbers
    t_sec = np.hstack([before[s][0]['t'] for s in kept])
    delay = np.hstack([before[s][0]['delay'] for s in kept])
    ff.flagging(pols=[0], iterations=1)
    keep = np.hstack([np.in1d(before[s][0]['t'], ff.fripied[s][0]['t']) for s in kept])
    from sklearn import svm
    from scipy import stats
    x = (t_sec - t_sec[0]) * 86400.0
    x /= max(x)
    y = delay / max(abs(delay))
    clf = svm.OneClassSVM(nu=0.5, kernel='rbf', gamma=300)
    clf.fit(np.c_[x, y])
    dec = clf.decision_function(np.c_[x, y]).ravel()
    thr = stats.scoreatpercentile(dec, 10)
    assert np.array_equal(dec >= thr, keep)
    # wrapped Kalman filter over the kept points
    t_k = np.hstack([ff.fripied[s][0]['t'] for s in kept])
    ph_k = np.hstack([ff.fripied[s][0]['phase'] for s in kept])
    ff.phaseUnwrapKalman(pols=[0], sigma_x=SIGMA_X, sigma_v=SIGMA_V)
    ph_out = np.hstack([ff.fripied[s][0]['phase'] for s in kept])
    d_out = np.hstack([ff.fripied[s][0]['delay'] for s in kept])
    return dict(file=name, folder=folder, scans=scans, flag_x=fl(x), flag_y=fl(y), flag_decision=fl(dec),
                flag_threshold=float(thr), keep=[bool(k) for k in keep], kalman_t_mjd=fl(t_k),
                kalman_phase_in=fl(ph_k), phase_out=fl(ph_out), delay_out=fl(d_out),
                tint_out=float(ff.fripied[kept[0]][0]['tint']))


def write_plain(folder, name):
    d = load_raw(folder, name)
    dst = os.path.join(OUT, 'data', 'gr035', folder, name)
    if not os.path.isdir(dst):
        os.makedirs(dst)
    np.save(os.path.join(dst, 'time.npy'), np.ascontiguousarray(d['time'], dtype='<f8'))
    np.save(os.path.join(dst, 'weight.npy'), np.ascontiguousarray(d['weight'][:, 0], dtype='<f4'))
    np.save(os.path.join(dst, 'data.npy'), np.ascontiguousarray(d['data'][:, :, 0], dtype='<c8'))


def kalman_cases(runs):
    """filt() on the phases of two files, and optimalFit alone on fixed series."""
    from vintlib import optimalFit
    cases = []
    for r in runs:
        t = np.array(r['kalman_t_mjd'])
        tic = (t - t[0]) * 86400.0  # Time(...).datetime differences; equal to 1e-6 s here
        tic = tic / max(tic)
        z = np.exp(1j * np.array(r['kalman_phase_in']))
        y_hat, C = frilib.FringeFit.filt(tic, z, sigma_x=SIGMA_X, sigma_v=SIGMA_V, v_0=0.0,
                                         backpropagate=True, iterations=2)
        cases.append(dict(file=r['file'], folder=r['folder'], tic=fl(tic), phase=fl(np.angle(z)),
                          sigma_x=SIGMA_X, sigma_v=SIGMA_V, phase_hat=fl(y_hat[0, :]),
                          velocity_hat=fl(y_hat[1, :])))
    fits = []
    rng = np.random.RandomState(20151214)
    for n, deg_true in [(40, 1), (63, 3), (85, 2), (120, 4)]:
        x = np.sort(rng.uniform(0, 1, n))
        y = np.polynomial.chebyshev.chebval(x, rng.normal(0, 1, deg_true + 1)) + rng.normal(0, 0.05, n)
        for lo, hi in [(0, 4), (0, 2)]:
            m = optimalFit(x, y, min_order=lo, max_order=hi, fit_type='cheb')
            fits.append(dict(x=fl(x), y=fl(y), min_order=lo, max_order=hi,
                             best_deg=int(m.best_params_['deg']), predict=fl(m.predict(x)),
                             predict_x0=float(np.squeeze(m.predict(x[0])))))
    return dict(cases=cases, optimal_fit=fits)


def solve_cases():
    rng = np.random.RandomState(20160729)
    C = 2.99792458e8
    lam = C / (8412e6 + 8e6)
    mas = (1e-3 / 3600) * np.pi / 180
    out = dict(image=[], image_max=[], ambi=[], gauss=[])
    for nb in [2, 3, 4]:
        J = rng.uniform(-8e6, 8e6, (nb, 2)) / lam
        truth = rng.uniform(-3, 3, 2) * mas
        phi = -(2 * np.pi * J.dot(truth)) + rng.normal(0, 0.1, nb)
        phi = np.angle(np.exp(1j * phi)).reshape(nb, 1)
        w = list(rng.uniform(0.3, 1.0, nb))
        n, step = 40, 0.25 * mas
        I = frisolve.image(n, J, phi, w, step)
        out['image'].append(dict(n=n, J=J.tolist(), phi=fl(phi), w=w, grid_step=step, I=I.tolist()))
        # the maximum away from the edges: image_max indexes outside the grid otherwise (numpy wraps
        # negative indices and returns an empty slice)
        inner = I[3:-3, 3:-3]
        mi, mj = np.array(np.unravel_index(inner.argmax(), inner.shape)) + 3
        Iz = frisolve.image_max(int(mi), int(mj), n, J, phi, w, step, 4, 10)
        out['image_max'].append(dict(mi=int(mi), mj=int(mj), n=n, J=J.tolist(), phi=fl(phi), w=w,
                                     grid_step=step, zoom_factor=4, n_out=10, I=Iz.tolist()))
        W = np.diag(w)
        for N_max, ad in [(1, n * step / 2), (2, None), (1, 0.5 * mas)]:
            got = frisolve.ambi(J, W, phi, N_max, ad_max=ad)
            out['ambi'].append(dict(J=J.tolist(), w=w, phi=fl(phi), N_max=N_max, ad_max=ad, phi_out=fl(got)))
    for k in range(3):
        n = 20
        yy, xx = np.indices((n, n))
        p = [rng.uniform(1, 3), rng.uniform(7, 13), rng.uniform(7, 13), rng.uniform(1.5, 4), rng.uniform(1.5, 4)]
        data = frisolve.gaussian(*p)(yy, xx) + rng.normal(0, 0.01, (n, n))
        out['gauss'].append(dict(data=data.tolist(), moments=fl(frisolve.moments(data)),
                                 params=fl(frisolve.fitgaussian(data))))
    return out


def main():
    runs = []
    for folder in ['noion', 'yesion']:
        for name in ['T6Zc.J1222+0413.sub5', 'T6Zc.CAL5.sub5', 'T6Zc.J1232-0224.sub5', 'T6Zc.MEX.sub5']:
            r = run_one(folder, name)
            # CHECK against the files frifit wrote on 2015-06-08
            tt, dd = read_txt(os.path.join(DATA, folder, name + '.delay.txt'))
            _, pp = read_txt(os.path.join(DATA, folder, name + '.phase.txt'))
            d_now = np.round(np.array(r['delay_out']), 3)
            ok_d = len(dd) == len(d_now) and np.array_equal(d_now, np.array(dd))
            p_dev = np.max(np.abs(np.round(np.array(r['phase_out']), 6) - np.array(pp))) if len(pp) == len(d_now) else np.nan
            print('%-6s %-24s %3d points  delays as in 2015: %s  phases: max |diff| %.3f rad'
                  % (folder, name, len(dd), 'yes' if ok_d else 'NO', p_dev))
            r['frifit_2015_06_08'] = dict(epochs=tt, delay_ns=dd, phase=pp)
            runs.append(r)
    for name in ['T6Zc.J1222+0413.sub5', 'T6Zc.CAL5.sub5']:
        write_plain('noion', name)
    fx = os.path.join(OUT, 'fixtures')
    if not os.path.isdir(fx):
        os.makedirs(fx)
    meta = dict(source='frifit 622de0c (2015-08-14) under Python %s, numpy %s' % (sys.version.split()[0], np.__version__),
                generator='tools/oracle/fringe_frifit.py', bw_hz=BW, n_av=N_AV, run=RUN,
                vex='crates/doppio-io/tests/data/GR035.vix')
    with open(os.path.join(fx, 'frifit_fringe.json'), 'w') as f:
        json.dump(dict(meta=meta, runs=runs), f)
    with open(os.path.join(fx, 'frifit_kalman.json'), 'w') as f:
        json.dump(dict(meta=meta, **kalman_cases([r for r in runs if r['folder'] == 'noion' and len(r['phase_out']) > 20])), f)
    with open(os.path.join(fx, 'frifit_solve.json'), 'w') as f:
        json.dump(dict(meta=meta, **solve_cases()), f)


if __name__ == '__main__':
    main()
