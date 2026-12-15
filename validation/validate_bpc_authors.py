"""Basis profile curves: iEEGLAB (ieeglab_bpc) against the authors' code.

The authors' code is the Multimodal Neuroimaging Lab's Python translation of
K. J. Miller's MATLAB (github.com/MultimodalNeuroimagingLab/bpc_jupyter,
functions/pyBPCs.py and the notebook bpc_interactive.ipynb). This script runs
its steps, as the notebook does, on the trials iEEGLAB used, from the baseline
and the window on, and compares: the samples, the significance matrix, the
clustering of the sites, the curves, each site's signal-to-noise and its p.
The factorization starts from random numbers: the steps are run with several
seeds, at the notebook's tolerance (1e-5), where the clusters can vary with the
seed, and at a smaller one (1e-7).

Input: a .mat file written by validate_bpc_authors.m (Vpre: trials x time, the
whole epochs, tt, epoch_s, base_s, grp: site of each trial, and iEEGLAB's times,
X, Bm, site_cluster, rs, snr, pS, err).

Usage:
    python -I validate_bpc_authors.py <bpc_jupyter folder> <file.mat> [more .mat]

Needs NumPy, SciPy, pandas and scikit-learn.
"""
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.io import loadmat
from sklearn.decomposition import NMF
from sklearn.metrics import adjusted_rand_score


def authors_bpc(V, grp, seed=0, conv_thresh=1e-5):
    """The notebook's cells 32-38 on V (time x trials) and the site of each trial (its tolerance: 1e-5)."""
    import functions.pyBPCs as pyBPCs
    sites = sorted(set(grp))
    pair_types = pd.DataFrame({'site': sites,
                               'indices': [[k for k, g in enumerate(grp) if g == s] for s in sites]})
    V0 = V / (np.ones((V.shape[0], 1)) * (np.sum(V ** 2, axis=0) ** 0.5))
    P = V0.T @ V
    tmat = pyBPCs.nativeNormalized(pair_types, P)
    t0 = tmat.copy()
    t0[t0 < 0] = 0
    t0_scaled = t0 / np.max(t0)
    cl_dim, num_reruns, score = 10, 20, 100
    rng = np.random.RandomState(seed)
    while score > 1:
        cl_dim -= 1
        if cl_dim == 0:
            break
        best = None
        for _ in range(num_reruns):
            model = NMF(n_components=cl_dim, init='random', solver='mu', tol=conv_thresh, max_iter=10000,
                        random_state=rng.randint(2 ** 31 - 1))
            W = model.fit_transform(t0_scaled)
            if best is None or model.reconstruction_err_ < best[2]:
                best = (W, model.components_, model.reconstruction_err_)
        H = best[1] / np.sqrt(np.sum(best[1] ** 2, axis=1, keepdims=True))
        score = np.sum(np.triu(H @ H.T, 1))
    n = len(sites)
    H0 = np.zeros_like(H)
    for k in range(n):
        q = np.argmax(H[:, k])
        H0[q, k] = H[q, k]
    H0_ = H0 > 1 / (2 * np.sqrt(n))
    cluster = np.zeros(n, dtype=int)
    curves, snr, p = [], np.full(n, np.nan), np.full(n, np.nan)
    for q in range(H0.shape[0]):
        members = np.where(H0_[q])[0]
        if members.size == 0:
            continue
        cluster[members] = q + 1
        inds = [i for m in members for i in pair_types['indices'][m]]
        B = pyBPCs.kpca(V[:, inds])[:, 0]
        if np.mean(B @ V[:, inds]) < 0:
            B = -B
        curves.append((q + 1, B))
        al = B @ V
        ep = V - np.outer(B, al)
        for m in members:
            idx = pair_types['indices'][m]
            x = al[idx] / np.sqrt(np.sum(ep[:, idx] ** 2, axis=0))
            snr[m], p[m] = np.mean(x), stats.ttest_1samp(x, 0).pvalue
    return sites, t0_scaled, cluster, curves, snr, p, score, best[2] ** 2


def compare(path, seeds=range(6)):
    import functions.pyBPCs as pyBPCs
    m = loadmat(path, squeeze_me=True)
    Vpre, tt = np.asarray(m['Vpre'], dtype=float), np.asarray(m['tt'], dtype=float)
    base = np.atleast_1d(m['base_s'])
    if base.size:                                         # the notebook's baseline (limits left out)
        Vpre = Vpre - np.mean(Vpre[:, np.logical_and(tt > base[0], tt < base[1])], 1)[:, None]
    V, span = pyBPCs.bpcVoltage(Vpre, tt, list(m['epoch_s']))
    grp = [str(g) for g in np.atleast_1d(m['grp'])]
    rs = [str(s) for s in np.atleast_1d(m['rs'])]
    X, Bm = np.asarray(m['X'], float), np.asarray(m['Bm'], float).reshape(V.shape[0], -1)
    cl, snr, ps = np.asarray(m['site_cluster'], int), np.asarray(m['snr'], float), np.asarray(m['pS'], float)
    dt = np.max(np.abs(np.atleast_1d(m['times']) / 1000 - tt[span[0]:span[1]]))
    print(f'{path}')
    print(f'  {V.shape[1]} trials, {len(rs)} sites, {V.shape[0]} samples (times differ by at most {dt:.1e} s)')
    for seed, tol in [(s, t) for t in (1e-5, 1e-7) for s in seeds]:   # the notebook's tolerance, then a smaller one
        sites, Xa, cla, curves, snra, pa, score, err = authors_bpc(V, grp, seed, tol)
        order = [sites.index(s) for s in rs]              # the authors' sites in iEEGLAB's order
        Xa, cla, snra, pa = Xa[np.ix_(order, order)], cla[order], snra[order], pa[order]
        match = [int(np.argmax([abs(np.corrcoef(Bm[:, q], B)[0, 1]) for _, B in curves])) for q in range(Bm.shape[1])]
        r = [abs(np.corrcoef(Bm[:, q], curves[k][1])[0, 1]) for q, k in enumerate(match)]
        to = {0: 0, **{q + 1: curves[k][0] for q, k in enumerate(match)}}
        moved = int(np.sum(np.array([to[c] for c in cl]) != cla))
        same = (cl > 0) & (cla > 0)
        print(f'  tolerance {tol:g}, seed {seed}: error {err:.4f} (iEEGLAB {float(m["err"]):.4f}); matrix max |difference| {np.max(np.abs(X - Xa)):.1e}; curves iEEGLAB {Bm.shape[1]}, '
              f'authors {len(curves)} (overlap {score:.2f}), r {min(r):.4f} or more; assigned {np.sum(cl > 0)} and '
              f'{np.sum(cla > 0)}, {moved} site(s) elsewhere (ARI {adjusted_rand_score(cl, cla):.3f}); '
              f'signal-to-noise and p differ by at most {np.max(np.abs(snr - snra)[same]):.1e} and '
              f'{np.max(np.abs(ps - pa)[same]):.1e}')


if __name__ == '__main__':
    sys.path.insert(0, sys.argv[1])
    for f in sys.argv[2:]:
        compare(f)
