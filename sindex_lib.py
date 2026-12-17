"""Measured S-index: data loading, constrained logistic weight learning, metrics.
Python port of the MATLAB pipeline (SINDEX_COMBO.m / SINDEX_PLOT.m) used for the paper.
"""
import glob, os
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.stats import rankdata

SETS = [('Nagoya', 'train_nlos_nagoya_run*.csv'), ('Tokyo', 'train_nlos_tokyo_run*.csv'),
        ('HK Deep', 'train_nlos_hongkong_run1.csv'), ('HK Harsh', 'train_nlos_hongkong_run2.csv')]
# column: (label, direction (+1 larger = better), log transform)
FDEF = {
    'nsat': ('위성 수', +1, False), 'pdop': ('PDOP', -1, True), 'hdop': ('HDOP', -1, True),
    'pdoph': ('PDOP_high', -1, True), 'pdopc': ('깨끗한 PDOP', -1, True), 'elmn': ('평균 앙각', -1, False),
    'cnmean': ('C/N0 평균', +1, False), 'cnsd': ('C/N0 SD', -1, False), 'dcnsd': ('ΔC/N0 SD', -1, False),
    'rnlos': ('R_NLOS', -1, False), 'dcnlo': ('저앙각 ΔC/N0', +1, False), 'dchi': ('고앙각 ΔC/N0', +1, False),
    'azgap': ('방위각 공백', -1, False), 'rlow': ('저앙각 위성 비율', +1, False),
    'nhigh': ('고앙각 위성 수', +1, False),
    'resrms': ('잔차 RMS', -1, True), 'wres': ('가중 의사거리 잔차', -1, True),
    'wres1': ('가중 잔차(1/sin)', -1, True), 'rresel': ('앙각별 잔차 비', -1, True),
    'pnl': ('NLOS 비율', -1, False), 'ncl': ('깨끗한 위성 수', +1, False), 'hdopc': ('깨끗한 HDOP', -1, True),
    'wresp': ('NLOS 가중 잔차', -1, True), 'shift': ('해 이동량', -1, True),
}

def load(folder):
    frames = []
    for d, (name, pat) in enumerate(SETS):
        for f in sorted(glob.glob(os.path.join(folder, pat))):
            t = pd.read_csv(f)
            t['ds'] = d
            t['env'] = name
            t['runkey'] = name + '/' + t['run'].astype(str)
            frames.append(t)
    T = pd.concat(frames, ignore_index=True)
    T['err'] = pd.to_numeric(T['err'], errors='coerce')  # 'Inf' -> inf
    return T

def gate_mask(T, on=True, margin=0):
    if not on:
        return np.zeros(len(T), bool)
    return ~(T['nsat'].values >= 3 + T['nsys'].values + margin)

def prep(T, cols, use_log=True):
    X = T[cols].to_numpy(float).copy()
    for j, c in enumerate(cols):
        if use_log and FDEF[c][2]:
            nn = np.isnan(X[:, j])
            X[:, j] = np.log(np.maximum(X[:, j], 1e-6))
            X[nn, j] = np.nan
    return X

def lq(x, p):
    x = x[np.isfinite(x)]
    return np.quantile(x, p, method='hazen')

def fit_range(X, lo=0.05, hi=0.95):
    return np.array([[lq(X[:, k], lo), lq(X[:, k], hi)] for k in range(X.shape[1])])

def norm_f(X, rg, sg):
    bad = ~np.isfinite(X)
    F = (X - rg[:, 0]) / np.maximum(rg[:, 1] - rg[:, 0], 1e-12)
    F = np.clip(F, 0, 1)
    neg = np.asarray(sg) < 0
    F[:, neg] = 1 - F[:, neg]
    F[bad] = 0
    return F

def bal_w(y):
    p1 = max(y.mean(), 1e-12); p0 = max(1 - p1, 1e-12)
    return y / (2 * p1) + (1 - y) / (2 * p0)

def sample_w(y, ds, balance=True):
    sw = np.zeros(len(y))
    for d in np.unique(ds):
        m = ds == d
        sw[m] = (bal_w(y[m]) if balance else 1.0) / m.sum()
    return sw

def sigm(z):
    return 1 / (1 + np.exp(-np.clip(z, -50, 50)))

def nnlr(F, y, sw, nonneg=True):
    """min sum sw*BCE(b0 + F b), b >= 0 (intercept free)."""
    sw = sw / sw.sum()
    A = np.hstack([np.ones((len(y), 1)), F])
    def fun(th):
        z = A @ th
        l = np.logaddexp(0, z) - y * z
        return (sw * l).sum(), A.T @ (sw * (sigm(z) - y))
    bnds = [(None, None)] + [((0, None) if nonneg else (None, None))] * F.shape[1]
    r = minimize(fun, np.zeros(A.shape[1]), jac=True, method='L-BFGS-B', bounds=bnds,
                 options={'maxiter': 20000, 'ftol': 1e-15, 'gtol': 1e-10})
    return r.x[1:], r.x[0]

def fit_w(X, y, ds, sg, balance=True, nonneg=True, q=(0.05, 0.95)):
    sw = sample_w(y, ds, balance)
    rg = fit_range(X, *q)
    b, b0 = nnlr(norm_f(X, rg, sg), y, sw, nonneg)
    a = b.sum()
    if abs(a) < 1e-12:
        return np.full(len(b), 1 / len(b)), 0.0, 0.0, rg
    return b / a, a, -b0 / a, rg

def lodo_score(T, cols, thresh=5.0, gate=True, balance=True, nonneg=True, use_log=True, fixed_w=None):
    """Leave-one-dataset-out. Returns score S (0..100), probability P, per-fold weights/a/c."""
    X = prep(T, cols, use_log)
    sg = [FDEF[c][1] for c in cols]
    y = (T['err'].values < thresh).astype(float)
    g = gate_mask(T, gate)
    ds = T['ds'].values
    S = np.full(len(T), np.nan); P = np.full(len(T), np.nan)
    folds = []
    for f in np.unique(ds):
        tr = (ds != f) & ~g; te = ds == f
        w, a, c, rg = fit_w(X[tr], y[tr], ds[tr], sg, balance, nonneg)
        if fixed_w is not None:
            # same normalisation, fixed weights; refit only the logistic link (a, c) on the training folds
            w = np.asarray(fixed_w, float)
            s_tr = norm_f(X[tr], rg, sg) @ w
            b, b0 = nnlr(s_tr[:, None], y[tr], sample_w(y[tr], ds[tr], balance))
            a = b[0]; c = -b0 / a if a > 0 else 0.0
        s = norm_f(X[te], rg, sg) @ w
        S[te] = 100 * s
        P[te] = sigm(a * (s - c))
        folds.append(dict(fold=SETS[f][0], w=w, a=a, c=c, rg=rg))
    S[g] = 0; P[g] = 0
    return S, P, folds

# ---------------- metrics ----------------
def auc(s, y):
    ok = np.isfinite(s); s = s[ok]; y = y[ok]
    n1 = (y == 1).sum(); n0 = (y == 0).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(s)
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

def spear(x, e):
    m = np.isfinite(x) & np.isfinite(e)         # epochs with error > errMax (Inf) are excluded, as in the MATLAB code
    rx = rankdata(x[m]); re = rankdata(e[m])
    return np.corrcoef(rx, re)[0, 1]

def avg_prec(s, y):
    o = np.argsort(-s, kind='mergesort'); y = y[o]; s = s[o]
    tp = np.cumsum(y); k = np.arange(1, len(y) + 1)
    last = np.r_[s[1:] != s[:-1], True]         # handle ties: evaluate at distinct thresholds
    prec = tp[last] / k[last]; rec = tp[last] / y.sum()
    return np.sum(np.diff(np.r_[0, rec]) * prec)

def tpr_at_fpr(s, y, fpr=0.10):
    neg = np.sort(s[y == 0])[::-1]
    k = int(np.floor(fpr * len(neg)))
    thr = neg[k] if k < len(neg) else -np.inf
    return (s[y == 1] > thr).mean()

def cls_metrics(P, y, thr=0.5):
    pred = P >= thr
    tp = (pred & (y == 1)).sum(); fp = (pred & (y == 0)).sum()
    fn = (~pred & (y == 1)).sum(); tn = (~pred & (y == 0)).sum()
    prec = tp / max(tp + fp, 1); rec = tp / max(tp + fn, 1); spec = tn / max(tn + fp, 1)
    f1 = 2 * prec * rec / max(prec + rec, 1e-12)
    return dict(acc=(tp + tn) / len(y), bacc=(rec + spec) / 2, f1=f1, prec=prec, rec=rec, spec=spec)

def brier(P, y):
    return np.mean((P - y) ** 2)

def ece(P, y, nb=10):
    b = np.minimum((P * nb).astype(int), nb - 1); e = 0
    for k in range(nb):
        m = b == k
        if m.any():
            e += m.mean() * abs(P[m].mean() - y[m].mean())
    return e

def all_metrics(S, P, T, thresh=5.0):
    y = (T['err'].values < thresh).astype(float); err = T['err'].values
    out = {}
    for name, _ in SETS:
        m = (T['env'] == name).values
        d = dict(n=int(m.sum()), avail=float(y[m].mean()), auc=auc(S[m], y[m]), ap=avg_prec(S[m], y[m]),
                 rho=spear(S[m], err[m]), tpr10=tpr_at_fpr(S[m], y[m]), brier=brier(P[m], y[m]), ece=ece(P[m], y[m]))
        d.update(cls_metrics(P[m], y[m]))
        out[name] = {k: float(v) for k, v in d.items()}
    return out

def make_boot(T, B=1000, L=60, seed=1):
    """Block bootstrap inside each run (block = L epochs), same resamples for every model (paired)."""
    rng = np.random.default_rng(seed)
    runs = T['runkey'].values; env = T['env'].values
    idx_runs = [np.flatnonzero(runs == r) for r in pd.unique(runs)]
    out = []
    for _ in range(B):
        idx = []
        for ii in idx_runs:
            n = len(ii); nb = int(np.ceil(n / L))
            st = rng.integers(0, max(n - L + 1, 1), nb)
            k = (st[:, None] + np.arange(L)[None, :]).ravel()
            k = k[k < n][:n]
            idx.append(ii[k])
        idx = np.concatenate(idx)
        out.append({name: idx[env[idx] == name] for name, _ in SETS})
    return out

def boot_env_auc(S, y, BI):
    return np.array([[auc(S[b[name]], y[b[name]]) for name, _ in SETS] for b in BI])
