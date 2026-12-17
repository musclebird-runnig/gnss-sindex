"""All experiments of the paper (measured S-index). Usage: python run_experiments.py <csv_folder> <out_folder>"""
import sys, json, os, glob
import numpy as np, pandas as pd
from sindex_lib import *
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression

SRC, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
# satellite tables are distributed as sat_obs.zip (GitHub web upload size); unpack once if the csv files are missing
if not glob.glob(os.path.join(SRC, 'sat_obs_*.csv')) and os.path.exists(os.path.join(SRC, 'sat_obs.zip')):
    import zipfile
    zipfile.ZipFile(os.path.join(SRC, 'sat_obs.zip')).extractall(SRC)
    print('unpacked sat_obs.zip')
T = load(SRC)
ENV = [n for n, _ in SETS]
y5 = (T.err.values < 5).astype(float)
R = {}

# ---------- dataset summary ----------
R['data'] = {e: dict(n=int((T.env == e).sum()), avail=float(y5[(T.env == e).values].mean()),
                     med=float(np.median(T.err[(T.env == e) & np.isfinite(T.err)])),
                     inf=int(np.isinf(T.err[T.env == e]).sum()),
                     nsat=float(T.nsat[T.env == e].mean()), gate=float(gate_mask(T)[(T.env == e).values].mean()))
             for e in ENV}

# ---------- single indicators ----------
single = {}
for c, (lab, sg, lg) in FDEF.items():
    if c not in T.columns: continue
    row = {}
    for e in ENV:
        m = (T.env == e).values
        x = T[c].values[m].astype(float)
        s = sg * x; bad = ~np.isfinite(s); s[bad] = np.nanmin(s[~bad]) - 1
        row[e] = dict(rho=float(spear(x, T.err.values[m])), auc=float(auc(s, y5[m])))
    single[c] = dict(label=lab, sign=sg, env=row)
R['single'] = single

# ---------- main models ----------
BI = make_boot(T, B=1000, L=60, seed=1)
def run(cols, **kw):
    S, P, folds = lodo_score(T, cols, **kw)
    return S, P, folds
models = {
    'proposed': (['wres', 'shift'], {}),
    'prior': (['pdop', 'cnsd', 'elmn'], {}),          # prior S-index [2] indicators (satellite count handled by the gate)
    'prior4': (['nsat', 'pdop', 'cnsd', 'elmn'], {'gate': False}),
    'cn0': (['cnmean'], {}),
    'pdop': (['pdop'], {}),
    'nsat': (['nsat'], {'gate': False}),
}
SC = {}
R['models'] = {}
for k, (cols, kw) in models.items():
    S, P, folds = run(cols, **kw)
    SC[k] = (S, P)
    M = all_metrics(S, P, T)
    eb = boot_env_auc(S, y5, BI)
    R['models'][k] = dict(cols=cols, metrics=M, worst=float(min(M[e]['auc'] for e in ENV)),
                          worst_se=float(eb.min(1).std()), env_se=[float(v) for v in eb.std(0)],
                          folds=[dict(fold=f['fold'], w=[float(v) for v in f['w']], a=float(f['a']), c=float(f['c'])) for f in folds])

# final model on all datasets
X = prep(T, ['wres', 'shift']); g = gate_mask(T)
w, a, c, rg = fit_w(X[~g], y5[~g], T.ds.values[~g], [-1, -1])
R['final'] = dict(w=[float(v) for v in w], a=float(a), c=float(c), rg=np.exp(rg).tolist(), rg_log=rg.tolist())

# ---------- black-box comparison (same LODO, same sample weights) ----------
allc = [c for c in FDEF if c in T.columns]
obs_only = [c for c in allc if c not in ('resrms', 'wres', 'wres1', 'rresel', 'wresp', 'shift')]
def lodo_ml(cols, kind):
    Xa = prep(T, cols); S = np.zeros(len(T))
    for f in range(len(SETS)):
        tr = T.ds.values != f; te = ~tr
        sw = sample_w(y5[tr], T.ds.values[tr]); sw = sw / sw.mean()
        if kind == 'gbdt':
            m = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_depth=4, l2_regularization=1.0, random_state=0)
            m.fit(Xa[tr], y5[tr], sample_weight=sw); S[te] = m.predict_proba(Xa[te])[:, 1]
        else:
            mu = np.nanmean(Xa[tr], 0); sd = np.nanstd(Xa[tr], 0) + 1e-9
            Z = lambda A: np.nan_to_num((A - mu) / sd)
            m = LogisticRegression(C=1.0, max_iter=5000); m.fit(Z(Xa[tr]), y5[tr], sample_weight=sw)
            S[te] = m.predict_proba(Z(Xa[te]))[:, 1]
    return S
for k, cols, kind in [('gbdt_all', allc, 'gbdt'), ('lr_all', allc, 'lr'), ('gbdt_noresid', obs_only, 'gbdt'), ('gbdt_2', ['wres', 'shift'], 'gbdt')]:
    S = lodo_ml(cols, kind); SC[k] = (S * 100, S)
    M = all_metrics(S * 100, S, T); eb = boot_env_auc(S, y5, BI)
    d = eb.min(1) - boot_env_auc(SC['proposed'][0], y5, BI).min(1)
    R['models'][k] = dict(cols=cols, n_feat=len(cols), metrics=M, worst=float(min(M[e]['auc'] for e in ENV)), worst_se=float(eb.min(1).std()),
                          d_vs_prop=float(d.mean()), d_ci=[float(np.quantile(d, .025)), float(np.quantile(d, .975))])

# ---------- ablation ----------
base_eb = boot_env_auc(SC['proposed'][0], y5, BI)
abl = [
    ('full', '제안 (가중 잔차 + 해 이동량)', ['wres', 'shift'], {}),
    ('no_shift', '해 이동량 제거', ['wres'], {}),
    ('no_wres', '가중 잔차 제거', ['shift'], {}),
    ('unweighted', '앙각 가중 제거 (잔차 RMS + 해 이동량)', ['resrms', 'shift'], {}),
    ('equal_w', '가중치 학습 제거 (균등 0.5/0.5)', ['wres', 'shift'], {'fixed_w': [0.5, 0.5]}),
    ('no_balance', '표본 균형 가중 제거', ['wres', 'shift'], {'balance': False}),
    ('no_log', '로그 변환 제거', ['wres', 'shift'], {'use_log': False}),
    ('no_nonneg', '비음 제약 제거', ['wres', 'shift'], {'nonneg': False}),
    ('no_gate', '위성 수 관문 제거', ['wres', 'shift'], {'gate': False}),
    ('add_azgap', '+ 방위각 공백', ['wres', 'shift', 'azgap'], {}),
    ('add_cnsd', '+ C/N0 SD', ['wres', 'shift', 'cnsd'], {}),
    ('add_both', '+ 방위각 공백 + C/N0 SD', ['wres', 'shift', 'azgap', 'cnsd'], {}),
]
R['ablation'] = []
for key, lab, cols, kw in abl:
    S, P, folds = run(cols, **kw); SC['abl_' + key] = (S, P)
    M = all_metrics(S, P, T); eb = boot_env_auc(S, y5, BI)
    d = eb.min(1) - base_eb.min(1); de = eb - base_eb
    R['ablation'].append(dict(key=key, label=lab, cols=cols, auc=[M[e]['auc'] for e in ENV], rho=[M[e]['rho'] for e in ENV],
                              ap=[M[e]['ap'] for e in ENV], brier=[M[e]['brier'] for e in ENV], f1=[M[e]['f1'] for e in ENV],
                              worst=float(min(M[e]['auc'] for e in ENV)), se=float(eb.min(1).std()),
                              d=float(d.mean()), ci=[float(np.quantile(d, .025)), float(np.quantile(d, .975))],
                              d_env=[float(v) for v in de.mean(0)],
                              ci_env=[[float(np.quantile(de[:, j], .025)), float(np.quantile(de[:, j], .975))] for j in range(4)],
                              w=[float(v) for v in np.mean([f['w'] for f in folds], 0)]))

# ---------- threshold sensitivity ----------
R['thresh'] = {}
for th in (3.0, 5.0, 10.0):
    S, P, folds = lodo_score(T, ['wres', 'shift'], thresh=th)
    yt = (T.err.values < th).astype(float)
    Sp, Pp, _ = lodo_score(T, ['pdop', 'cnsd', 'elmn'], thresh=th)
    R['thresh'][str(th)] = dict(avail=[float(yt[(T.env == e).values].mean()) for e in ENV],
                                auc=[float(auc(S[(T.env == e).values], yt[(T.env == e).values])) for e in ENV],
                                auc_prior=[float(auc(Sp[(T.env == e).values], yt[(T.env == e).values])) for e in ENV],
                                w=[float(v) for v in np.mean([f['w'] for f in folds], 0)])

# ---------- grade table (proposed, LODO probabilities) ----------
S, P = SC['proposed']
grades = [('매우 우수', 0.75, 1.01), ('양호', 0.5, 0.75), ('주의', 0.25, 0.5), ('불량', -1, 0.25)]
def grade_tab(mask):
    rows = []
    for nm, lo, hi in grades:
        m = mask & (P >= lo) & (P < hi); e = T.err.values[m]; fin = np.isfinite(e)
        rows.append(dict(grade=nm, n=int(m.sum()), share=float(m.sum() / mask.sum()),
                         avail=float((e < 5).mean()) if m.any() else None, meanP=float(P[m].mean()) if m.any() else None,
                         med=float(np.median(e[fin])) if fin.any() else None,
                         rms=float(np.sqrt(np.mean(e[fin] ** 2))) if fin.any() else None))
    return rows
R['grades'] = {'all': grade_tab(np.ones(len(T), bool))}
for e in ENV: R['grades'][e] = grade_tab((T.env == e).values)
Sp, Pp = SC['prior']
def grade_tab_p(Pq, mask):
    rows = []
    for nm, lo, hi in grades:
        m = mask & (Pq >= lo) & (Pq < hi); e = T.err.values[m]; fin = np.isfinite(e)
        rows.append(dict(grade=nm, n=int(m.sum()), avail=float((e < 5).mean()) if m.any() else None,
                         rms=float(np.sqrt(np.mean(e[fin] ** 2))) if fin.any() else None))
    return rows
R['grades_prior'] = grade_tab_p(Pp, np.ones(len(T), bool))

# ---------- satellite-level NLOS model (stage 1 of the S-index) ----------
sat = []
for d, (name, city, runs) in enumerate([('Nagoya', 'nagoya', None), ('Tokyo', 'tokyo', None), ('HK Deep', 'hongkong', ['run1']), ('HK Harsh', 'hongkong', ['run2'])]):
    for f in sorted(glob.glob(os.path.join(SRC, 'sat_obs_%s_run*.csv' % city))):
        rn = os.path.basename(f).split('_')[-1][:-4]
        if runs and rn not in runs: continue
        s = pd.read_csv(f, usecols=['tow', 'el', 'cnadj', 'dcn', 'vgt', 'intab']); s['ds'] = d; sat.append(s)
sat = pd.concat(sat, ignore_index=True)
v = sat.vgt.values; lab = (sat.intab.values == 1) & np.isfinite(v)
ys = np.full(len(sat), np.nan); ys[lab & (np.abs(v) > 10)] = 1; ys[lab & (np.abs(v) < 3)] = 0
def logit_fit(Xs, yy, sw):
    mu = Xs.mean(0); sd = Xs.std(0, ddof=1); A = np.hstack([np.ones((len(yy), 1)), (Xs - mu) / sd]); sw = sw / sw.sum(); th = np.zeros(A.shape[1])
    for _ in range(100):
        p = sigm(A @ th); gq = A.T @ (sw * (p - yy)); H = A.T @ (A * (sw * p * (1 - p))[:, None]) + 1e-10 * np.eye(A.shape[1])
        st = np.linalg.solve(H, gq); th -= st
        if np.abs(st).max() < 1e-10: break
    return np.r_[th[0] - (th[1:] * mu / sd).sum(), th[1:] / sd]
R['nlos'] = {}
ok = np.isfinite(ys)
for f in range(4):
    tr = ok & (sat.ds.values != f)
    sw = np.zeros(len(sat))
    for d in range(4):
        m = tr & (sat.ds.values == d)
        if m.any(): sw[m] = 1 / m.sum()
    b = logit_fit(sat[['cnadj', 'el']].values[tr], ys[tr], sw[tr])
    b1 = logit_fit(sat[['cnadj']].values[tr], ys[tr], sw[tr])
    te = ok & (sat.ds.values == f)
    p2 = sigm(b[0] + b[1] * sat.cnadj.values[te] + b[2] * sat.el.values[te])
    R['nlos'][ENV[f]] = dict(n=int(te.sum()), nlos=float(ys[te].mean()), beta=[float(x) for x in b],
                             auc_cn=float(auc(-sat.cnadj.values[te], ys[te])), auc_el=float(auc(-sat.el.values[te], ys[te])),
                             auc_model=float(auc(p2, ys[te])))
sw = np.zeros(len(sat))
for d in range(4):
    m = ok & (sat.ds.values == d); sw[m] = 1 / m.sum()
R['nlos']['all_beta'] = [float(x) for x in logit_fit(sat[['cnadj', 'el']].values[ok], ys[ok], sw[ok])]

json.dump(R, open(os.path.join(OUT, 'results.json'), 'w'), ensure_ascii=False, indent=1)
np.savez(os.path.join(OUT, 'scores.npz'), **{k + '_S': v[0] for k, v in SC.items()}, **{k + '_P': v[1] for k, v in SC.items()})
T[['env', 'runkey', 'tow', 'err', 'nsat', 'nsys']].to_pickle(os.path.join(OUT, 'T.pkl'))

# ---------- console summary ----------
f3 = lambda L: ' / '.join('%.3f' % v for v in L)
for k, v in R['models'].items():
    M = v['metrics']
    print('%-13s AUC %s | worst %.3f±%.3f | AP %s | rho %s' % (k, f3([M[e]['auc'] for e in ENV]), v['worst'], v['worst_se'], f3([M[e]['ap'] for e in ENV]), f3([M[e]['rho'] for e in ENV])))
    print('              TPR@10 %s | F1 %s | bAcc %s | Brier %s | ECE %s' % tuple(f3([M[e][q] for e in ENV]) for q in ('tpr10', 'f1', 'bacc', 'brier', 'ece')))
print('final', R['final'])
for a_ in R['ablation']:
    print('%-40s AUC %s worst %.3f  d %+.3f [%+.3f,%+.3f] w %s' % (a_['label'], f3(a_['auc']), a_['worst'], a_['d'], a_['ci'][0], a_['ci'][1], np.round(a_['w'], 2)))
print('thresh', json.dumps(R['thresh']))
print('grades', json.dumps(R['grades']['all'], ensure_ascii=False))
print('grades prior', json.dumps(R['grades_prior'], ensure_ascii=False))
print('nlos', json.dumps(R['nlos']))
print('data', json.dumps(R['data']))
