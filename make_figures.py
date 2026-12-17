"""Figures of the paper. Usage: python make_figures.py <out_folder>   (needs results.json, scores.npz, T.pkl)"""
import sys, json, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap
from sindex_lib import auc, SETS

OUT = sys.argv[1]
for f in ('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc', '/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc'):
    if os.path.exists(f): fm.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'font.size': 9, 'axes.unicode_minus': False,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#999999',
                     'axes.labelcolor': '#333333', 'xtick.color': '#555555', 'ytick.color': '#555555',
                     'grid.color': '#e3e3e3', 'grid.linewidth': 0.6, 'savefig.dpi': 220, 'savefig.bbox': 'tight'})
BLUE, ORANGE, AQUA, YELLOW, INK, SUB = '#257de0', '#f47230', '#00b894', '#f2a600', '#191919', '#666666'
R = json.load(open(os.path.join(OUT, 'results.json')))
Z = np.load(os.path.join(OUT, 'scores.npz'))
T = pd.read_pickle(os.path.join(OUT, 'T.pkl'))
ENV = [n for n, _ in SETS]; KO = {'Nagoya': '나고야', 'Tokyo': '도쿄', 'HK Deep': 'HK Deep', 'HK Harsh': 'HK Harsh'}
err = T.err.values; y = (err < 5).astype(float)

# ---------- Fig: score vs error (prior vs proposed) ----------
fig, axs = plt.subplots(2, 4, figsize=(11, 5.2), sharex=True, sharey=True)
for r, (key, col, nm) in enumerate([('prior', ORANGE, '기존 지표'), ('proposed', BLUE, '제안 지표')]):
    S = Z[key + '_S']
    for j, e in enumerate(ENV):
        ax = axs[r, j]; m = (T.env == e).values; s = S[m]; er = err[m]; fin = np.isfinite(er)
        ax.scatter(s[fin], np.maximum(er[fin], 0.1), s=4, color=col, alpha=0.22, linewidths=0, rasterized=True)
        edges = np.arange(0, 101, 5); ctr = edges[:-1] + 2.5; md = np.full(len(ctr), np.nan)
        for b in range(len(ctr)):
            ib = (s >= edges[b]) & ((s < edges[b + 1]) | ((b == len(ctr) - 1) & (s <= edges[b + 1])))
            if ib.sum() >= 20: md[b] = np.median(er[ib])
        ax.plot(ctr, np.minimum(md, 300), color=INK, lw=1.6)
        ax.axhline(5, color='#777777', lw=0.8, ls='--')
        ax.set_yscale('log'); ax.set_xlim(0, 100); ax.set_ylim(0.1, 300); ax.grid(True, which='major')
        M = R['models'][key]['metrics'][e]
        ax.set_title('%s  AUC %.3f  ρ %.3f' % (KO[e], M['auc'], M['rho']), fontsize=9, color=INK)
        if r == 1: ax.set_xlabel('점수 S (0~100)')
        if j == 0: ax.set_ylabel('%s\n수평 오차 [m]' % nm)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_scatter.png')); plt.close(fig)

# ---------- Fig: ROC ----------
def roc(s, yy):
    o = np.argsort(-s, kind='mergesort'); yy = yy[o]; s = s[o]
    tp = np.cumsum(yy) / yy.sum(); fp = np.cumsum(1 - yy) / (1 - yy).sum()
    last = np.r_[s[1:] != s[:-1], True]
    return np.r_[0, fp[last]], np.r_[0, tp[last]]
fig, axs = plt.subplots(1, 4, figsize=(11, 3.0), sharey=True)
for j, e in enumerate(ENV):
    ax = axs[j]; m = (T.env == e).values
    for key, col, nm in [('proposed', BLUE, '제안'), ('prior', ORANGE, '기존 지표'), ('gbdt_all', AQUA, 'GBDT(24개)')]:
        fp, tp = roc(Z[key + '_S'][m], y[m])
        ax.plot(fp, tp, color=col, lw=2, label='%s %.3f' % (nm, R['models'][key]['metrics'][e]['auc']))
    ax.plot([0, 1], [0, 1], color='#bbbbbb', lw=0.8, ls=':')
    ax.set_title(KO[e], fontsize=10, color=INK); ax.set_xlabel('거짓 양성률'); ax.grid(True); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.legend(loc='lower right', frameon=False, fontsize=8, title='AUC', title_fontsize=8)
axs[0].set_ylabel('참 양성률')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_roc.png')); plt.close(fig)

# ---------- Fig: single-indicator rho heatmap ----------
order = ['nsat', 'nhigh', 'pdop', 'hdop', 'pdoph', 'pdopc', 'elmn', 'rlow', 'azgap', 'cnmean', 'cnsd', 'dcnsd', 'rnlos', 'dcnlo', 'dchi', 'pnl', 'resrms', 'wres', 'wresp', 'shift']
Mx = np.array([[-R['single'][c]['sign'] * R['single'][c]['env'][e]['rho'] for e in ENV] for c in order])
cm = LinearSegmentedColormap.from_list('div', [ORANGE, '#f0f0f0', BLUE])
fig, ax = plt.subplots(figsize=(5.2, 6.4))
im = ax.imshow(Mx, cmap=cm, vmin=-0.9, vmax=0.9, aspect='auto')
for i in range(Mx.shape[0]):
    for j in range(4):
        ax.text(j, i, '%+.2f' % Mx[i, j], ha='center', va='center', fontsize=8, color='white' if abs(Mx[i, j]) > 0.6 else INK)
ax.set_xticks(range(4)); ax.set_xticklabels([KO[e] for e in ENV]); ax.set_yticks(range(len(order)))
ax.set_yticklabels([R['single'][c]['label'] for c in order])
for sp in ax.spines.values(): sp.set_visible(False)
ax.tick_params(length=0); ax.xaxis.tick_top()
for yl in (1.5, 8.5, 15.5): ax.axhline(yl, color='white', lw=3)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03); cb.outline.set_visible(False); cb.set_label('방향을 맞춘 Spearman ρ (양수 = 예상 방향)')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_single.png')); plt.close(fig)

# ---------- Fig: ablation (delta worst-env AUC with 95% CI) ----------
A = [a for a in R['ablation'] if a['key'] != 'full']; FULLW = [a for a in R['ablation'] if a['key'] == 'full'][0]['worst']
fig, ax = plt.subplots(figsize=(7.2, 3.9))
yy = np.arange(len(A))[::-1]
for a, yv in zip(A, yy):
    sig = a['ci'][1] < 0 or a['ci'][0] > 0
    ax.plot(a['ci'], [yv, yv], color=BLUE, lw=2, solid_capstyle='round')
    dpt = a['worst'] - FULLW
    ax.plot(dpt, yv, 'o', color=BLUE, ms=7, mec='white', mew=1.5)
    ax.text(0.047, yv, '%+.3f' % dpt, va='center', ha='right', fontsize=8.5, color=INK)
ax.axvline(0, color='#777777', lw=0.9)
ax.set_yticks(yy); ax.set_yticklabels([a['label'] for a in A]); ax.set_xlim(-0.08, 0.048)
ax.set_xlabel('제안 모델 대비 가장 나쁜 환경 AUC 변화 (점 = 변화, 선 = 블록 부트스트랩 95 % 구간)')
ax.grid(True, axis='x'); ax.tick_params(axis='y', length=0)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_ablation.png')); plt.close(fig)

# ---------- Fig: reliability + grade availability ----------
P = Z['proposed_P']
fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.5))
ax = axs[0]; cols = [BLUE, ORANGE, AQUA, YELLOW]
for e, col in zip(ENV, cols):
    m = (T.env == e).values; b = np.minimum((P[m] * 5).astype(int), 4); xs, ys = [], []
    for k in range(5):
        q = b == k
        if q.sum() >= 30: xs.append(P[m][q].mean()); ys.append(y[m][q].mean())
    ax.plot(xs, ys, '-o', color=col, lw=2, ms=5, mec='white', mew=1, label=KO[e])
    ax.text(xs[-1] + 0.015, ys[-1], KO[e], color=INK, fontsize=8, va='center')
ax.plot([0, 1], [0, 1], color='#999999', lw=0.9, ls='--'); ax.set_xlim(0, 1.16); ax.set_ylim(0, 1.02); ax.grid(True)
ax.set_xlabel('예측 가용 확률 P'); ax.set_ylabel('실측 가용률 (오차 < 5 m)'); ax.set_title('(a) 신뢰도 곡선 (데이터셋 하나 빼고 학습)', fontsize=9.5, color=INK)
ax = axs[1]; G = R['grades']; names = [g['grade'] for g in G['all']]; wbar = 0.2
for i, (e, col) in enumerate(zip(ENV, cols)):
    v = [g['avail'] if g['avail'] is not None else 0 for g in G[e]]
    ax.bar(np.arange(4) + (i - 1.5) * wbar, v, width=wbar * 0.9, color=col, label=KO[e])
for k, (lo, hi) in enumerate([(0.75, 1), (0.5, 0.75), (0.25, 0.5), (0, 0.25)]):
    ax.fill_between([k - 0.45, k + 0.45], lo, hi, color='#000000', alpha=0.06, lw=0)
ax.set_xticks(range(4)); ax.set_xticklabels(['%s\n(P %s)' % (n, r) for n, r in zip(names, ['≥ 0.75', '0.5~0.75', '0.25~0.5', '< 0.25'])])
ax.set_ylim(0, 1.02); ax.grid(True, axis='y'); ax.set_ylabel('실측 가용률'); ax.legend(frameon=False, fontsize=8, ncol=2)
ax.set_title('(b) 등급별 실측 가용률 (회색 띠 = 등급의 예상 구간)', fontsize=9.5, color=INK)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_calib.png')); plt.close(fig)

# ---------- Fig: framework ----------
fig, ax = plt.subplots(figsize=(10, 4.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 44); ax.axis('off')
def box(x, yb, w, h, t, sub=None, fc='#ffffff', ec='#8a8a8a', bold=False):
    ax.add_patch(FancyBboxPatch((x, yb), w, h, boxstyle='round,pad=0.25,rounding_size=1.2', fc=fc, ec=ec, lw=1.1))
    ax.text(x + w / 2, yb + h / 2 + ((2.3 if '\n' in sub else 1.5) if sub else 0), t, ha='center', va='center', fontsize=9.5, color=INK, weight='bold' if bold else 'normal')
    if sub: ax.text(x + w / 2, yb + h / 2 - (2.6 if '\n' in sub else 2.1), sub, ha='center', va='center', fontsize=7.6, color=SUB, linespacing=1.25)
def arr(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=11, lw=1.1, color='#555555'))
ax.text(1, 41, '1단계 · 주행 전 (사전 예측)', fontsize=10, weight='bold', color=BLUE)
ax.text(1, 18.5, '2단계 · 주행 중 (실측)', fontsize=10, weight='bold', color=ORANGE)
box(1, 29, 17, 9, '알마낙 + 3D 도시 모델', '스카이 마스크, 가시 위성')
box(23, 29, 17, 9, '예측 지표 4개', '위성 수, PDOP,\nC/N$_0$ SD, 평균 앙각')
box(45, 29, 17, 9, '가중치 학습', '제약 로지스틱 회귀')
box(67, 29, 17, 9, '사전 가용성 지도', '격자별 예상 가용률', fc='#e8f1fc', ec=BLUE, bold=True)
box(1, 6.5, 17, 9, 'GNSS 수신 · 단독측위', '잔차, 앙각, 방위각, C/N$_0$')
box(23, 6.5, 17, 9, '위성별 NLOS 확률', r'$p=\sigma(\beta_0+\beta_1 C+\beta_2 E)$')
box(45, 6.5, 17, 9, '에폭 지표 2개', '가중 의사거리 잔차,\n해 이동량')
box(67, 6.5, 17, 9, '실측 S-index', '에폭별 가용 확률 P', fc='#fdeee6', ec=ORANGE, bold=True)
for x in (18.3, 40.3, 62.3):
    arr(x, 33.5, x + 4.4, 33.5); arr(x, 11, x + 4.4, 11)
box(88.5, 16, 10.5, 12, '결합 판단', '경로 회피,\n융합 가중치', fc='#f3f3f3')
arr(84.3, 31, 91, 27.9); arr(84.3, 13.5, 91, 16.1)
ax.text(45, 1.5, '실측 수평 오차(5 m 기준)는 두 단계 모두 가중치 학습의 정답 라벨로만 사용', fontsize=8, color=SUB, ha='center')
fig.savefig(os.path.join(OUT, 'fig_framework.png')); plt.close(fig)
print('done')
