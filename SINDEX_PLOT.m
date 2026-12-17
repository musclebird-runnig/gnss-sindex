function SINDEX_PLOT
%SINDEX_PLOT  이전 S-index (분홍) vs 제안 S-index (파랑) : 점수 vs GT 대비 수평 오차
%
%  열 = 환경 (나고야 · 도쿄 · HK Deep · HK Harsh),  행 = 위 이전 / 아래 제안
%  패널 제목 = 환경 이름 · AUC (오차 < THRESH) · ρ (Spearman, 점수 vs 오차)
%
%  제안 (NEW) : 위성 수 관문 + 가중 의사거리 잔차 + 해 이동량, 데이터셋 하나 빼고 학습 (외부 검증)
%  이전 (OLD) : 지난 세미나 S-index = 가중 잔차 + ΔC/N0 SD + 위성 수
%     OLD_MODE = 'fixed'   : 지난 세미나 가중치 그대로 (OLD_W), 정규화 구간은 나고야 데이터로 (지난번 학습 데이터)
%                            → 나고야 패널은 학습에 쓴 데이터라 낙관적
%     OLD_MODE = 'retrain' : 같은 지표를 제안과 똑같이 데이터셋 하나 빼고 다시 학습 (공정 비교)
%
%  입력 : train_nlos_<city>_run*.csv  (SINDEX_NLOS 결과)
%  실행 :  >> SINDEX_PLOT      (csv 들이 있는 폴더에서)
% =========================================================================

%% ===================== [설정] =========================================
SETS = {'나고야',   'train_nlos_nagoya_run*.csv',   {}
        '도쿄',     'train_nlos_tokyo_run*.csv',    {}
        'HK Deep',  'train_nlos_hongkong_run1.csv', {}
        'HK Harsh', 'train_nlos_hongkong_run2.csv', {}};
NEW_COLS  = {'wres', 'shift'};             % 제안 S-index 지표
OLD_COLS  = {'wres', 'dcnsd', 'nsat'};     % 지난 세미나 지표 (잔차가 가중 없는 RMS 였다면 'wres' → 'resrms')
OLD_W     = [0.751, 0.138, 0.112];         % 지난 세미나 가중치 (OLD_COLS 순서)
OLD_MODE  = 'fixed';    % 'fixed' (지난 가중치 그대로) / 'retrain' (같은 지표로 다시 학습)
OLD_FIT   = '나고야';   % 'fixed' 일 때 정규화 구간을 잡을 데이터셋 (지난번 학습 데이터)
THRESH    = 5.0;        % [m] 가용 기준 (점선, AUC)
BIN       = 5;          % 점수 구간 폭 (중앙값 선)
MINN      = 20;         % 구간에 에폭이 이보다 적으면 중앙값 생략
YLIM      = [0.1 300];  % [m] 세로축 범위
NSAT_GATE = true;       % 위성 수 < 3 + 위성군 수 + GATE_MARGIN → 0점 (제안에만 적용)
GATE_MARGIN = 0;
GATE_K0   = 4;
C_OLD     = [0.91 0.45 0.62];   % 분홍
C_NEW     = [0.36 0.56 0.86];   % 파랑
FS_TITLE  = 14;  FS_AX = 12;     % 글씨 크기
SAVE_FIG  = false;      % true = sindex_plot_compare.png 저장

%  지표 정의 : 열 | 표시명 | 방향(+1 클수록 좋음) | log
FDEF = {'nsat'   '위성 수'          +1  false
        'pdop'   'PDOP'             -1  true
        'hdop'   'HDOP'             -1  true
        'pdoph'  'PDOP_high'        -1  true
        'pdopc'  '깨끗한 PDOP'      -1  true
        'elmn'   '평균 앙각'        -1  false
        'cnmean' 'C/N0 평균'        +1  false
        'cnsd'   'C/N0 SD'          -1  false
        'dcnsd'  'ΔC/N0 SD'         -1  false
        'rnlos'  'R_NLOS'           -1  false
        'dcnlo'  '저앙각 ΔC/N0'     +1  false
        'dchi'   '고앙각 ΔC/N0'     +1  false
        'azgap'  '방위각 공백'      -1  false
        'rlow'   '저앙각 위성 비율' +1  false
        'resrms' '잔차 RMS'         -1  true
        'wres'   '가중 의사거리 잔차' -1 true
        'pnl'    'NLOS 비율'        -1  false
        'hdopc'  '깨끗한 HDOP'      -1  true
        'wresp'  'NLOS 가중 잔차'   -1  true
        'shift'  '해 이동량'        -1  true};

%% ---------- 데이터 ----------
ALL = unique([NEW_COLS, OLD_COLS], 'stable');
[okc, id] = ismember(ALL, FDEF(:,1));
if ~all(okc), error('FDEF 에 없는 지표 : %s', strjoin(ALL(~okc), ', ')); end
sgA = cell2mat(FDEF(id,3)).';  lgA = cell2mat(FDEF(id,4)).';  labA = FDEF(id,2).';
nD  = size(SETS, 1);
G   = struct('X', [], 'y', [], 'err', [], 'g', [], 'ds', [], 'env', []);
ENVN = {};
for d = 1:nD
    T = loadTab(SETS{d,2});
    ms = setdiff(ALL, T.Properties.VariableNames);
    if ~isempty(ms), error('%s : 열 없음 (%s)', SETS{d,2}, strjoin(ms, ', ')); end
    rn = string(T.run);
    ev = repmat(string(SETS{d,1}), height(T), 1);
    mp = SETS{d,3};
    for k = 1:size(mp, 1), ev(rn == mp{k,1}) = mp{k,2}; end
    eid = zeros(height(T), 1);
    ue  = unique(ev, 'stable');
    for k = 1:numel(ue)
        j = find(strcmp(ENVN, ue(k)), 1);
        if isempty(j), ENVN{end+1} = char(ue(k)); j = numel(ENVN); end %#ok<AGROW>
        eid(ev == ue(k)) = j;
    end
    G.X   = [G.X;   prepX(T, ALL, lgA)];
    G.y   = [G.y;   double(T.err < THRESH)];
    G.err = [G.err; T.err];
    G.g   = [G.g;   gateMask(T, NSAT_GATE, GATE_MARGIN, GATE_K0)];
    G.ds  = [G.ds;  d*ones(height(T), 1)];
    G.env = [G.env; eid];
end
G.g = logical(G.g);
nE  = numel(ENVN);
iN  = cellfun(@(c) find(strcmp(ALL, c)), NEW_COLS);
iO  = cellfun(@(c) find(strcmp(ALL, c)), OLD_COLS);

%% ---------- 점수 ----------
hr = repmat('-', 1, 84);
% 제안 : 데이터셋 하나 빼고 학습
sNew = nan(size(G.y));
fprintf('%s\n 제안 S-index : 위성 수 관문 + %s   (데이터셋 하나 빼고 학습)\n%s\n', hr, strjoin(labA(iN), ' + '), hr);
for f = 1:nD
    tr = G.ds ~= f & ~G.g;  te = G.ds == f;
    [w, a, c, rg] = fitW(G.X(tr, iN), G.y(tr), G.ds(tr), sgA(iN));
    sNew(te) = 100 * normF(G.X(te, iN), rg, sgA(iN)) * w(:);
    fprintf('   %s', pw([SETS{f,1} ' 뺌'], 16));  fprintf(' %8.3f', w);  fprintf('   a = %.2f, c = %.3f\n', a, c);
end
sNew(G.g) = 0;
% 이전
sOld = nan(size(G.y));
if strcmp(OLD_MODE, 'fixed')
    fd = find(strcmp(SETS(:,1), OLD_FIT));
    if isempty(fd), error('OLD_FIT 데이터셋이 SETS 에 없습니다 : %s', OLD_FIT); end
    rg = fitRange(G.X(G.ds == fd, iO));
    sOld = 100 * normF(G.X(:, iO), rg, sgA(iO)) * OLD_W(:);
    fprintf('\n 이전 S-index : %s   (지난 세미나 가중치 %s, 정규화 = %s)\n', strjoin(labA(iO), ' + '), mat2str(OLD_W), OLD_FIT);
else
    fprintf('\n 이전 S-index : %s   (같은 방식으로 다시 학습)\n', strjoin(labA(iO), ' + '));
    for f = 1:nD
        tr = G.ds ~= f;  te = G.ds == f;
        [w, a, c, rg] = fitW(G.X(tr, iO), G.y(tr), G.ds(tr), sgA(iO));
        sOld(te) = 100 * normF(G.X(te, iO), rg, sgA(iO)) * w(:);
        fprintf('   %s', pw([SETS{f,1} ' 뺌'], 16));  fprintf(' %8.3f', w);  fprintf('   a = %.2f, c = %.3f\n', a, c);
    end
end

RH = nan(2, nE);  AU = nan(2, nE);
fprintf('\n   %s %16s %16s\n', pw('환경', 10), '이전 AUC / ρ', '제안 AUC / ρ');
for e = 1:nE
    m = G.env == e;
    RH(1,e) = spear(sOld(m), G.err(m));  AU(1,e) = auc(sOld(m), G.y(m));
    RH(2,e) = spear(sNew(m), G.err(m));  AU(2,e) = auc(sNew(m), G.y(m));
    fprintf('   %s   %.3f / %+.3f    %.3f / %+.3f\n', pw(ENVN{e}, 10), AU(1,e), RH(1,e), AU(2,e), RH(2,e));
end

%% ---------- 그림 ----------
fg = figure('Name', '이전 vs 제안 S-index', 'Color', 'w', 'Position', [30 80 1900 820]);
edges = 0:BIN:100;  ctr = edges(1:end-1) + BIN/2;
SC = {sOld, sNew};  CC = {C_OLD, C_NEW};
RLAB = {'\bf 이전 S-index', '\bf 제안 S-index'};
for e = 1:nE
    for k = 1:2
        ax = subplot(2, nE, (k-1)*nE + e, 'Parent', fg);
        m  = G.env == e;
        s  = SC{k}(m);  er = G.err(m);
        fin = isfinite(er);
        scatter(ax, s(fin), max(er(fin), YLIM(1)), 7, CC{k}, 'filled', ...
                'MarkerFaceAlpha', 0.25, 'MarkerEdgeColor', 'none');
        hold(ax, 'on');
        if any(~fin)
            plot(ax, s(~fin), 0.85*YLIM(2)*ones(nnz(~fin), 1), '^', 'MarkerSize', 3, ...
                 'Color', [0.45 0.45 0.45], 'MarkerFaceColor', [0.45 0.45 0.45]);
        end
        md = nan(size(ctr));
        for b = 1:numel(ctr)
            ib = s >= edges(b) & (s < edges(b+1) | (b == numel(ctr) & s <= edges(b+1)));
            if nnz(ib) >= MINN, md(b) = median(er(ib)); end
        end
        md(md > YLIM(2)) = YLIM(2);
        plot(ax, ctr, md, 'k-', 'LineWidth', 1.8);
        plot(ax, [0 100], [THRESH THRESH], '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.8);
        set(ax, 'YScale', 'log', 'Box', 'on', 'FontSize', FS_AX);
        axis(ax, [0 100 YLIM]);
        grid(ax, 'on');  ax.YMinorGrid = 'on';  ax.XMinorGrid = 'off';
        xlabel(ax, 'S-index 점수', 'FontSize', FS_AX);
        if e == 1                                   % 첫 열 : 행 이름 + 축 이름
            ylabel(ax, {RLAB{k}, 'GT 대비 수평 오차 [m]'}, 'FontSize', FS_AX);
        else
            ylabel(ax, 'GT 대비 수평 오차 [m]', 'FontSize', FS_AX);
        end
        title(ax, sprintf('%s    AUC = %.3f    ρ = %.3f', ENVN{e}, AU(k,e), RH(k,e)), ...
              'FontSize', FS_TITLE, 'FontWeight', 'normal', 'Interpreter', 'none');
    end
end
if SAVE_FIG
    exportgraphics(fg, 'sindex_plot_compare.png', 'Resolution', 200);
    fprintf('\n 저장 : sindex_plot_compare.png\n');
end
end

%% =====================================================================
function [w, a, c, rg] = fitW(X, y, ds, sg)
%FITW  데이터셋마다 무게 합 1 + 가용/불가용 균형 → 계수 ≥ 0 로지스틱 회귀 → w (합 1), a, c
sw = zeros(size(y));
for d = unique(ds).'
    m = ds == d;  sw(m) = balW(y(m)) / nnz(m);
end
rg = fitRange(X);
[b, b0] = nnlr(normF(X, rg, sg), y, sw, 0, [], 1e-7);
a = sum(b);  w = b.' / max(a, eps);  c = -b0 / max(a, eps);
end

function g = gateMask(T, on, margin, k0)
n = height(T);
if ~on, g = false(n, 1); return; end
if ismember('nsys', T.Properties.VariableNames), k = 3 + T.nsys + margin;
else, k = (k0 + margin) * ones(n, 1); end
g = ~(T.nsat >= k);
end

function [b, b0, ok] = nnlr(F, y, sw, lam, init, tol)
%NNLR  min Σ sw·BCE(β0 + Fβ)/Σ sw + lam·Σβ,  β ≥ 0  (FISTA + 적응 재시작)
if nargin < 6 || isempty(tol), tol = 1e-7; end
MAXIT = 30000;
[n, k] = size(F);
sw = sw(:) / sum(sw);  y = y(:);
A  = [ones(n,1), F];
Lc = 0.25 * max(eig(A' * (A .* sw)));
t  = 1 / max(Lc, eps);
if nargin < 5 || isempty(init), th = zeros(k+1, 1); else, th = init(:); end
th(2:end) = max(th(2:end), 0);
z = th;  q = 1;  ok = false;
for it = 1:MAXIT
    g   = A' * (sw .* (sigm(A*z) - y));
    thN = z - t*g;
    thN(2:end) = max(thN(2:end) - t*lam, 0);
    gm  = max(abs(z - thN)) / t;
    if (z - thN)' * (thN - th) > 0, q = 1; end
    qN  = (1 + sqrt(1 + 4*q^2)) / 2;
    z   = thN + ((q - 1) / qN) * (thN - th);
    th  = thN;  q = qN;
    if gm < tol, ok = true; break; end
end
b0 = th(1);  b = th(2:end);
end

function sw = balW(y)
p1 = max(mean(y), eps);  p0 = max(1 - p1, eps);
sw = y/(2*p1) + (1-y)/(2*p0);
end

function T = loadTab(pat)
d = dir(pat);
if isempty(d), error('파일이 없습니다: %s  (pwd = %s)', pat, pwd); end
T = [];
for i = 1:numel(d)
    Ti = readtable(fullfile(d(i).folder, d(i).name), 'TextType', 'string');
    T  = [T; Ti]; %#ok<AGROW>
    fprintf(' 로드 : %s  (%d행)\n', d(i).name, height(Ti));
end
end

function X = prepX(T, cols, lg)
X  = T{:, cols};
nn = isnan(X);
X(:, lg) = log(max(X(:, lg), 1e-6));
X(nn) = NaN;
end

function rg = fitRange(X)
rg = zeros(size(X,2), 2);
for k = 1:size(X,2), rg(k,:) = [lq(X(:,k), 0.05), lq(X(:,k), 0.95)]; end
end

function F = normF(X, rg, sgn)
%NORMF  0(나쁨) ~ 1(좋음).  값 없음은 최악(0)
bad = ~isfinite(X);
F = (X - rg(:,1).') ./ max(rg(:,2).' - rg(:,1).', eps);
F = min(max(F, 0), 1);
F(:, sgn < 0) = 1 - F(:, sgn < 0);
F(bad) = 0;
end

function p = sigm(z)
p = 1 ./ (1 + exp(-z));
end

function A = auc(s, y)
s = s(:);  y = y(:);  ok = isfinite(s);  s = s(ok);  y = y(ok);
n1 = sum(y==1);  n0 = sum(y==0);
if n1 == 0 || n0 == 0, A = NaN; return; end
r = rnk(s);
A = (sum(r(y==1)) - n1*(n1+1)/2) / (n1*n0);
end

function r = spear(x, y)
x = x(:);  y = y(:);
m = isfinite(x) & isfinite(y);  x = x(m);  y = y(m);
if numel(x) < 3, r = NaN; return; end
x = rnk(x) - mean(rnk(x));  y = rnk(y) - mean(rnk(y));
dn = sqrt(sum(x.^2)*sum(y.^2));
if dn < eps, r = NaN; else, r = sum(x.*y)/dn; end
end

function r = rnk(x)
x = x(:);  n = numel(x);
[xs, idx] = sort(x);
d = [true; diff(xs) ~= 0];
g = cumsum(d);
cnt = accumarray(g, 1);
first = find(d);
avg = first + (cnt-1)/2;
r = zeros(n,1);  r(idx) = avg(g);
end

function q = lq(x, p)
x = sort(x(isfinite(x)));  n = numel(x);
if n == 0, q = nan(size(p)); return; end
if n == 1, q = repmat(x, size(p)); return; end
pos = ((1:n)' - 0.5)/n;
q = interp1(pos, x, p(:), 'linear');
q(p(:) <= pos(1)) = x(1);  q(p(:) >= pos(end)) = x(end);
q = reshape(q, size(p));
end

function s = pw(s, w, right)
%PW  표시 폭(한글 · 전각 = 2칸) 기준으로 w 칸에 맞춰 공백 채우기
if nargin < 3, right = false; end
s = char(s);  c = double(s);
wide = (c >= 4352 & c <= 4607) | (c >= 11904 & c <= 42191) | (c >= 44032 & c <= 55215) | ...
       (c >= 63744 & c <= 64255) | (c >= 65280 & c <= 65376);
n = max(w - numel(s) - nnz(wide), 0);
if right, s = [repmat(' ', 1, n), s]; else, s = [s, repmat(' ', 1, n)]; end
end

function o = tern(c, a, b)
if c, o = a; else, o = b; end
end