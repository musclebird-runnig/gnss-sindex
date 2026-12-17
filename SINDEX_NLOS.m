function SINDEX_NLOS
%SINDEX_NLOS  2단계 S-index 지표 : 위성별 NLOS 가능성 → 에폭 지표
%
%  1단계 (위성) : p = sigmoid( β0 + β1·(C/N0 − 수신기 오프셋) + β2·앙각 )
%     라벨  : GT 위치에서 본 의사거리 잔차 vgt (SINDEX_OBS 의 위성 표)
%             |vgt| > LBL_HI → NLOS·다중경로 편향(1),  |vgt| < LBL_LO → 정상(0),  그 사이는 학습에서 제외
%     학습  : 데이터셋 하나를 빼고 나머지로 학습 → 뺀 데이터셋의 p 계산 (라벨 누출 방지)
%             수신기 오프셋을 뺀 C/N0 를 쓰므로 수신기가 달라도 같은 β 를 쓸 수 있다
%  2단계 (에폭) : 위성 p 로 만드는 지표 5개
%     pnl    NLOS 비율          = 평균 p                                   (신호)
%     ncl    깨끗한 위성 수     = Σ (1 − p)                                (기하 · 개수)
%     hdopc  깨끗한 HDOP        = (1 − p) 로 가중한 HDOP                   (기하)
%     wresp  NLOS 가중 잔차     = 가중 (1 − p)/σ² 로 다시 푼 뒤의 잔차 RMS  (일관성 · 잔차 계열)
%     shift  해 이동량 [m]      = 원래 해와 NLOS 가중 해의 수평 거리        (일관성 · 잔차 계열)
%            σ² = 1 + 1/sin²(앙각)  (SINDEX_OBS 의 wres 와 같은 잡음 모델)
%            다시 풀기는 RTKLIB 해 둘레의 선형화 (잔차 resp, 앙각 · 방위각, 위성군별 시계)
%
%  입력 : sat_obs_<city>_run*.csv, train_obs_<city>_run*.csv   (SINDEX_OBS, CFG.SAT_OUT = true)
%  출력 : train_nlos_<city>_<run>.csv  (train_obs + 위 5개 열,  SINDEX_COMBO 입력)
%         nlos_model.mat               (모든 데이터셋으로 학습한 위성 모델 = 새 데이터 적용용)
%
%  실행 :  >> SINDEX_NLOS      (csv 들이 있는 폴더에서)
% =========================================================================

%% ===================== [설정] =========================================
%  4분할 : HK Deep · HK Harsh 도 별개 데이터셋 (3열에 적은 run 만 그 데이터셋으로 읽음)
SETS = {'나고야',   'nagoya',   {}
        '도쿄',     'tokyo',    {}
        'HK Deep',  'hongkong', {'run1', 'HK Deep'}
        'HK Harsh', 'hongkong', {'run2', 'HK Harsh'}};   % run → 환경 이름 (비우면 데이터셋 이름)
LBL_HI   = 10;      % [m] |vgt| 이 값 초과 = NLOS(1)
LBL_LO   = 3;       % [m] |vgt| 이 값 미만 = 정상(0)
THRESH   = 5.0;     % [m] 에폭 가용 기준 (요약 표에만 사용)
HDOP_BAD = 20;      % 깨끗한 위성으로 기하가 안 서면 이 값
NF   = {'pnl', 'ncl', 'hdopc', 'wresp', 'shift'};
NLAB = {'NLOS 비율', '깨끗한 위성 수', '깨끗한 HDOP', 'NLOS 가중 잔차', '해 이동량'};
NDIR = [-1, +1, -1, -1, -1];                 % +1 = 클수록 좋음
REFF = {'wres', 'cnsd', 'hdop'};  REFL = {'가중 잔차 wres', 'C/N0 SD', 'HDOP'};  REFD = [-1, -1, -1];

%% ---------- 데이터 ----------
t0 = tic;
hr = repmat('-', 1, 92);
fprintf('%s\n SINDEX_NLOS   위성별 NLOS 가능성 → 에폭 지표  (라벨 : |vgt| > %g m = NLOS, < %g m = 정상)\n%s\n', ...
        repmat('=',1,92), LBL_HI, LBL_LO, repmat('=',1,92));
nD = size(SETS, 1);
ENVN = {};
DS = struct('name', {}, 'city', {}, 'S', {}, 'E', {});
for d = 1:nD
    [S, E, en] = loadSet(SETS{d,2}, SETS{d,1}, SETS{d,3}, LBL_HI, LBL_LO);
    gix = zeros(1, numel(en));                           % 이 데이터셋의 환경 → 전역 환경 번호
    for j = 1:numel(en)
        k = find(strcmp(ENVN, en{j}), 1);
        if isempty(k), ENVN{end+1} = en{j}; k = numel(ENVN); end %#ok<AGROW>
        gix(j) = k;
    end
    S.env = reshape(gix(S.envLocal), [], 1);
    for r = 1:numel(E), E(r).env = gix(E(r).envLocal); end
    DS(d).name = SETS{d,1};  DS(d).city = SETS{d,2};  DS(d).S = S;  DS(d).E = E;
end
nE = numel(ENVN);

%% ---------- 1단계 : 위성 모델 ----------
fprintf('\n%s\n 1단계 위성 모델  p = sigmoid(β0 + β1·(C/N0 − 오프셋) + β2·앙각)   — 데이터셋 하나 빼고 학습\n%s\n', hr, hr);
fprintf('   %s %8s %7s %7s |  AUC : %s %s %s %s\n', pw('환경', 10), '라벨 위성', 'NLOS', '정상', ...
        pw('C/N0', 7, true), pw('앙각', 7, true), pw('ΔC/N0', 7, true), pw('모델', 7, true));
B = nan(3, nD);
for f = 1:nD
    Xtr = [];  ytr = [];  swt = [];
    for d = setdiff(1:nD, f)
        S = DS(d).S;  m = isfinite(S.y);
        Xtr = [Xtr; S.cn(m), S.el(m)];  ytr = [ytr; S.y(m)]; %#ok<AGROW>
        swt = [swt; ones(nnz(m), 1) / nnz(m)]; %#ok<AGROW>    % 데이터셋끼리 같은 무게
    end
    B(:,f) = logitFit(Xtr, ytr, swt);
    S = DS(f).S;
    DS(f).S.p = sigm(B(1,f) + B(2,f)*S.cn + B(3,f)*S.el);
end
for e = 1:nE
    for f = 1:nD
        S = DS(f).S;  m = isfinite(S.y) & S.env == e;
        if ~any(m), continue; end
        y = S.y(m);
        fprintf('   %s %8d %6.1f%% %6.1f%% |         %7.3f %7.3f %7.3f %7.3f\n', pw(ENVN{e}, 10), nnz(m), ...
                100*mean(y == 1), 100*mean(y == 0), auc(-S.cn(m), y), auc(-S.el(m), y), auc(-S.dcn(m), y), auc(S.p(m), y));
    end
end
fprintf('   (AUC : 편향 위성(1) vs 정상(0).  C/N0 · 앙각 · ΔC/N0 는 학습 없이 낮을수록 NLOS 로 본 값)\n');
fprintf('\n   계수 (뺀 데이터셋)      β0        β1 (C/N0 1 dB)   β2 (앙각 1°)\n');
for f = 1:nD
    fprintf('   %s %9.3f %12.3f %14.4f\n', pw([DS(f).name ' 뺌'], 22), B(1,f), B(2,f), B(3,f));
end
Xa = [];  ya = [];  swa = [];
for d = 1:nD
    S = DS(d).S;  m = isfinite(S.y);
    Xa = [Xa; S.cn(m), S.el(m)];  ya = [ya; S.y(m)];  swa = [swa; ones(nnz(m), 1) / nnz(m)]; %#ok<AGROW>
end
MODEL.beta = logitFit(Xa, ya, swa);
MODEL.feat = {'C/N0 − 수신기 오프셋 [dB-Hz]', '앙각 [deg]'};
MODEL.LBL_HI = LBL_HI;  MODEL.LBL_LO = LBL_LO;  MODEL.betaFold = B;  MODEL.foldName = {DS.name};
fprintf('   %s %9.3f %12.3f %14.4f   ← 새 데이터 적용용 (nlos_model.mat)\n', pw('모든 데이터셋', 22), MODEL.beta);
if any(B(2,:) >= 0) || any(B(3,:) >= 0)
    fprintf(2, '   [!] 일부 fold 에서 계수 부호가 예상(음수 : C/N0 · 앙각이 낮을수록 NLOS)과 다름\n');
end

%% ---------- 2단계 : 에폭 지표 ----------
fprintf('\n%s\n 2단계 에폭 지표 계산 (각 데이터셋은 자신을 뺀 모델의 p 사용)\n%s\n', hr, hr);
for d = 1:nD
    S = DS(d).S;
    [uk, ~, gi] = unique([S.runId, round(S.tow*100)], 'rows');
    rows = accumarray(gi, (1:numel(gi))', [], @(v) {v});
    Fe = nan(size(uk,1), numel(NF));
    for k = 1:size(uk,1)
        r = rows{k};
        Fe(k,:) = epochNLOS(S.el(r), S.az(r), S.resp(r), S.p(r), S.clk(r), HDOP_BAD);
    end
    for r = 1:numel(DS(d).E)
        E = DS(d).E(r);
        [hit, loc] = ismember([r*ones(numel(E.tow),1), round(E.tow*100)], uk, 'rows');
        F = nan(numel(E.tow), numel(NF));  F(hit,:) = Fe(loc(hit),:);
        DS(d).E(r).F = F;
        T = E.T;
        for j = 1:numel(NF)
            if ismember(NF{j}, T.Properties.VariableNames), T.(NF{j}) = []; end
            T.(NF{j}) = F(:,j);
        end
        fn = sprintf('train_nlos_%s_%s.csv', DS(d).city, E.run);
        writetable(T, fn);
        fprintf('   저장 : %s  (%d 에폭, 위성 표와 못 맞춘 에폭 %d)\n', fn, numel(E.tow), nnz(~hit));
    end
end

%% ---------- 요약 : 환경별 ρ · AUC ----------
fprintf('\n%s\n 환경별 ρ(지표, 오차)   (+1 지표는 음수, −1 지표는 양수가 예상대로)\n%s\n', hr, hr);
allF = [NF, REFF];  allL = [NLAB, REFL];  allD = [NDIR, REFD];
fprintf('   %s', pw('지표', 18));
for e = 1:nE, fprintf(' %s', pw(ENVN{e}, 9, true)); end
fprintf('   |  AUC (가용 = 오차 < %g m, 방향만 맞춤)\n', THRESH);
for j = 1:numel(allF)
    rho = nan(1, nE);  au = nan(1, nE);
    for e = 1:nE
        [x, err] = gatherEnv(DS, e, allF{j}, NF);
        rho(e) = spear(x, err);
        s = allD(j) * x;  bad = ~isfinite(s);  s(bad) = min(s(~bad)) - 1;
        au(e) = auc(s, double(err < THRESH));
    end
    fprintf('   %s', pw(allL{j}, 18));
    fprintf(' %+9.3f', rho);
    fprintf('   | ');
    fprintf(' %6.3f', au);
    fprintf('\n');
    if j == numel(NF), fprintf('   %s\n', repmat('·', 1, 60)); end
end

MODEL.ENVN = ENVN;
save('nlos_model.mat', '-struct', 'MODEL');
fprintf('\n 저장 : nlos_model.mat   (소요 %.0f 초)\n%s\n', toc(t0), repmat('=',1,92));
end

%% =====================================================================
%  데이터
%% =====================================================================
function [S, E, envNames] = loadSet(city, dname, envMap, hi, lo)
%LOADSET  위성 표 · 에폭 표 읽기 (run 순서는 에폭 표 파일 기준)
fe = dir(sprintf('train_obs_%s_run*.csv', city));
if isempty(fe), error('에폭 표가 없습니다: train_obs_%s_run*.csv  (pwd = %s)', city, pwd); end
runs = cell(1, numel(fe));
for r = 1:numel(fe)
    tk = regexp(fe(r).name, sprintf('train_obs_%s_(.*)\\.csv', city), 'tokens', 'once');
    runs{r} = tk{1};
end
if ~isempty(envMap)                                  % 4분할 : 3열에 적은 run 만 이 데이터셋으로 읽음
    keep = ismember(runs, envMap(:,1));
    fe = fe(keep);  runs = runs(keep);
    if isempty(runs), error('%s : SETS 3열의 run 파일이 없습니다', dname); end
end
envNames = cell(1, numel(runs));
for r = 1:numel(runs)
    envNames{r} = dname;
    if ~isempty(envMap)
        k = find(strcmp(envMap(:,1), runs{r}), 1);
        if ~isempty(k), envNames{r} = envMap{k,2}; end
    end
end
[un, ~, eix] = unique(envNames, 'stable');
S = struct('runId', [], 'tow', [], 'el', [], 'az', [], 'cn', [], 'dcn', [], 'resp', [], 'clk', [], 'y', [], 'envLocal', []);
E = struct('run', {}, 'T', {}, 'tow', {}, 'err', {}, 'envLocal', {});
for r = 1:numel(runs)
    fs = sprintf('sat_obs_%s_%s.csv', city, runs{r});
    if exist(fs, 'file') ~= 2
        error('위성 표가 없습니다: %s  (SINDEX_OBS 를 CFG.SAT_OUT = true 로 다시 실행)', fs);
    end
    Ts = readtable(fs, 'TextType', 'string');
    n  = height(Ts);
    v  = Ts.vgt;
    y  = nan(n, 1);                                      % NaN = 학습에 안 씀 (라벨 없음 · 애매한 구간)
    lab = Ts.intab == 1 & isfinite(v);
    y(lab & abs(v) > hi) = 1;
    y(lab & abs(v) < lo) = 0;
    S.runId = [S.runId; r*ones(n,1)];   S.tow  = [S.tow; Ts.tow];
    S.el    = [S.el; Ts.el];            S.az   = [S.az; Ts.az];
    S.cn    = [S.cn; Ts.cnadj];         S.dcn  = [S.dcn; Ts.dcn];
    S.resp  = [S.resp; Ts.resp];        S.clk  = [S.clk; string(Ts.clk)];
    S.y     = [S.y; y];                 S.envLocal = [S.envLocal; eix(r)*ones(n,1)];
    T = readtable(fullfile(fe(r).folder, fe(r).name), 'TextType', 'string');
    E(r).run = runs{r};  E(r).T = T;  E(r).tow = T.tow;  E(r).err = T.err;  E(r).envLocal = eix(r);
    fprintf(' 로드 : %s (%d행) + %s (%d 에폭)  → %s\n', fs, n, fe(r).name, height(T), envNames{r});
end
envNames = un;
end

function [x, err] = gatherEnv(DS, e, name, NF)
%GATHERENV  환경 e 의 에폭 지표 · 오차 모으기
x = [];  err = [];
for d = 1:numel(DS)
    for r = 1:numel(DS(d).E)
        E = DS(d).E(r);
        if E.env ~= e, continue; end
        j = find(strcmp(NF, name), 1);
        if ~isempty(j), xv = E.F(:,j); else, xv = E.T.(name); end
        x = [x; xv];  err = [err; E.err]; %#ok<AGROW>
    end
end
end

%% =====================================================================
%  계산
%% =====================================================================
function f = epochNLOS(el, az, v, p, clk, bad)
%EPOCHNLOS  [NLOS 비율, 깨끗한 위성 수, 깨끗한 HDOP, NLOS 가중 잔차, 해 이동량]
el = el(:);  az = az(:);  v = v(:);  p = p(:);
q  = 1 - p;  n = numel(el);
[~, ~, ic] = unique(clk(:));  ns = max(ic);
H  = [-cosd(el).*sind(az), -cosd(el).*cosd(az), -sind(el), full(sparse(1:n, ic, 1, n, ns))];
nx = 3 + ns;
hd = bad;  ws = NaN;  sh = NaN;
if n >= nx
    N2 = H' * (H .* q);
    if rcond(N2) > 1e-12
        Q2 = N2 \ eye(nx);
        hd = min(sqrt(max(Q2(1,1) + Q2(2,2), 0)), bad);
    end
    w = q ./ (1 + 1 ./ sind(max(el, 1)).^2);
    N = H' * (H .* w);
    if rcond(N) > 1e-12
        dd = N \ (H' * (w .* v));                        % RTKLIB 해에서 NLOS 가중 해까지의 이동
        vp = v - H * dd;
        sh = hypot(dd(1), dd(2));
        dof = sum(q) - nx;
        if dof > 0, ws = sqrt(sum(w .* vp.^2) / dof); end
    end
end
f = [mean(p), sum(q), hd, ws, sh];
end

function b = logitFit(X, y, sw)
%LOGITFIT  가중 로지스틱 회귀 (뉴턴법, 툴박스 없이).  b = [β0; β1; ...] (원래 단위)
n  = size(X, 1);
mu = mean(X, 1);  sd = std(X, 0, 1);  sd(sd == 0) = 1;
A  = [ones(n,1), (X - mu) ./ sd];
sw = sw(:) / sum(sw);  y = y(:);
th = zeros(size(A, 2), 1);
for it = 1:100
    p  = sigm(A * th);
    g  = A' * (sw .* (p - y));
    Hm = A' * (A .* (sw .* p .* (1 - p))) + 1e-10 * eye(size(A, 2));
    st = Hm \ g;
    th = th - st;
    if max(abs(st)) < 1e-10, break; end
end
b = [th(1) - sum(th(2:end).' .* mu ./ sd); th(2:end) ./ sd(:)];
end

function p = sigm(z)
p = 1 ./ (1 + exp(-z));
end

function A = auc(s, y)
s = s(:);  y = y(:);  ok = isfinite(s) & isfinite(y);  s = s(ok);  y = y(ok);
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

function s = pw(s, w, right)
%PW  표시 폭(한글 · 전각 = 2칸) 기준으로 w 칸에 맞춰 공백 채우기
if nargin < 3, right = false; end
s = char(s);  c = double(s);
wide = (c >= 4352 & c <= 4607) | (c >= 11904 & c <= 42191) | (c >= 44032 & c <= 55215) | ...
       (c >= 63744 & c <= 64255) | (c >= 65280 & c <= 65376);
n = max(w - numel(s) - nnz(wide), 0);
if right, s = [repmat(' ', 1, n), s]; else, s = [s, repmat(' ', 1, n)]; end
end