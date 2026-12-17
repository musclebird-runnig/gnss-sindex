function SINDEX_COMBO
%SINDEX_COMBO  네 데이터셋(나고야 · 도쿄 · HK Deep · HK Harsh) 지표 조합 전수 비교 + 지표 개수의 근거 검정
%
%  입력 : train_nlos_<city>_run*.csv  (SINDEX_OBS → SINDEX_NLOS 결과. NLOS 기반 지표 5개 포함)
%
%  평가 단위
%    학습 · 시험 분리 = 데이터셋 4개 (나고야 / 도쿄 / HK Deep / HK Harsh) : 하나 빼고 학습 → 뺀 데이터셋 평가
%                       (HK Deep · Harsh 는 지역이 떨어져 있고 도심 유형이 달라 나고야 · 도쿄처럼 따로 뺌)
%    성능 보고       = 환경 4개 (나고야 / 도쿄 / HK Deep / HK Harsh)
%    순위 기준       = 가장 나쁜 환경의 AUC (CRIT = 'min')  또는 평균 (CRIT = 'mean')
%    불확실성        = run 8개를 BLOCK 에폭 블록으로 다시 뽑는 부트스트랩 (조합끼리 같은 표본 → 짝 비교)
%
%  모드 (MODES) : 엔진 독립 (잔차 계열 제외) / 잔차 포함  — 두 번 모두 실행
%
%  각 모드에서
%    1) 전수 비교    : 지표 KMAX 개 이하 모든 조합, 상위 TOPN
%    2) 개수 곡선    : K 별 최고 조합의 기준 AUC ± SE, K 를 늘릴 때 이득과 95% 구간, 1-SE 규칙
%    3) K = TEST_K 조합의 근거
%         빼기 검정  : 하나를 빼면 어느 환경에서든 AUC 가 유의하게 떨어지는가  → '필요'
%         더하기 검정 : 하나를 더하면 기준 AUC 가 유의하게 오르는가          → 안 오르면 '충분'
%         안정성     : 부트스트랩 표본마다 같은 개수의 최고 조합을 다시 골랐을 때 각 지표가 뽑힌 비율
%    4) 최종 학습    : 1-SE 조합과 TEST_K 조합을 모든 데이터셋으로 학습한 가중치 · P 식
%
%  ※ 모든 데이터셋을 '선택'에 쓰므로 AUC 는 낙관적. 외부 검증은 다른 데이터(세종대)로.
%  ※ 홍콩 csv 는 SINDEX_OBS(RTKLIB) 기반이어야 한다 (SINDEX_NMEA 결과는 넣지 않는다).
%
%  실행 :  >> SINDEX_COMBO      (csv 들이 있는 폴더에서)
%  필요 :  기본 MATLAB 만 (툴박스 불필요)
% =========================================================================

%% ===================== [설정] =========================================
%  4분할 : HK Deep · HK Harsh 도 별개 데이터셋 (데이터셋 하나 빼고 학습 = 4회, 학습 무게도 데이터셋마다 1)
SETS = {'나고야',   'train_nlos_nagoya_run*.csv',   {}
        '도쿄',     'train_nlos_tokyo_run*.csv',    {}
        'HK Deep',  'train_nlos_hongkong_run1.csv', {}
        'HK Harsh', 'train_nlos_hongkong_run2.csv', {}};
THRESH      = 5.0;      % [m] 가용 기준
KMAX        = 11;       % 전수 비교할 조합 크기 상한 (11 = 후보 15개로 만들 수 있는 모든 조합)
TEST_K      = 4;        % 근거 검정(빼기 · 더하기 · 안정성)을 할 조합 크기
CRIT        = 'min';    % 'min' (가장 나쁜 환경 AUC) / 'mean' (환경 평균 AUC)
MODES = {'엔진 독립 (잔차 계열 제외)', false, {}
         '잔차 포함',                  true,  {'wres', 'shift'}};
%  3열 = 근거 검정할 조합을 직접 지정 (예 {'cnsd', 'rnlos'} / {'wres', 'shift'}). 비우면 TEST_K 개 최고 조합
RESID_KEEP  = {'wres', 'wresp', 'shift'};   % 잔차 포함 모드에서 후보로 둘 잔차 계열 (나머지는 중복)
SIGN_FILTER = true;     % 모든 환경에서 예상 방향과 부호가 같은 지표만 후보
RHO_MAX     = 0.90;     % |Spearman ρ| 이상인 두 지표는 한 조합에 같이 넣지 않음
CONST_MAX   = 0.95;     % 한 값이 이 비율 이상이면 '거의 상수'
NSAT_GATE   = true;     % 위성 수 관문 (k = 3 + 위성군 수 + GATE_MARGIN)
GATE_MARGIN = 0;
GATE_K0     = 4;
TOPN        = 10;
W_MIN       = 0.02;     % 평균 가중치가 이보다 작은 지표가 섞인 조합은 '더 작은 조합과 같음' → 순위에서 뺌
NBOOT       = 2000;     % SE · 짝 비교 부트스트랩 횟수 (4분할 : 해 이동량의 HK Deep 검정이 경계라 200 → 2000)
NSTAB       = 100;      % 안정성 부트스트랩 횟수 (0 = 생략)
MIN_EFFECT  = 0.01;     % 빼기 · 더하기 검정에서 '의미 있는' 최소 AUC 변화 (통계적으로 유의해도 이보다 작으면 무시)
BLOCK       = 60;       % [에폭] 블록 길이 (1 Hz → 60 s, 오차 자기상관 보존)
SEED        = 1;
DO_FIG      = true;

DERIVED    = {'rgeo', 'fhigh'};
COUNT_COLS = {'nsat', 'nhigh', 'ncl'};                    % 개수 지표 : 수신기 · 위성군에 따라 크기가 달라 가중합에서 뺌
RESID_COLS = {'resrms', 'wres', 'wres1', 'rresel', 'wresp', 'shift'};

REFS = {'PPC 선택 (ΔC/N0 SD + HDOP)',      {'dcnsd', 'hdop'}
        '기존 S-index [1] (위성 수 제외)', {'pdop', 'cnsd', 'elmn'}
        '참고 : 잔차 하나 (wres)',         {'wres'}};

%  지표 정의 : 열 | 표시명 | 방향(+1 클수록 좋음) | log | 축
FDEF = {'nsat'   '위성 수'          +1  false  '기하'
        'pdop'   'PDOP'             -1  true   '기하'
        'pdoph'  'PDOP_high'        -1  true   '기하'
        'rgeo'   'R_geo'            -1  true   '기하'
        'fhigh'  '고앙각 불가'      -1  false  '기하'
        'elmn'   '평균 앙각'        -1  false  '기하'
        'cnmean' 'C/N0 평균'        +1  false  '신호'
        'cnsd'   'C/N0 SD'          -1  false  '신호'
        'dcnsd'  'ΔC/N0 SD'         -1  false  '신호'
        'rnlos'  'R_NLOS'           -1  false  '신호'
        'dcnlo'  '저앙각 ΔC/N0'     +1  false  '신호'
        'pdopc'  '깨끗한 PDOP'      -1  true   '기하'
        'resrms' '잔차 RMS'         -1  true   '일관성'
        'wres'   '가중 잔차 RMS'    -1  true   '일관성'
        'wres1'  '가중 잔차(1/sin)' -1  true   '일관성'
        'rresel' '앙각별 잔차 비'   -1  true   '일관성'
        'hdop'   'HDOP'             -1  true   '기하'
        'nhigh'  '고앙각 위성 수'   +1  false  '기하'
        'rlow'   '저앙각 위성 비율' +1  false  '기하'
        'azgap'  '방위각 공백'      -1  false  '기하'
        'dchi'   '고앙각 ΔC/N0'     +1  false  '신호'
        'pnl'    'NLOS 비율'        -1  false  '신호'      % ↓ SINDEX_NLOS (위성 NLOS 가능성 p 기반)
        'ncl'    '깨끗한 위성 수'   +1  false  '기하'
        'hdopc'  '깨끗한 HDOP'      -1  true   '기하'
        'wresp'  'NLOS 가중 잔차'   -1  true   '일관성'
        'shift'  '해 이동량'        -1  true   '일관성'};

%% ---------- 데이터 ----------
t0 = tic;
fprintf('%s\n SINDEX_COMBO   지표 조합 비교 · 지표 개수 근거 검정  (가용 = 오차 < %g m,  기준 = %s)\n%s\n', ...
        repmat('=',1,100), THRESH, tern(strcmpi(CRIT,'mean'), '환경 평균 AUC', '가장 나쁜 환경 AUC'), repmat('=',1,100));
nD = size(SETS, 1);
TT = cell(nD, 1);
allCols = FDEF(:,1).';
for d = 1:nD
    T  = loadTab(SETS{d,2});
    vn = T.Properties.VariableNames;
    if ~all(ismember({'run', 'err', 'nsat', 'wres'}, vn))
        error(['%s : SINDEX_OBS 결과 형식이 아닙니다 (run · err · nsat · wres 열 필요).\n' ...
               '  홍콩이면 SINDEX_NMEA csv 가 섞이지 않았는지 확인하세요.'], SETS{d,2});
    end
    allCols = allCols(ismember(allCols, vn));
    TT{d} = T;
end
miss = setdiff({'pnl', 'ncl', 'hdopc', 'wresp', 'shift'}, allCols);
if ~isempty(miss)
    fprintf(2, ' [!] NLOS 지표 %s 이(가) 없습니다 → SINDEX_NLOS 를 먼저 실행하세요 (train_nlos_*.csv)\n', strjoin(miss, ', '));
end
[~, id] = ismember(allCols, FDEF(:,1));
sgA = cell2mat(FDEF(id,3)).';  lgA = cell2mat(FDEF(id,4)).';
labA = FDEF(id,2).';  axA = FDEF(id,5).';
nF = numel(allCols);

G = struct('X', [], 'y', [], 'err', [], 'g', [], 'ds', [], 'env', [], 'run', []);
ENVN = {};  runKey = {};
fprintf('\n   %s %s %6s %10s %8s %12s\n', pw('환경', 10), pw('데이터셋', 8), '에폭', '관문 불가', '가용', '오차 중앙');
for d = 1:nD
    T = TT{d};
    rn = string(T.run);
    ev = repmat(string(SETS{d,1}), height(T), 1);
    mp = SETS{d,3};
    for k = 1:size(mp, 1), ev(rn == mp{k,1}) = mp{k,2}; end
    [gk, gTxt] = gateMask(T, NSAT_GATE, GATE_MARGIN, GATE_K0);
    eid = zeros(height(T), 1);
    ue  = unique(ev, 'stable');
    for k = 1:numel(ue)
        j = find(strcmp(ENVN, ue(k)), 1);
        if isempty(j), ENVN{end+1} = char(ue(k)); j = numel(ENVN); end %#ok<AGROW>
        eid(ev == ue(k)) = j;
    end
    ur  = unique(rn, 'stable');
    rid = zeros(height(T), 1);
    for k = 1:numel(ur)
        runKey{end+1} = sprintf('%s/%s', SETS{d,1}, ur(k)); %#ok<AGROW>
        rid(rn == ur(k)) = numel(runKey);
    end
    G.X   = [G.X;   prepX(T, allCols, lgA)];
    G.y   = [G.y;   double(T.err < THRESH)];
    G.err = [G.err; T.err];
    G.g   = [G.g;   gk];
    G.ds  = [G.ds;  d*ones(height(T),1)];
    G.env = [G.env; eid];
    G.run = [G.run; rid];
end
G.g = logical(G.g);
nE = numel(ENVN);
for e = 1:nE
    m = G.env == e;  ef = m & isfinite(G.err);
    fprintf('   %s %s %6d %9.1f%% %7.1f%% %10.2f m\n', pw(ENVN{e}, 10), pw(SETS{G.ds(find(m,1)),1}, 8), nnz(m), ...
            100*mean(G.g(m)), 100*mean(G.y(m)), median(G.err(ef)));
end
fprintf('   관문 : %s   |   run %d개 (부트스트랩 블록 %d 에폭)\n', gTxt, numel(runKey), BLOCK);

%% ---------- 단일 지표 : 환경별 ρ · AUC ----------
rhoS = nan(nE, nF);  aucS = nan(nE, nF);
for e = 1:nE
    m = G.env == e & ~G.g;
    for k = 1:nF
        rhoS(e,k) = spear(G.X(m,k), G.err(m));
        aucS(e,k) = auc1(G.X(m,k), sgA(k), G.y(m));
    end
end
consist = all(sign(rhoS) == -sgA, 1);
hr = repmat('-', 1, 100);
fprintf('\n%s\n 단일 지표   ρ(지표, 오차) : 방향 +1 은 음수, −1 은 양수가 예상대로  |  AUC : 학습 없이 방향만 맞춤\n%s\n', hr, hr);
fprintf('   %s %s', pw('지표', 18), pw('축', 7));
for e = 1:nE, fprintf(' %s', pw(ENVN{e}, 9, true)); end
fprintf('  |');
for e = 1:nE, fprintf(' %s', pw(ENVN{e}, 9, true)); end
fprintf('  | 부호\n');
for k = 1:nF
    fprintf('   %s %s', pw(labA{k}, 18), pw(axA{k}, 7));
    fprintf(' %+9.3f', rhoS(:,k));
    fprintf('  |');
    fprintf(' %9.3f', aucS(:,k));
    fprintf('  | %s\n', tern(consist(k), '같음', '다름'));
end

%% ---------- 부트스트랩 표본 (모든 조합 · 모드가 같은 표본 → 짝 비교) ----------
rng(SEED);
BI = makeBoot(G.run, G.env, nE, max(NBOOT, NSTAB), BLOCK);

P = struct('THRESH', THRESH, 'KMAX', KMAX, 'TEST_K', TEST_K, 'CRIT', CRIT, 'RESID_KEEP', {RESID_KEEP}, ...
           'SIGN_FILTER', SIGN_FILTER, 'RHO_MAX', RHO_MAX, 'CONST_MAX', CONST_MAX, 'NSAT_GATE', NSAT_GATE, ...
           'TOPN', TOPN, 'W_MIN', W_MIN, 'NBOOT', NBOOT, 'NSTAB', NSTAB, 'MIN_EFFECT', MIN_EFFECT, 'DERIVED', {DERIVED}, ...
           'COUNT_COLS', {COUNT_COLS}, 'RESID_COLS', {RESID_COLS}, 'REFS', {REFS});
A = struct('cols', {allCols}, 'lab', {labA}, 'sg', sgA, 'lg', lgA, 'ax', {axA}, 'consist', consist);

RES = cell(size(MODES, 1), 1);
for md = 1:size(MODES, 1)
    RES{md} = runMode(MODES{md,1}, MODES{md,2}, G, ENVN, A, P, BI, nD, MODES{md,3});
end

%% ---------- 저장 · 그림 ----------
OUT = struct('SETS', {SETS}, 'ENVN', {ENVN}, 'THRESH', THRESH, 'CRIT', CRIT, 'allCols', {allCols}, ...
             'labA', {labA}, 'axA', {axA}, 'rhoS', rhoS, 'aucS', aucS, 'consist', consist, 'MODES', {MODES});
OUT.RES = RES;
save('sindex_combo_result.mat', '-struct', 'OUT');
fprintf('\n 저장 : sindex_combo_result.mat   (소요 %.0f 초)\n%s\n', toc(t0), repmat('=',1,100));
if DO_FIG
    try
        drawRho(ENVN, labA, axA, sgA, rhoS);
        for md = 1:numel(RES), drawMode(RES{md}, ENVN, labA); end
    catch ME
        warning('그림 생성 실패 : %s', ME.message);
    end
end
end

%% =====================================================================
%  모드 하나 실행
%% =====================================================================
function M = runMode(mname, useResid, G, ENVN, A, P, BI, nD, testSet)
hr = repmat('-', 1, 100);
nE = numel(ENVN);  nF = numel(A.cols);
fprintf('\n%s\n%s\n 모드 : %s\n%s\n%s\n', repmat('#',1,100), repmat('#',1,100), mname, repmat('#',1,100), repmat('#',1,100));

% ---- 후보 ----
isC = true(1, nF);  why = repmat({''}, 1, nF);
mp  = ~G.g;  Xp = G.X(mp, :);
for k = 1:nF
    c = A.cols{k};
    if ismember(c, P.DERIVED)
        isC(k) = false;  why{k} = '파생';
    elseif P.NSAT_GATE && ismember(c, P.COUNT_COLS)
        isC(k) = false;  why{k} = '개수 (관문)';
    elseif ismember(c, P.RESID_COLS) && (~useResid || ~ismember(c, P.RESID_KEEP))
        isC(k) = false;  why{k} = tern(useResid, '잔차 중복', '잔차 계열');
    else
        v = Xp(isfinite(Xp(:,k)), k);
        if isempty(v)
            isC(k) = false;  why{k} = '값 없음';
        else
            [~, fq] = mode(v);
            if fq / numel(v) >= P.CONST_MAX
                isC(k) = false;  why{k} = '거의 상수';
            elseif P.SIGN_FILTER && ~A.consist(k)
                isC(k) = false;  why{k} = '환경마다 부호 다름';
            end
        end
    end
end
ci = find(isC);
fprintf('   후보 %d개 : %s\n', numel(ci), strjoin(A.lab(ci), ', '));
ex = find(~isC);
for k = ex, fprintf('     × %s (%s)\n', A.lab{k}, why{k}); end
if isempty(ci), error('후보가 없습니다.'); end

Rp  = spearMat(Xp(:, ci));
dup = false(nF);
for i = 1:numel(ci)
    for j = i+1:numel(ci)
        if abs(Rp(i,j)) >= P.RHO_MAX
            dup(ci(i), ci(j)) = true;  dup(ci(j), ci(i)) = true;
            fprintf('     중복 (|ρ| = %.2f, 같은 조합에 안 넣음) : %s ↔ %s\n', abs(Rp(i,j)), A.lab{ci(i)}, A.lab{ci(j)});
        end
    end
end

% ---- 학습 행렬 (데이터셋 하나 빼기) ----
FD = struct('Ftr', {}, 'ytr', {}, 'sw', {}, 'Fte', {}, 'idx', {});
for f = 1:nD
    tr  = G.ds ~= f & ~G.g;
    swt = zeros(nnz(tr), 1);  dtr = G.ds(tr);  ytr = G.y(tr);
    for d = setdiff(1:nD, f)
        m = dtr == d;  swt(m) = balW(ytr(m)) / nnz(m);   % 데이터셋마다 무게 합 1, 그 안에서 가용/불가용 균형
    end
    rg = fitRange(G.X(tr,:));
    FD(f).Ftr = normF(G.X(tr,:), rg, A.sg);  FD(f).ytr = ytr;  FD(f).sw = swt;
    FD(f).idx = find(G.ds == f);
    FD(f).Fte = normF(G.X(FD(f).idx,:), rg, A.sg);
end

% ---- 1) 전수 비교 ----
combos = {};
for K = 1:min(P.KMAX, numel(ci))
    if isscalar(ci), Cm = ci; else, Cm = nchoosek(ci, K); end
    for r = 1:size(Cm, 1)
        cc = Cm(r,:);
        if K > 1 && any(any(dup(cc, cc))), continue; end
        combos{end+1} = cc; %#ok<AGROW>
    end
end
nC = numel(combos);
fprintf('\n   조합 %d개 (지표 %d개 이하) 평가 중 ', nC, P.KMAX);
SC = zeros(numel(G.y), nC, 'single');
EA = nan(nC, nE);  ER = nan(nC, nE);  WM = cell(nC, 1);
t1 = tic;
for c = 1:nC
    [s, EA(c,:), ER(c,:), WM{c}] = evalCombo(combos{c}, FD, G, nE, 1e-6);
    SC(:,c) = single(s);
    if mod(c, max(1, round(nC/25))) == 0, fprintf('.'); end
end
fprintf(' %.0f 초\n', toc(t1));
Kc    = cellfun(@numel, combos(:));
crit  = critOf(EA, P.CRIT);
valid = (Kc == 1) | cellfun(@(w) all(mean(w, 1) >= P.W_MIN), WM);
key   = crit;  key(~valid) = -Inf;
[~, ord] = sort(key + 1e-6*mean(EA, 2), 'descend');
ord = ord(valid(ord));

fprintf('\n%s\n 1) 상위 조합  (데이터셋 하나 빼고 학습 → 뺀 데이터셋 평가,  SE = 블록 부트스트랩)\n%s\n', hr, hr);
printHead(ENVN);
for r = 1:min(P.TOPN, numel(ord))
    c = ord(r);
    bc = bootCrit(double(SC(:,c)), G.y, BI, P.NBOOT, P.CRIT);
    printRow(sprintf('%2d', r), strjoin(A.lab(combos{c}), ' + '), EA(c,:), crit(c), std(bc), ER(c,:), WM{c});
end
fprintf('   (가중치 %.2f 미만 지표가 섞여 더 작은 조합과 같은 %d개는 순위에서 뺌)\n', P.W_MIN, nnz(~valid));

fprintf('\n 기준 모델\n');
printHead(ENVN);
for r = 1:size(P.REFS, 1)
    [ok, ix] = ismember(P.REFS{r,2}, A.cols);
    if ~all(ok), fprintf('       %s (열 없음)\n', pw(P.REFS{r,1}, 48)); continue; end
    [s, ea, er, w] = evalCombo(ix, FD, G, nE, 1e-6);
    bc = bootCrit(s, G.y, BI, P.NBOOT, P.CRIT);
    printRow('  ', P.REFS{r,1}, ea, critOf(ea, P.CRIT), std(bc), er, w);
end

% ---- 2) 개수 곡선 ----
fprintf('\n%s\n 2) 개수 곡선   K 별 최고 조합의 기준 AUC ± SE,  K−1 → K 이득 (짝 부트스트랩 95%% 구간)\n%s\n', hr, hr);
Kmax = min(P.KMAX, max(Kc));
NC = struct('K', {}, 'cols', {}, 'crit', {}, 'se', {}, 'bc', {}, 'ea', {}, 's', {});
for K = 1:Kmax
    q = ord(Kc(ord) == K);
    if isempty(q), break; end
    c = q(1);  s = double(SC(:,c));
    NC(end+1) = struct('K', K, 'cols', combos{c}, 'crit', crit(c), 'se', NaN, 'bc', [], 'ea', EA(c,:), 's', s); %#ok<AGROW>
end
% K = Kmax + 1 : 최고 Kmax 조합에 하나 더하기 (전진 한 단계)
if ~isempty(NC)
    base = NC(end).cols;  best = -Inf;  bS = [];  bCols = [];  bEA = [];
    for k = setdiff(ci, base)
        if any(dup(k, base)), continue; end
        [s, ea] = evalCombo([base, k], FD, G, nE, 1e-6);
        if critOf(ea, P.CRIT) > best, best = critOf(ea, P.CRIT);  bS = s;  bCols = [base, k];  bEA = ea; end
    end
    if ~isempty(bS)
        NC(end+1) = struct('K', numel(bCols), 'cols', bCols, 'crit', best, 'se', NaN, 'bc', [], 'ea', bEA, 's', bS);
    end
end
for i = 1:numel(NC)
    NC(i).bc = bootCrit(NC(i).s, G.y, BI, P.NBOOT, P.CRIT);
    NC(i).se = std(NC(i).bc);
end
fprintf('   %-3s %s %8s %8s   %s\n', 'K', pw('조합', 56), '기준', 'SE', 'K−1 → K 이득 [95% 구간]');
for i = 1:numel(NC)
    fprintf('   %-3d %s %8.3f %8.3f', NC(i).K, pw(strjoin(A.lab(NC(i).cols), ' + '), 56), NC(i).crit, NC(i).se);
    if i > 1
        dlt = NC(i).bc - NC(i-1).bc;  ci95 = lq(dlt, [0.025 0.975]);
        fprintf('   %+.3f [%+.3f, %+.3f] %s', NC(i).crit - NC(i-1).crit, ci95(1), ci95(2), tern(ci95(1) > 0, '유의', '—'));
    end
    if i == numel(NC) && NC(i).K > Kmax, fprintf('   (전진 한 단계)'); end
    fprintf('\n');
end
[~, ib] = max([NC.crit]);
thr = NC(ib).crit - NC(ib).se;
i1  = find([NC.crit] >= thr, 1, 'first');
fprintf('   1-SE 규칙 : 최고 %.3f (K = %d) − SE %.3f = %.3f 이상인 가장 작은 K  →  K = %d  (%s)\n', ...
        NC(ib).crit, NC(ib).K, NC(ib).se, thr, NC(i1).K, strjoin(A.lab(NC(i1).cols), ' + '));

% ---- 3) K = TEST_K 조합의 근거 ----
TK = struct();
it = find([NC.K] == P.TEST_K, 1);
set3 = [];  tK = P.TEST_K;  ea3 = [];  src = '최고 조합';
if ~isempty(testSet)
    [okc, set3] = ismember(testSet, A.cols);
    if ~all(okc), error('검정 조합의 열이 없습니다: %s', strjoin(testSet(~okc), ', ')); end
    [s3, ea3] = evalCombo(set3, FD, G, nE, 1e-6);
    tK = numel(set3);  src = '직접 지정';
elseif ~isempty(it)
    set3 = NC(it).cols;  s3 = NC(it).s;  ea3 = NC(it).ea;
end
if isempty(set3)
    fprintf('\n   K = %d 조합이 없어 근거 검정을 건너뜀\n', P.TEST_K);
else
    fprintf('\n%s\n 3) K = %d 조합의 근거 (%s) : %s\n%s\n', hr, tK, src, strjoin(A.lab(set3), ' + '), hr);
    fprintf('   환경별 AUC (하나 빼기) : %s   기준 %.3f\n', strjoin(arrayfun(@(v) sprintf('%.3f', v), ea3, 'uni', 0), ' / '), critOf(ea3, P.CRIT));
    eb3 = bootEnv(s3, G.y, BI, P.NBOOT, nE);
    fprintf('   [빼기 검정] 하나를 빼면 AUC 가 얼마나 떨어지는가  (95%% 구간이 0 아래 + 평균 감소 ≥ %.3f 이면 그 환경에서 ''필요'')\n', P.MIN_EFFECT);
    fprintf('   %s', pw('뺀 지표', 18));
    for e = 1:nE, fprintf(' %s', pw(ENVN{e}, 22, true)); end
    fprintf(' %s  판정\n', pw('기준', 22, true));
    TK.drop = struct('lab', {}, 'dEnv', {}, 'ciEnv', {}, 'need', {});
    for j = 1:numel(set3)
        sub = set3([1:j-1, j+1:end]);
        c   = findCombo(combos, sub);
        if isempty(c), [ss] = evalCombo(sub, FD, G, nE, 1e-6); else, ss = double(SC(:,c)); end
        eb  = bootEnv(ss, G.y, BI, P.NBOOT, nE);
        dE  = eb - eb3;                                  % 빼면 (음수 = 떨어짐)
        cE  = [lqc(dE, 0.025); lqc(dE, 0.975)];             % 환경별 95% 구간 (2 × 환경)
        dC  = critVec(eb, P.CRIT) - critVec(eb3, P.CRIT);  cC = lq(dC, [0.025 0.975]);
        need = find(cE(2,:) < 0 & mean(dE, 1) <= -P.MIN_EFFECT);
        fprintf('   %s', pw(A.lab{set3(j)}, 18));
        for e = 1:nE, fprintf(' %+.3f [%+.3f,%+.3f]', mean(dE(:,e)), cE(1,e), cE(2,e)); end
        fprintf(' %+.3f [%+.3f,%+.3f]', mean(dC), cC(1), cC(2));
        if isempty(need), fprintf('  — 어느 환경에서도 유의하지 않음\n');
        else, fprintf('  필요 (%s)\n', strjoin(ENVN(need), ', ')); end
        TK.drop(j) = struct('lab', A.lab{set3(j)}, 'dEnv', mean(dE, 1), 'ciEnv', cE, 'need', need);
    end
    fprintf('\n   [더하기 검정] 하나를 더하면 기준 AUC 가 오르는가  (95%% 구간이 0 위 + 평균 증가 ≥ %.3f 이면 ''도움'')\n', P.MIN_EFFECT);
    b3 = critVec(eb3, P.CRIT);
    TK.add = struct('lab', {}, 'd', {}, 'ci', {});
    for k = setdiff(ci, set3)
        if any(dup(k, set3)), continue; end
        s4 = evalCombo([set3, k], FD, G, nE, 1e-6);
        d4 = critVec(bootEnv(s4, G.y, BI, P.NBOOT, nE), P.CRIT) - b3;
        c4 = lq(d4, [0.025 0.975]);
        TK.add(end+1) = struct('lab', A.lab{k}, 'd', mean(d4), 'ci', c4);
    end
    if ~isempty(TK.add)
        [~, oa] = sort([TK.add.d], 'descend');
        for j = oa
            fprintf('   + %s %+.3f [%+.3f, %+.3f] %s\n', pw(TK.add(j).lab, 18), TK.add(j).d, TK.add(j).ci(1), TK.add(j).ci(2), ...
                    tern(TK.add(j).ci(1) > 0 && TK.add(j).d >= P.MIN_EFFECT, '도움', '—'));
        end
        fprintf('   → %s\n', tern(any(arrayfun(@(a) a.ci(1) > 0 && a.d >= P.MIN_EFFECT, TK.add)), ...
                '더해서 유의하게 오르는 지표가 있음 : K 를 늘리는 쪽을 검토', ...
                sprintf('K = %d 이면 충분 (더해도 유의한 이득 없음)', tK)));
    end
    nNeed = nnz(arrayfun(@(x) ~isempty(x.need), TK.drop));
    nHelp = nnz(arrayfun(@(a) a.ci(1) > 0 && a.d >= P.MIN_EFFECT, TK.add));
    TK.ok = (nNeed == numel(set3)) && (nHelp == 0);
    fprintf('\n   ▶ 판정 : 빼기 검정에서 ''필요'' %d / %d,  더하기 검정에서 ''도움'' %d개  →  %s\n', nNeed, numel(set3), nHelp, ...
            tern(TK.ok, sprintf('K = %d 의 근거 성립 (모두 필요 + 더 넣을 것 없음)', tK), ...
                 tern(nHelp > 0, sprintf('K = %d 보다 많아야 할 수 있음', tK), ...
                      sprintf('K = %d 의 근거 부족 (어느 환경에서도 필요하지 않은 지표가 있음 → 더 적은 K)', tK))));
    if P.NSTAB > 0
        fprintf('\n   [안정성] 부트스트랩 %d회 : 표본마다 K = %d 최고 조합을 다시 고름\n', P.NSTAB, tK);
        q  = ord(Kc(ord) == tK);
        cnt = zeros(1, nF);  same = 0;
        for b = 1:P.NSTAB
            cb = -Inf(numel(q), 1);
            for i = 1:numel(q)
                ea = envAUCb(double(SC(:, q(i))), G.y, BI.e(b,:), nE);
                cb(i) = critOf(ea, P.CRIT);
            end
            [~, w] = max(cb);
            cnt(combos{q(w)}) = cnt(combos{q(w)}) + 1;
            same = same + isequal(sort(combos{q(w)}), sort(set3));
        end
        fprintf('   같은 %d개가 그대로 뽑힌 비율 %.0f%%\n', tK, 100*same/P.NSTAB);
        [~, oc] = sort(cnt, 'descend');
        for k = oc(cnt(oc) > 0)
            fprintf('   %s %5.0f%%%s\n', pw(A.lab{k}, 18), 100*cnt(k)/P.NSTAB, tern(ismember(k, set3), '   ◀ 선택 조합', ''));
        end
        TK.stab = cnt / P.NSTAB;  TK.same = same / P.NSTAB;
    end
    TK.cols = A.cols(set3);  TK.lab = A.lab(set3);
end

% ---- 4) 최종 학습 ----
fprintf('\n%s\n 4) 모든 데이터셋으로 최종 학습 (데이터셋 같은 무게)\n%s\n', hr, hr);
FIN = struct('name', {}, 'cols', {}, 'lab', {}, 'w', {}, 'a', {}, 'c', {}, 'rg', {}, 'sgn', {}, 'lg', {}, 'loEnvAUC', {});
picks = {sprintf('1-SE (K = %d)', NC(i1).K), NC(i1).cols, NC(i1).ea};
if ~isempty(set3) && ~isequal(sort(set3), sort(NC(i1).cols))
    picks(end+1,:) = {sprintf('검정 조합 (K = %d)', tK), set3, ea3};
end
for r = 1:size(picks, 1)
    cols = picks{r,2};
    m  = ~G.g;  sw = zeros(nnz(m), 1);  dm = G.ds(m);  ym = G.y(m);
    for d = 1:nD, k = dm == d; sw(k) = balW(ym(k)) / nnz(k); end
    rg = fitRange(G.X(m, cols));
    [b, b0] = nnlr(normF(G.X(m, cols), rg, A.sg(cols)), ym, sw, 0, [], 1e-7);
    a = sum(b);  w = b.' / max(a, eps);  c = -b0 / max(a, eps);
    FIN(r) = struct('name', picks{r,1}, 'cols', {A.cols(cols)}, 'lab', {A.lab(cols)}, 'w', w, 'a', a, 'c', c, ...
                    'rg', rg, 'sgn', A.sg(cols), 'lg', A.lg(cols), 'loEnvAUC', picks{r,3});
    fprintf('   [%s]\n', picks{r,1});
    for k = 1:numel(cols)
        fprintf('     %s w = %.3f   정규화 [%.3g, %.3g]%s\n', pw(A.lab{cols(k)}, 18), w(k), rg(k,1), rg(k,2), tern(A.lg(cols(k)), ' (log)', ''));
    end
    fprintf('     P = sigmoid( %.2f × (S − %.3f) ),  S = Σ w f      | 환경별 AUC (하나 빼기) %s\n', a, c, ...
            strjoin(arrayfun(@(v) sprintf('%.3f', v), picks{r,3}, 'uni', 0), ' / '));
end

M = struct('name', mname, 'useResid', useResid, 'cand', {A.cols(ci)}, 'combos', {combos}, 'EA', EA, 'ER', ER, ...
           'crit', crit, 'ord', ord, 'NC', rmfield(NC, 's'), 'i1', i1, 'TK', TK, 'FIN', FIN, 'WM', {WM});
end

%% =====================================================================
%  평가 · 부트스트랩
%% =====================================================================
function [s, ea, er, W] = evalCombo(cols, FD, G, nE, tol)
%EVALCOMBO  데이터셋 하나 빼고 학습 → 뺀 데이터셋 점수 (관문 에폭은 최저 −1)
nD = numel(FD);
s  = zeros(numel(G.y), 1);  W = zeros(nD, numel(cols));
for f = 1:nD
    b  = nnlr(FD(f).Ftr(:, cols), FD(f).ytr, FD(f).sw, 0, [], tol);
    sf = FD(f).Fte(:, cols) * b;
    s(FD(f).idx) = sf;
    if sum(b) > 0, W(f,:) = b.' / sum(b); end
end
s(logical(G.g)) = -1;
ea = nan(1, nE);  er = nan(1, nE);
for e = 1:nE
    m = G.env == e;
    ea(e) = auc(s(m), G.y(m));
    er(e) = spear(s(m), G.err(m));
end
end

function c = critOf(EA, crit)
if strcmpi(crit, 'mean'), c = mean(EA, 2, 'omitnan'); else, c = min(EA, [], 2); end
end

function v = critVec(EB, crit)
v = critOf(EB, crit);
end

function BI = makeBoot(run, env, nE, B, L)
%MAKEBOOT  run 마다 L 에폭 블록을 복원 추출 (run 길이 유지). BI.e{b,e} = 환경 e 의 표본 번호
ur = unique(run);
BI.e = cell(B, nE);
for b = 1:B
    idx = [];
    for r = ur(:).'
        ii = find(run == r);  n = numel(ii);
        nb = ceil(n / L);
        st = randi(max(n - L + 1, 1), nb, 1);
        k  = (st + (0:L-1)).';  k = k(:);  k = k(k <= n);
        idx = [idx; ii(k(1:min(n, numel(k))))]; %#ok<AGROW>
    end
    for e = 1:nE, BI.e{b,e} = idx(env(idx) == e); end
end
end

function ea = envAUCb(s, y, Be, nE)
ea = nan(1, nE);
for e = 1:nE, ii = Be{e}; ea(e) = auc(s(ii), y(ii)); end
end

function EB = bootEnv(s, y, BI, B, nE)
EB = nan(B, nE);
for b = 1:B, EB(b,:) = envAUCb(s, y, BI.e(b,:), nE); end
end

function bc = bootCrit(s, y, BI, B, crit)
bc = critOf(bootEnv(s, y, BI, B, size(BI.e, 2)), crit);
end

function c = findCombo(combos, cols)
c = [];
for i = 1:numel(combos)
    if numel(combos{i}) == numel(cols) && isequal(sort(combos{i}), sort(cols)), c = i; return; end
end
end

function printHead(ENVN)
fprintf('   %-3s %s', '', pw('조합', 48));
for e = 1:numel(ENVN), fprintf(' %s', pw(ENVN{e}, 9, true)); end
fprintf(' %s %s  | ρ(S, 오차) 환경별\n', pw('기준', 7, true), pw('SE', 6, true));
end

function printRow(tag, name, ea, cr, se, er, W)
fprintf('   %-3s %s', tag, pw(name, 48));
fprintf(' %9.3f', ea);
fprintf(' %7.3f %6.3f  |', cr, se);
fprintf(' %+.2f', er);
if size(W, 2) > 1
    fprintf('   w = %s', strjoin(arrayfun(@(v) sprintf('%.2f', v), mean(W, 1), 'uni', 0), ' / '));
end
fprintf('\n');
end

%% =====================================================================
%  그림
%% =====================================================================
function drawRho(ENVN, labA, axA, sgA, rhoS)
fg = figure('Name', 'SINDEX_COMBO : 지표별 ρ', 'Color', 'w', 'Position', [60 60 620 760]);
ax = axes('Parent', fg, 'Position', [0.32 0.06 0.55 0.86]);
M  = rhoS.' .* (-sgA(:));
imagesc(ax, M);  colormap(ax, rbmap(64));  caxis(ax, [-0.7 0.7]);
for i = 1:size(M,1)
    for j = 1:size(M,2)
        if isfinite(M(i,j)), text(ax, j, i, sprintf('%+.2f', M(i,j)), 'HorizontalAlignment', 'center', 'FontSize', 8); end
    end
end
yl = strcat(labA, ' [', axA, ']');
set(ax, 'XTick', 1:numel(ENVN), 'XTickLabel', ENVN, 'YTick', 1:numel(labA), 'YTickLabel', yl, ...
        'TickLabelInterpreter', 'none', 'FontSize', 9);
title(ax, {'지표별 ρ(지표, 오차) — 방향 맞춤', '+ = 예상 방향 (클수록 좋은 지표가 오차와 음의 상관)'}, 'FontSize', 10);
colorbar(ax);
end

function drawMode(M, ENVN, labA)
fg = figure('Name', ['SINDEX_COMBO : ' M.name], 'Color', 'w', 'Position', [100 80 1400 640]);
% (a) 개수 곡선
ax1 = axes('Parent', fg, 'Position', [0.06 0.14 0.30 0.74]);
K = [M.NC.K];  cr = [M.NC.crit];  se = [M.NC.se];
errorbar(ax1, K, cr, se, 'o-', 'LineWidth', 1.4, 'MarkerFaceColor', [0.2 0.45 0.75]);
hold(ax1, 'on');
[~, ib] = max(cr);
plot(ax1, [min(K) - 0.5, max(K) + 0.5], (cr(ib) - se(ib))*[1 1], 'k:');
plot(ax1, M.NC(M.i1).K, M.NC(M.i1).crit, 'p', 'MarkerSize', 16, 'MarkerFaceColor', [0.95 0.65 0.1], 'MarkerEdgeColor', 'k');
for i = 1:numel(M.NC)
    text(ax1, K(i) + 0.08, cr(i), strjoin(labA(M.NC(i).cols), ' + '), 'FontSize', 7, 'Rotation', 20, 'Interpreter', 'none');
end
set(ax1, 'XTick', K, 'XGrid', 'on', 'YGrid', 'on');
xlim(ax1, [min(K) - 0.5, max(K) + 0.5]);
xlabel(ax1, '지표 개수 K');  ylabel(ax1, '가장 나쁜 환경 AUC (± 부트스트랩 SE)');
title(ax1, {['(a) 개수 곡선 — ' M.name], '점선 = 최고 − SE,  ★ = 1-SE 선택'}, 'FontSize', 10);
% (b) 상위 조합의 환경별 AUC
ax2 = axes('Parent', fg, 'Position', [0.55 0.10 0.42 0.80]);
nT = min(10, numel(M.ord));
A  = M.EA(M.ord(1:nT), :);
nm = arrayfun(@(r) sprintf('%d. %s', r, strjoin(labA(M.combos{M.ord(r)}), ' + ')), 1:nT, 'uni', 0);
hb = barh(ax2, A, 'grouped');
co = [0.20 0.45 0.75; 0.90 0.55 0.15; 0.30 0.65 0.35; 0.75 0.25 0.30; 0.55 0.35 0.70];
for e = 1:numel(hb), set(hb(e), 'FaceColor', co(mod(e-1, 5) + 1, :), 'EdgeColor', 'none'); end
hold(ax2, 'on');
plot(ax2, min(A, [], 2), 1:nT, 'kd', 'MarkerSize', 5, 'MarkerFaceColor', 'k');
set(ax2, 'YDir', 'reverse', 'YTick', 1:nT, 'YTickLabel', nm, 'TickLabelInterpreter', 'none', 'FontSize', 8, 'XGrid', 'on');
xlim(ax2, [0.45 1]);
xlabel(ax2, 'AUC (데이터셋 하나 빼고 학습)');
legend(ax2, [ENVN, {'가장 나쁜 환경'}], 'Location', 'southeast');
title(ax2, '(b) 상위 조합의 환경별 AUC', 'FontSize', 10);
end

function cm = rbmap(n)
h  = floor(n/2);
up = [linspace(1, 0.80, h)', linspace(1, 0.20, h)', linspace(1, 0.20, h)'];
dn = [linspace(0.15, 1, h)', linspace(0.35, 1, h)', linspace(0.75, 1, h)'];
cm = [dn; up];
end

%% =====================================================================
%  공통 (SINDEX_SELECT 와 같음)
%% =====================================================================
function [g, txt] = gateMask(T, on, margin, k0)
n = height(T);
if ~on, g = false(n, 1);  txt = '사용 안 함'; return; end
if ismember('nsys', T.Properties.VariableNames)
    k   = 3 + T.nsys + margin;
    txt = sprintf('위성 수 < 3 + 위성군 수 + %d → 불가', margin);
else
    k   = (k0 + margin) * ones(n, 1);
    txt = sprintf('위성 수 < %d → 불가 [!] nsys 열 없음', k0 + margin);
end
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
bad = ~isfinite(X);
F = (X - rg(:,1).') ./ max(rg(:,2).' - rg(:,1).', eps);
F = min(max(F, 0), 1);
F(:, sgn < 0) = 1 - F(:, sgn < 0);
F(bad) = 0;
end

function A = auc1(x, sg, y)
s = sg * x;  bad = ~isfinite(s);
if all(bad), A = NaN; return; end
s(bad) = min(s(~bad)) - 1;
A = auc(s, y);
end

function R = spearMat(X)
k = size(X, 2);  R = eye(k);
for i = 1:k
    for j = i+1:k
        R(i,j) = spear(X(:,i), X(:,j));  R(j,i) = R(i,j);
    end
end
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

function q = lqc(X, p)
%LQC  열마다 분위수
q = nan(1, size(X, 2));
for j = 1:size(X, 2), q(j) = lq(X(:,j), p); end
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