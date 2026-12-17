function SINDEX_OBS
%SINDEX_OBS  실측(.stat) 기반 S-index 후보 지표 추출 → 학습 테이블 저장
%
%  NAGOYA_SMAP2 의 '사전예측(알마낙 + 3D 모델)' 과 달리, 수신기가 실제로 측정한
%  값(.stat)만으로 에폭별 지표를 계산한다. (교수님 피드백: 앙각 분리 DOP + 앙각 보정 C/N0)
%
%    입력 : <city>\run*\rover_<SYS>.pos.stat , rover_<SYS>.pos , 기준 궤적
%           기준 궤적 = PPC reference.csv  또는  UrbanNav *_raw.txt (SPAN-CPT, 자동 판별)
%    출력 : train_obs_<city>_<run>.csv   (SINDEX_SELECT · SINDEX_COMBO 입력)
%           sat_obs_<city>_<run>.csv     (위성 단위, SINDEX_NLOS 입력. CFG.SAT_OUT = true 일 때)
%
%  홍콩 (UrbanNav) : 받은 폴더 안에 RTKLIB 결과와 GT 를 넣는다 (출력 이름은 run1 · run2)
%    2_UrbanNav-HK-Deep-Urban-1\   rover_ALL.pos, rover_ALL.pos.stat, UrbanNav_whampoa_raw.txt
%    3_UrbanNav-HK-Harsh-Urban-1\  rover_ALL.pos, rover_ALL.pos.stat, UrbanNav_mongkok_GT_part_raw.txt
%    RTKLIB : u-blox F9P obs + 방송 궤도력, PPC 와 같은 설정 (Single, L1, G·R·E·J·C, SBAS 제외,
%             Solution Status = Residuals, 시간 GPST yyyy/mm/dd hh:mm:ss, 위경도 십진 도)
%
%  지표 (에폭별, 측위에 사용된 위성 · 앙각 > CUTOFF)
%    nsat     사용 위성 수                         (기존, 비교 기준)
%    pdop     사용 위성 전체 PDOP                  (기존, 비교 기준)
%    cnmean   C/N0 평균                            (기존, 비교 기준)
%    elmn     평균 앙각                            (참고)
%    pdoph    앙각 THETA 이상 위성만의 PDOP        (측위 불가 = PDOP_BAD)
%    rgeo     pdoph / pdop  (저앙각 의존도, ≥ 1)   (고앙각 측위 불가 = PDOP_BAD)
%    fhigh    고앙각만으로 측위 불가 (0/1)
%    cnsd     C/N0 표준편차
%    dcnsd    ΔC/N0 표준편차 (앙각 효과 제거)
%    rnlos    ΔC/N0 ≤ -K_NLOS 인 위성 비율        (NLOS 의심 비율)
%    resrms   의사거리 잔차 RMS, 자유도 보정, 앙각 보정 없음   (잉여 위성 없음 = NaN)
%    --- 앙각 관련 추가 지표 (교수님 피드백 : 저앙각 위성 + C/N0) ---
%    rresel   앙각별 잔차 비 = 저앙각 / 고앙각 위성의 정규화 잔차 RMS (모델 A 기준)
%             (반사 신호가 저앙각에 몰렸는가)
%    dcnlo    저앙각(< THETA) 위성의 ΔC/N0 평균                        (저앙각 위성의 신호 부족분)
%    pdopc    깨끗한 위성(ΔC/N0 > −K_NLOS)만의 PDOP                    (믿을 만한 위성만으로 기하 성립?)
%    wres     가중 잔차 RMS, 모델 A : σ ∝ sqrt(1 + 1/sin²el)
%             일반적인 앙각 의존 잡음 모델 (RTKLIB DGPS·RTK 오차 모델과 같은 형태)
%    wres1    가중 잔차 RMS, 모델 B : σ ∝ sqrt(1 + 1/sin el)
%             RTKLIB 단독측위(pntpos.c varerr) 가중치의 앙각 항과 같은 형태
%             wres · wres1 = sqrt( Σ(v/σ)² / (N − 3 − G) )  (정규화 RAIM 검정 통계량)
%             두 모델 모두 RTKLIB 내부 가중치 전체와는 다르다 (궤도·대기 모델 분산 미반영).
%             어느 모델을 쓸지는 SINDEX_TRAIN 의 LORO 비교로 정한다.
%    --- 12/14 세미나 추가 지표 (교수님 피드백 : 앙각 분포 · 고앙각 C/N0 · 수평 기하) ---
%    hdop     사용 위성 전체 HDOP                  (UGV 는 수평 오차가 기준)
%    nhigh    앙각 THETA 이상 위성 수              (머리 위 하늘이 열려 있는가)
%    rlow     앙각 THETA 미만 위성 비율            (저앙각 위성이 얼마나 잡히는가)
%    dchi     고앙각(≥ THETA) 위성의 ΔC/N0 평균   (고앙각인데 신호가 약하면 나무·구조물 차폐)
%    azgap    가장 큰 방위각 공백 [deg]            (도로 방향으로만 위성이 보이는 협곡 구조)
%    nsys     측위에 쓰인 위성군(시계) 수           (지표 아님 : 위성 수 관문 k = 3 + nsys 용,
%             QZSS_SHARE_CLOCK = true 이면 QZSS 는 GPS 와 같은 시계로 셈)
%    err      기준 궤적 대비 수평 오차 [m]         (errMax 초과 = Inf)
%
%  ΔC/N0 = C/N0 − [T(el) + 오프셋]
%    T(el)  : Meng et al. (2026) 개활 템플릿 (NAGOYA_SMAP2 와 같은 상수)
%    오프셋 : 수신기·안테나 차이 보정. 앙각 ≥ OFFSET_EL 위성의 (C/N0 − T) 중앙값,
%             위성군별. 오차 라벨은 쓰지 않으므로 정보 누출 없음.
%
%  ※ RTKLIB .stat 의 $SAT 는 측위에 사용된 위성만 기록하므로
%    R_used(사용/추적 비율)는 여기서 계산하지 않는다 (RINEX obs 필요).
%  ※ RTKLIB 후처리 시 Positioning Mode = Single, Output > Solution Status = 'Residuals'
%    로 해야 $SAT 가 나오고 resp 가 단독측위 잔차가 된다.
%  ※ 측위 해가 없는 에폭 (RTKLIB 카이제곱·GDOP 검증 실패 등)은 학습 표에 들어가지 않는다.
%    불가용 라벨은 오차 > errMax 인 에폭에만 붙는다. 결과는 '해가 출력된 에폭 기준'.
%  ※ 기준 궤적이 없는 에폭 (GT 범위 밖, GT 품질 Q > GT_QMAX, GT 간격 > GT_MAXGAP)도 라벨이 없으므로 제외.
%
%  실행 :  >> SINDEX_OBS      (CITY 를 바꿔 도시별로 한 번씩)
% =========================================================================

%% ===================== [설정] =========================================
CITY = 'nagoya';                   % 'nagoya' / 'tokyo' / 'hongkong'

CFG.city     = CITY;
CFG.runs     = {};                    % 비우면 run* 폴더 자동 탐색
CFG.runName  = {};                    % 출력 이름 (비우면 폴더 이름 그대로)
switch CITY
    case {'nagoya', 'tokyo'}
        CFG.baseDir = fullfile('C:\Users\chris\OneDrive\바탕 화면\PPC-Dataset', CITY);
    case 'hongkong'
        % 받은 폴더를 그대로 run 으로 사용 (RTKLIB 결과 · GT 를 각 폴더 안에 넣는다)
        CFG.baseDir = 'C:\Users\chris\OneDrive\바탕 화면\Honkong_dataset';
        CFG.runs    = {'2_UrbanNav-HK-Deep-Urban-1', '3_UrbanNav-HK-Harsh-Urban-1'};
        CFG.runName = {'run1', 'run2'};   % → train_obs_hongkong_run1.csv (Whampoa), run2 (Mongkok)
    otherwise
        error('CITY 를 확인하세요: %s', CITY);
end
SYS = 'ALL';                          % RTKLIB 처리 위성군 : 'ALL' (G·R·E·J·C) / 'GREJ' / 'GEJ'
CFG.posName  = sprintf('rover_%s.pos', SYS);         % .stat 에 들어 있는 위성군이 그대로 지표에 쓰임
CFG.statName = sprintf('rover_%s.pos.stat', SYS);
CFG.gtName   = {'reference.csv', '*GT*raw*.txt', '*_raw.txt'};   % 앞에서부터 찾음 (UrbanNav GT 는 이름 그대로 둬도 됨)
CFG.GT_SHIFT = 0;                     % [s] 기준 궤적 시각 보정. GT 가 UTC 면 +18 (실행 시 자동 점검 메시지 확인)
CFG.GT_QMAX  = 4;                     % UrbanNav GT 품질 Q (1 = 최상 ~ 6) 상한. 넘는 GT 에폭은 버림 (SINDEX_NMEA 와 같음)
                                      % PPC reference.csv 에는 Q 열이 없어 영향 없음
CFG.GT_MAXGAP = 1.5;                  % [s] GT 표본 사이가 이보다 벌어지면 그 사이는 보간하지 않음 (오차 라벨 없음)
CFG.LEAP_SEC = 18;
CFG.QZSS_SHARE_CLOCK = true;
CFG.SAT_OUT  = true;                  % true = 위성 단위 표 sat_obs_<city>_<run>.csv 도 저장 (SINDEX_NLOS 입력)

CFG.CUTOFF    = 0;                    % [deg] 위성 앙각 하한 — RTKLIB Elevation Mask 와 반드시 같은 값
CFG.THETA     = 30;                   % [deg] 고앙각 기준 (15 / 30 / 45 로 바꿔 비교)
CFG.K_NLOS    = 5;                    % [dB]  ΔC/N0 ≤ -K 이면 NLOS 의심 (3 / 5 / 7 비교)
CFG.PDOP_BAD  = 20;                   % 측위 불가 · PDOP 상한
CFG.OFFSET_EL = 60;                   % [deg] 템플릿 오프셋 보정에 쓰는 고앙각 위성
CFG.OFFSET_FROM = '';                 % '' = 이 도시 데이터로 오프셋 계산 후 cn0_offset_<city>.mat 저장
                                      % 'nagoya' = 나고야에서 구한 오프셋 사용 (PPC 는 두 도시 같은 수신기)
CFG.GLO_FACT  = 1.0;                  % GLONASS 잡음 계수 (wres · wres1). RTKLIB 은 1.5, 1.0 = 미반영

CFG.DT       = 1.0;                   % [s] 에폭 솎기 (자기상관 완화)
CFG.SMOOTH_S = 0;                     % [s] 과거 이동평균 창 (0 = 끔). 실시간 가정 → 과거만 사용
CFG.POS_GAP  = 0.5;                   % [s] 측위 해 시각 매칭 허용
CFG.errMax   = 200;                   % [m] 초과 오차는 Inf (불가용 라벨로만 사용)

FEAT = {'nsat','pdop','cnmean','elmn','pdoph','rgeo','fhigh','cnsd','dcnsd','rnlos','resrms', ...
        'rresel','dcnlo','pdopc','wres','wres1','hdop','nhigh','rlow','dchi','azgap','nsys'};
%  nsys : 측위에 쓰인 위성군(시계) 수. 지표가 아니라 SINDEX_SELECT 의 위성 수 관문 k = 3 + nsys 에 씀

%% =====================================================================
t0 = tic;
fprintf('%s\n SINDEX_OBS   실측 S-index 지표 추출  (%s, %s,  θ = %g°,  K = %g dB,  GLO 계수 %.1f)\n%s\n', ...
        repmat('=',1,72), CITY, SYS, CFG.THETA, CFG.K_NLOS, CFG.GLO_FACT, repmat('=',1,72));
runs = CFG.runs;
if isempty(runs)
    d = dir(fullfile(CFG.baseDir, 'run*'));  d = d([d.isdir]);  runs = {d.name};
end
if isempty(runs), error('run 폴더가 없습니다: %s', CFG.baseDir); end
rname = CFG.runName;
if numel(rname) ~= numel(runs), rname = runs; end
checkInputs(CFG, runs);                                  % 빠진 파일을 한 번에 알려 줌

%% ---------- 1) .stat 읽기 + 솎기 ----------
ST = cell(numel(runs), 1);
for i = 1:numel(runs)
    sp = fullfile(CFG.baseDir, runs{i}, CFG.statName);
    if exist(sp, 'file') ~= 2, error('.stat 파일이 없습니다: %s', sp); end
    S = readStatSat2(sp);
    elMin = min(S.el);
    if elMin < CFG.CUTOFF - 0.5
        fprintf(2, ' [!] %s : .stat 에 앙각 %.1f° 위성이 있습니다. RTKLIB 마스크가 CUTOFF(%g°)보다 낮습니다.\n', ...
                rname{i}, elMin, CFG.CUTOFF);
    elseif elMin > CFG.CUTOFF + 3
        fprintf(' [i] %s : .stat 최저 앙각 %.1f° — RTKLIB 마스크가 CUTOFF(%g°)보다 높을 수 있습니다.\n', ...
                rname{i}, elMin, CFG.CUTOFF);
    end
    keep = S.el >= CFG.CUTOFF & abs(S.tow - CFG.DT*round(S.tow/CFG.DT)) < 0.02;
    S = subsetS(S, keep);
    S.T = tmplCN0(S);
    ST{i} = S;
    fprintf(' %-6s  $SAT %d행 (솎은 뒤)  위성군 : %s\n', rname{i}, numel(S.tow), ...
            strjoin(arrayfun(@(c) sprintf('%c %d기', c, numel(unique(S.prn(S.sys == c)))), unique(S.sys)', 'uni', 0), ', '));
end

%% ---------- 2) 템플릿 오프셋 (수신기·안테나 차이, 오차 라벨 미사용) ----------
allSys = cellfun(@(S) S.sys(:).', ST, 'uni', 0);
sysL   = unique([allSys{:}]);
if ~isempty(CFG.OFFSET_FROM)
    % 같은 수신기면 오프셋은 수신기 고유값 → 다른 도시(학습 도시)에서 구한 값을 그대로 쓴다.
    % 도심에서 다시 구하면 고앙각 위성도 차폐·감쇠돼 오프셋이 환경에 오염된다.
    src = sprintf('cn0_offset_%s.mat', CFG.OFFSET_FROM);
    if exist(src, 'file') ~= 2
        error('오프셋 파일이 없습니다: %s  (먼저 CITY = ''%s'', OFFSET_FROM = '''' 로 실행)', src, CFG.OFFSET_FROM);
    end
    L = load(src, 'OFF');  OFF = L.OFF;
    fprintf('\n 개활 템플릿 오프셋 : %s 에서 불러옴 (같은 수신기 가정)\n', src);
    for s = sysL
        if ~isfield(OFF, s)
            OFF.(s) = 0;
            fprintf('   %c : 저장된 값 없음 → 오프셋 0\n', s);
        else
            fprintf('   %c : %+.2f dB\n', s, OFF.(s));
        end
    end
else
    OFF = struct();
    fprintf('\n 개활 템플릿 오프셋 : 앙각 ≥ %g° 위성의 (C/N0 − T) 중앙값\n', CFG.OFFSET_EL);
    for s = sysL
        r = [];
        for i = 1:numel(ST)
            m = ST{i}.sys == s & ST{i}.el >= CFG.OFFSET_EL;
            r = [r; ST{i}.snr(m) - ST{i}.T(m)]; %#ok<AGROW>
        end
        if numel(r) < 100
            OFF.(s) = 0;
            fprintf('   %c : 표본 %d개로 부족 → 오프셋 0\n', s, numel(r));
        else
            OFF.(s) = median(r);
            fprintf('   %c : %+.2f dB  (n = %d)\n', s, OFF.(s), numel(r));
        end
    end
    save(sprintf('cn0_offset_%s.mat', CITY), 'OFF');
    fprintf('   저장 : cn0_offset_%s.mat\n', CITY);
end
for i = 1:numel(ST)
    o = zeros(size(ST{i}.snr));
    for s = sysL, o(ST{i}.sys == s) = OFF.(s); end
    ST{i}.dcn = ST{i}.snr - ST{i}.T - o;
end

%% ---------- 3) run 별 에폭 지표 + 오차 라벨 ----------
ALL = [];
for i = 1:numel(runs)
    runDir = fullfile(CFG.baseDir, runs{i});
    gtFile = findGT(runDir, CFG.gtName);
    [gtow, glat, glon, ghgt] = readGT(gtFile, CFG.GT_QMAX);
    gtow = gtow + CFG.GT_SHIFT;
    [p_tow, p_lat, p_lon, ~, p_hgt] = readPos(fullfile(runDir, CFG.posName), CFG.LEAP_SEC);
    [gla, glo] = gtInterp(gtow, glat, glon, p_tow, CFG.GT_MAXGAP);
    p_err = hav(p_lat, p_lon, gla, glo);                 % GT 없는 시각 = NaN (학습 표에서 제외)
    gtCheck(rname{i}, gtFile, gtow, glat, glon, p_tow, p_lat, p_lon, p_err, CFG.LEAP_SEC, CFG.GT_MAXGAP);

    S   = ST{i};
    clk = S.sys;  if CFG.QZSS_SHARE_CLOCK, clk(clk == 'J') = 'G'; end
    [ut, ~, g] = unique(round(S.tow*100)/100);
    rows = accumarray(g, (1:numel(g))', [], @(v) {v});
    nE = numel(ut);
    X  = nan(nE, numel(FEAT));
    for e = 1:nE
        X(e,:) = epochFeat(rows{e}, S, clk, CFG);
    end
    if CFG.SMOOTH_S > 0
        k = max(1, round(CFG.SMOOTH_S / CFG.DT));
        X = movmean(X, [k-1 0], 1, 'omitnan');            % 과거 k 에폭만 (실시간)
    end

    err = nan(nE, 1);  in = nan(nE, 1);  use = false(nE, 1);
    if numel(p_tow) >= 2
        in  = interp1(p_tow, (1:numel(p_tow))', ut, 'nearest', NaN);
        ok  = isfinite(in);
        dtt = inf(nE, 1);  dtt(ok) = abs(p_tow(in(ok)) - ut(ok));
        use = dtt <= CFG.POS_GAP;
        err(use) = p_err(in(use));
    end
    err(err > CFG.errMax) = Inf;
    [lat, lon] = gtInterp(gtow, glat, glon, ut, CFG.GT_MAXGAP);
    err(isnan(lat)) = NaN;                               % GT 없는 에폭은 라벨 없음 (불가용 아님)
    keepE = ~isnan(err);                                 % 기준 궤적·측위 해 없는 에폭 제외 (Inf 는 유지)
    n = nnz(keepE);

    % 제외 내역 (참고) : $SAT 은 있는데 측위 해 / 기준 궤적이 없는 에폭
    noGT  = isnan(lat);
    noSol = isnan(err) & ~noGT;
    % $SAT 자체가 없는 에폭 (해가 아예 안 나온 에폭)은 ut 에도 없으므로,
    % 관측 구간 안의 기준 궤적 에폭(DT 격자) 수와 비교해 표에 남은 비율을 본다
    gOn = abs(gtow - CFG.DT*round(gtow/CFG.DT)) < 0.02 & gtow >= min(ut) & gtow <= max(ut);
    nGT = numel(unique(round(gtow(gOn)/CFG.DT)));

    Tm = table(repmat(string(CITY), n, 1), repmat(string(rname{i}), n, 1), ut(keepE), lat(keepE), lon(keepE), ...
               'VariableNames', {'city','run','tow','lat','lon'});
    Ti = [Tm, array2table(X(keepE,:), 'VariableNames', FEAT), table(err(keepE), 'VariableNames', {'err'})];
    fn = sprintf('train_obs_%s_%s.csv', CITY, rname{i});
    writetable(Ti, fn);

    ef = isfinite(Ti.err);
    fprintf('\n [%s]  에폭 %d  (오차 > %g m : %d),  고앙각 측위 불가 %.1f%%,  오차 중앙 %.2f m\n', ...
            rname{i}, n, CFG.errMax, nnz(isinf(Ti.err)), 100*mean(Ti.fhigh), median(Ti.err(ef)));
    fprintf('   제외 : 측위 해 없음 %d,  기준 궤적 없음 %d  |  관측 구간 기준 궤적 에폭 대비 표 %.1f%%\n', ...
            nnz(noSol), nnz(noGT), 100*n/max(nGT, 1));
    fprintf('   잉여 위성 없음 (wres = NaN) %.1f%%\n', 100*mean(isnan(Ti.wres)));
    fprintf('   저장 : %s\n', fn);
    if CFG.SAT_OUT
        satOut(CITY, rname{i}, S, clk, g, ut, keepE, in, use, p_lat, p_lon, p_hgt, gtow, glat, glon, ghgt, err, CFG);
    end
    ALL = [ALL; Ti]; %#ok<AGROW>
end

%% ---------- 4) 부호 점검 : 지표별 Spearman ρ(지표, 오차) ----------
fprintf('\n%s\n 지표별 Spearman ρ(지표, 오차)   (음수 = 클수록 좋음, run 마다 부호가 같은지 확인)\n%s\n', ...
        repmat('-',1,72), repmat('-',1,72));
fprintf('   %-8s', '지표');
for i = 1:numel(runs), fprintf(' %7s', rname{i}); end
fprintf(' %7s\n', '전체');
for k = 1:numel(FEAT)
    fprintf('   %-8s', FEAT{k});
    for i = 1:numel(runs)
        m = ALL.run == rname{i} & isfinite(ALL.err);
        fprintf(' %+7.3f', spear(ALL.(FEAT{k})(m), ALL.err(m)));
    end
    m = isfinite(ALL.err);
    fprintf(' %+7.3f\n', spear(ALL.(FEAT{k})(m), ALL.err(m)));
end
fprintf('\n 소요 %.1f초\n%s\n', toc(t0), repmat('=',1,72));
end

%% =====================================================================
%  에폭 지표
%% =====================================================================
function f = epochFeat(s, S, clk, CFG)
% 순서 : nsat pdop cnmean elmn pdoph rgeo fhigh cnsd dcnsd rnlos resrms rresel dcnlo pdopc wres wres1
%        hdop nhigh rlow dchi azgap nsys
el = S.el(s);  az = S.az(s);  c = clk(s);
cn = S.snr(s); dc = S.dcn(s); rp = S.resp(s);
n    = numel(s);
nsys = numel(unique(c));
[pA, hA] = pdopMulti(az, el, c, CFG);                   % PDOP · HDOP (측위에 쓰인 위성)
h  = el >= CFG.THETA;
pH = pdopMulti(az(h), el(h), c(h), CFG);
fh = pH >= CFG.PDOP_BAD;
if fh, rg = CFG.PDOP_BAD; else, rg = pH / pA; end
if n >= 2, sd = std(cn);  dsd = std(dc); else, sd = NaN;  dsd = NaN; end
dof = n - (3 + nsys);                                    % 미지수 = 위치 3 + 위성군별 시계
if dof > 0, rr = sqrt(sum(rp.^2) / dof); else, rr = NaN; end
% ---- 앙각별 잡음 크기 (상대값) ----
fs  = ones(size(el));  fs(c == 'R') = CFG.GLO_FACT;     % 위성군 계수 (기본 1.0 = 미반영)
sel = sind(max(el, 1));                                  % 1° 미만은 1° 로 (0 으로 나누기 방지)
sgA = fs .* sqrt(1 + 1 ./ sel.^2);                       % 모델 A : 1/sin²el
sgB = fs .* sqrt(1 + 1 ./ sel);                          % 모델 B : 1/sin el (RTKLIB 단독측위 앙각 항 형태)
vn  = rp ./ sgA;                                         % 정규화 잔차 (모델 A)
vn1 = rp ./ sgB;                                         % 정규화 잔차 (모델 B)
% ---- 앙각 관련 추가 지표 ----
lo = el < CFG.THETA;  hi = ~lo;
if any(lo) && any(hi)
    rre = sqrt(mean(vn(lo).^2)) / max(sqrt(mean(vn(hi).^2)), 1e-3);
else
    rre = NaN;                                           % 한쪽 앙각대에 위성이 없음
end
if any(lo), dcl = mean(dc(lo)); else, dcl = NaN; end     % 저앙각 위성 없음 = 값 없음 (학습 시 최악 처리)
cl  = dc > -CFG.K_NLOS;
pC  = pdopMulti(az(cl), el(cl), c(cl), CFG);
if dof > 0
    wr  = sqrt(sum(vn.^2)  / dof);                       % wres  (모델 A)
    wr1 = sqrt(sum(vn1.^2) / dof);                       % wres1 (모델 B)
else
    wr  = NaN;  wr1 = NaN;                               % 잉여 위성 없음
end
% ---- 12/14 추가 지표 : 앙각 분포 · 고앙각 C/N0 · 방위각 공백 ----
nhi = nnz(hi);                                           % 고앙각 위성 수
rlo = mean(lo);                                          % 저앙각 위성 비율
if any(hi), dch = mean(dc(hi)); else, dch = NaN; end     % 고앙각 위성 없음 = 값 없음 (학습 시 최악 처리)
azg = azGap(az);
f = [n, pA, mean(cn), mean(el), pH, rg, double(fh), sd, dsd, mean(dc <= -CFG.K_NLOS), rr, rre, dcl, pC, wr, wr1, ...
     hA, nhi, rlo, dch, azg, nsys];
end

function g = azGap(az)
%AZGAP  가장 큰 방위각 공백 [deg]. 위성이 1개 이하면 360
a = sort(mod(az(:), 360));
if numel(a) < 2, g = 360; return; end
g = max([diff(a); a(1) + 360 - a(end)]);
end

function T = tmplCN0(S)
%TMPLCN0  Meng et al. (2026) 개활 템플릿 T(θ) = a0·exp(−θ/a1) + a2  (NAGOYA_SMAP2 와 같은 상수)
n = numel(S.el);
A = repmat([-20.5 32.8 49.8], n, 1);                     % GPS · QZSS(GPS 대체)
mE = S.sys == 'E';
A(mE,:) = repmat([-19.9 38.3 50.7], nnz(mE), 1);
isC  = S.sys == 'C';
igso = isC & ismember(S.prn, [1:10 13 16 38 39 40 56 59:63]);
A(igso,:)        = repmat([-20.1 49.6 52.0], nnz(igso), 1);
A(isC & ~igso,:) = repmat([-25.5 18.5 49.9], nnz(isC & ~igso), 1);
th = min(max(S.el, 0), 80);              % Meng 적합 범위는 10~80°, 0~10° 는 같은 식으로 외삽
T  = A(:,1) .* exp(-th ./ A(:,2)) + A(:,3);
end

%% =====================================================================
%  입출력 (NAGOYA_SMAP2 와 같은 형식)
%% =====================================================================
function S = readStatSat2(statPath)
%READSTATSAT2  RTKLIB .stat 의 $SAT (L1) : sys, prn, tow, az, el, snr, resp
%   $SAT,week,tow,sat,frq,az,el,resp,resc,vsat,snr,...
fid = fopen(statPath, 'r');
raw = textscan(fid, '%s', 'Delimiter', '\n', 'Whitespace', '');
fclose(fid);
Lr = raw{1};  Lr = Lr(strncmp(Lr, '$SAT', 4));  Lr = strrep(Lr, char(13), '');
if isempty(Lr)
    error('$SAT 레코드가 없습니다 (RTKLIB Solution Status = Residuals 확인): %s', statPath);
end
Sc = textscan(sprintf('%s\n', Lr{:}), '%*s %f %f %s %f %f %f %f %f %f %f %*[^\n]', 'Delimiter', ',');
nR = min(cellfun(@numel, Sc([2 3 4 5 6 7 10])));
tow = Sc{2}(1:nR);  sat = Sc{3}(1:nR);  frq = Sc{4}(1:nR);
az  = Sc{5}(1:nR);  el  = Sc{6}(1:nR);  resp = Sc{7}(1:nR);  snr = Sc{10}(1:nR);
keep = frq == 1 & isfinite(az) & isfinite(el) & isfinite(snr) & snr > 0 & isfinite(resp);
sat = sat(keep);
S.sys  = cellfun(@(s) upper(s(1)), sat);
S.prn  = cellfun(@(s) str2double(s(2:end)), sat);
S.tow  = tow(keep);  S.az = az(keep);  S.el = el(keep);
S.snr  = snr(keep);  S.resp = resp(keep);
m = ismember(S.sys, 'GREJC');                            % SBAS 등은 템플릿 · 시계 모델이 없어 제외
if ~all(m)
    fprintf(' [i] %s : G·R·E·J·C 외 위성 %d행 제외 (SBAS 등)\n', statPath, nnz(~m));
    S = subsetS(S, m);
end
end

function S = subsetS(S, m)
fn = fieldnames(S);
for k = 1:numel(fn), S.(fn{k}) = S.(fn{k})(m); end
end

function checkInputs(CFG, runs)
%CHECKINPUTS  run 마다 필요한 파일이 있는지 먼저 확인하고, 빠진 것을 모두 모아 알려 준다
miss = {};
for i = 1:numel(runs)
    rd = fullfile(CFG.baseDir, runs{i});
    if exist(rd, 'dir') ~= 7, miss{end+1} = sprintf('  %s : 폴더 없음', rd); continue; end %#ok<AGROW>
    if exist(fullfile(rd, CFG.posName), 'file') ~= 2
        miss{end+1} = sprintf('  %s : %s 없음 (RTKLIB 결과)', runs{i}, CFG.posName); %#ok<AGROW>
    end
    if exist(fullfile(rd, CFG.statName), 'file') ~= 2
        miss{end+1} = sprintf('  %s : %s 없음 (RTKLIB Solution Status = Residuals)', runs{i}, CFG.statName); %#ok<AGROW>
    end
    nm = CFG.gtName;  if ischar(nm), nm = {nm}; end
    if ~any(cellfun(@(g) ~isempty(dir(fullfile(rd, g))), nm))
        miss{end+1} = sprintf('  %s : 기준 궤적 없음 (%s)', runs{i}, strjoin(nm, ' / ')); %#ok<AGROW>
    end
end
if ~isempty(miss)
    error('입력 파일이 준비되지 않았습니다 (%s)\n%s', CFG.baseDir, strjoin(miss, '\n'));
end
end

function fn = findGT(runDir, names)
%FINDGT  run 폴더에서 기준 궤적 파일 찾기 (names 순서대로, 와일드카드 가능)
if ischar(names), names = {names}; end
for k = 1:numel(names)
    d = dir(fullfile(runDir, names{k}));
    if ~isempty(d), fn = fullfile(runDir, d(1).name); return; end
end
error('기준 궤적 파일이 없습니다: %s  (찾은 이름 : %s)', runDir, strjoin(names, ', '));
end

function [tow, lat, lon, hgt] = readGT(fn, qmax)
%READGT  기준 궤적 : PPC reference.csv (1열 TOW, 3열 위도, 4열 경도, 높이 = 이름에 height · ellip 이 든 열)
%                    또는 UrbanNav *_raw.txt (NovAtel SPAN-CPT) — 확장자로 구분
%   qmax : UrbanNav 품질 Q 상한 (Q > qmax 인 GT 에폭은 버림)
%   hgt  : 타원체고 [m] (위성 단위 잔차 라벨에 사용. RTKLIB .pos 높이도 타원체고)
[~, ~, ext] = fileparts(fn);
if strcmpi(ext, '.csv')
    G = readtable(fn, 'VariableNamingRule', 'preserve');
    tow = G{:,1};  lat = G{:,3};  lon = G{:,4};
    vn = G.Properties.VariableNames;
    ih = find(contains(lower(vn), {'height', 'ellip'}), 1);
    if isempty(ih), ih = min(5, numel(vn)); end
    hgt = G{:, ih};
    fprintf('        GT 높이 : %d번째 열 ''%s''  (타원체고여야 함)\n', ih, vn{ih});
    q = ones(size(tow));
else
    [tow, lat, lon, q, hgt] = readGTUrbanNav(fn);
end
bq = q > qmax;
if any(bq)
    fprintf('        GT 품질 Q > %g 인 %d행 (%.1f%%) 제외\n', qmax, nnz(bq), 100*mean(bq));
end
ok = ~bq & isfinite(tow) & isfinite(lat) & isfinite(lon) & abs(lat) <= 90 & abs(lon) <= 180;
tow = tow(ok);  lat = lat(ok);  lon = lon(ok);  hgt = hgt(ok);
[tow, iu] = unique(tow);  lat = lat(iu);  lon = lon(iu);  hgt = hgt(iu);
end

function [tow, lat, lon, q, hgt] = readGTUrbanNav(fn)
%READGTURBANNAV  UrbanNav HK 기준 궤적 텍스트 (SPAN-CPT, 1 Hz). 숫자로 시작하는 줄만 읽는다.
%   열 : UTCTime  Week  GPSTime(TOW)  위도  경도  타원체고 ...  Q (마지막 열, 1 ~ 6)
%   위경도가 '도 분 초' (3열씩) 인지 십진 도인지는 값으로 자동 판별
txt  = fileread(fn);
L    = regexp(txt, '\r?\n', 'split');
rows = {};  nc = [];
for k = 1:numel(L)
    s = strtrim(L{k});
    if isempty(s) || ~any(s(1) == '0123456789-+.'), continue; end
    v = sscanf(strrep(s, ',', ' '), '%f').';
    if numel(v) >= 5, rows{end+1} = v;  nc(end+1) = numel(v); end %#ok<AGROW>
end
if isempty(rows), error('GT 에서 숫자 줄을 찾지 못했습니다: %s', fn); end
n0 = mode(nc);
M  = cell2mat(rows(nc == n0).');
wk = M(:,2);  tow = M(:,3);
if ~(all(wk > 1000 & wk < 4000) && all(tow >= 0 & tow < 604800))
    error(['GT 열 순서를 알 수 없습니다 (2열 = GPS week, 3열 = TOW 로 가정).\n' ...
           '  파일 : %s\n  첫 줄 숫자 : %s'], fn, mat2str(M(1,:), 10));
end
isInt = @(x) all(abs(x - round(x)) < 1e-9);
if n0 >= 9 && isInt(M(:,4)) && isInt(M(:,5)) && all(M(:,5) >= 0 & M(:,5) < 60) ...
        && all(M(:,6) >= 0 & M(:,6) < 60) && isInt(M(:,7)) && isInt(M(:,8))
    lat = dms2deg(M(:,4:6));  lon = dms2deg(M(:,7:9));  fmt = '도 분 초';
    hgt = M(:,10);                                       % H-Ell (타원체고)
else
    lat = M(:,4);  lon = M(:,5);  fmt = '십진 도';
    hgt = M(:,6);
end
q = M(:, end);
if ~(isInt(q) && all(q >= 0 & q <= 9)), q = ones(size(tow)); end   % 품질 열이 없으면 모두 1
[~, nm, ex] = fileparts(fn);
fprintf('   GT : %s%s  (UrbanNav, 위경도 %s, %d행, week %d, TOW %.0f ~ %.0f, 첫 점 %.6f, %.6f)\n', ...
        nm, ex, fmt, size(M,1), wk(1), min(tow), max(tow), lat(1), lon(1));
end

function d = dms2deg(D)
sg = sign(D(:,1));  sg(sg == 0) = 1;
d  = sg .* (abs(D(:,1)) + D(:,2)/60 + D(:,3)/3600);
end

function gtCheck(run, gtFile, gtow, glat, glon, ptow, plat, plon, perr, leap, maxGap)
%GTCHECK  기준 궤적과 측위 해의 시간 겹침 · 시간계(GPST/UTC) 점검
[~, nm, ex] = fileparts(gtFile);
nOv = nnz(isfinite(perr));
if nOv == 0
    error(['%s : 기준 궤적(%s%s, TOW %.0f~%.0f)과 측위 해(TOW %.0f~%.0f)의 시간이 겹치지 않습니다.\n' ...
           '  GT 시간 열 · GPS week · CFG.GT_SHIFT 를 확인하세요.'], run, nm, ex, min(gtow), max(gtow), min(ptow), max(ptow));
end
lags = [0, leap, -leap];  md = nan(1, 3);
for k = 1:3
    [la, lo] = gtInterp(gtow + lags(k), glat, glon, ptow, maxGap);
    e = hav(plat, plon, la, lo);
    md(k) = median(e(isfinite(e)));
end
[mb, kb] = min(md);
fprintf('   %s : 기준 궤적 %s%s, 겹치는 측위 해 %d / %d 에폭, 오차 중앙 %.2f m\n', run, nm, ex, nOv, numel(ptow), md(1));
if nOv < 0.9 * numel(ptow)
    fprintf('   [i] GT 가 측위 구간의 %.0f%% 만 덮음 (GT TOW %.0f ~ %.0f, 측위 해 TOW %.0f ~ %.0f) → 나머지 에폭은 표에서 제외\n', ...
            100*nOv/numel(ptow), min(gtow), max(gtow), min(ptow), max(ptow));
end
if kb ~= 1 && mb < 0.5 * md(1)
    fprintf(2, ['   [!] GT 시각을 %+d s 옮기면 오차 중앙값 %.1f m → %.1f m.  GT 가 UTC 일 수 있음\n' ...
                '       → CFG.GT_SHIFT = %+d 로 다시 실행하세요.\n'], lags(kb), md(1), mb, lags(kb) + 0);
end
end

function [tow, lat, lon, tsys, hgt] = readPos(fn, leap)
fid = fopen(fn, 'r');
hdr = {};
while true
    pos0 = ftell(fid);  ln = fgetl(fid);
    if ~ischar(ln), break; end
    if startsWith(strtrim(ln), '%'), hdr{end+1} = ln; else, fseek(fid, pos0, 'bof'); break; end %#ok<AGROW>
end
C = textscan(fid, '%f/%f/%f %f:%f:%f %f %f %f %*[^\n]', 'CommentStyle', '%');
fclose(fid);
tsys = 'GPST';
if ~isempty(hdr)
    h = upper(hdr{end});
    if contains(h, 'GPST'), tsys = 'GPST';
    elseif contains(h, 'UTC'), tsys = 'UTC';
    elseif contains(h, 'JST'), tsys = 'JST';
    end
end
t = datetime(C{1}, C{2}, C{3}, C{4}, C{5}, C{6});
secs = seconds(t - datetime(1980,1,6));
switch tsys
    case 'UTC', secs = secs + leap;
    case 'JST', secs = secs - 9*3600 + leap;
end
tow = mod(secs, 604800);
lat = C{7};  lon = C{8};  hgt = C{9};
ok = isfinite(tow) & isfinite(lat) & isfinite(lon);
tow = tow(ok);  lat = lat(ok);  lon = lon(ok);  hgt = hgt(ok);
[tow, iu] = unique(tow);  lat = lat(iu);  lon = lon(iu);  hgt = hgt(iu);
end

%% =====================================================================
%  계산 (NAGOYA_SMAP2 에서 그대로 가져옴)
%% =====================================================================
function [p, hd] = pdopMulti(az, el, clk, CFG)
%PDOPMULTI  위성군별 수신기 시계를 둔 PDOP (두 번째 출력 = HDOP). 측위 불가면 PDOP_BAD.
p = CFG.PDOP_BAD;  hd = CFG.PDOP_BAD;
if isempty(el), return; end
[~, ~, ic] = unique(clk(:));
ns = max(ic);
if numel(el) < 3 + ns, return; end
a = deg2rad(az(:));  e = deg2rad(el(:));
Gm = [-cos(e).*sin(a), -cos(e).*cos(a), -sin(e), full(sparse(1:numel(ic), ic, 1, numel(ic), ns))];
N = Gm.'*Gm;
if rcond(N) < 1e-12, return; end
d = diag(N \ eye(size(N,1)));
if all(isfinite(d(1:3))) && all(d(1:3) > 0)
    p  = min(sqrt(sum(d(1:3))), CFG.PDOP_BAD);
    hd = min(sqrt(d(1) + d(2)), CFG.PDOP_BAD);          % 열 순서 = 동 · 북 · 상
end
end

function d = hav(la1, lo1, la2, lo2)
%HAV  두 점 사이 거리 [m]. 입력이 NaN 이면 NaN
%   (min(1, NaN) = 1 이라 예전 식은 GT 없는 에폭을 20,015 km 로 계산 → 불가용 라벨로 섞였음)
Re = 6371000;
dla = deg2rad(la2-la1);  dlo = deg2rad(lo2-lo1);
a = sin(dla/2).^2 + cos(deg2rad(la1)).*cos(deg2rad(la2)).*sin(dlo/2).^2;
s = sqrt(a);  s(s > 1) = 1;                              % NaN 은 그대로 둠
d = 2*Re*asin(s);
end

function [la, lo, hg] = gtInterp(gtow, glat, glon, t, maxGap, ghgt)
%GTINTERP  기준 궤적 선형 보간. GT 범위 밖, 또는 GT 표본 간격 > maxGap 인 구간 안이면 NaN
%   ghgt (선택) : 높이도 같은 방식으로 보간
la = interp1(gtow, glat, t, 'linear', NaN);
lo = interp1(gtow, glon, t, 'linear', NaN);
if nargin >= 6, hg = interp1(gtow, ghgt, t, 'linear', NaN); else, hg = []; end
if numel(gtow) < 2, return; end
gtow = gtow(:);  tt = t(:);  ix = (1:numel(gtow))';
ip = interp1(gtow, ix, tt, 'previous', NaN);             % t 직전 GT 표본
in = interp1(gtow, ix, tt, 'next', NaN);                 % t 직후 GT 표본
ok = isfinite(ip) & isfinite(in);
gap = zeros(size(tt));  dn = inf(size(tt));
gap(ok) = gtow(in(ok)) - gtow(ip(ok));
dn(ok)  = min(tt(ok) - gtow(ip(ok)), gtow(in(ok)) - tt(ok));   % 가장 가까운 GT 표본까지 [s]
bad = reshape(ok & gap > maxGap & dn > 1e-3, size(t));   % GT 표본과 같은 시각이면 그대로 사용
la(bad) = NaN;  lo(bad) = NaN;
if ~isempty(hg), hg(bad) = NaN; end
end

function satOut(city, run, S, clk, g, ut, keepE, in, use, plat, plon, phgt, gtow, glat, glon, ghgt, err, CFG)
%SATOUT  위성 단위 표 저장 (SINDEX_NLOS : 1단계 위성별 NLOS 가능성 학습 · 2단계 에폭 지표 계산)
%   vgt = GT 위치에서 본 의사거리 잔차 (= 위성 단위 '정답' 라벨의 재료)
%         resp 는 측위 해 기준 잔차라, NLOS 편향이 해에 섞이면 깨끗한 위성의 잔차도 커진다.
%         vgt = resp − u·Δx   (Δx = 측위 해 − GT [동, 북, 상],  u = 수신기 → 위성 단위 벡터)
%         이어서 에폭 · 시계(위성군)마다 중앙값을 빼 수신기 시계 오차를 없앤다 (같은 시계 위성 3개 미만 = NaN)
%   cnadj = C/N0 − 수신기 오프셋 (= 템플릿 + ΔC/N0). 수신기가 달라도 같은 눈금
nE = numel(ut);  nR = numel(g);
D  = nan(nE, 3);
[la, lo, hg] = gtInterp(gtow, glat, glon, ut, CFG.GT_MAXGAP, ghgt);
k  = use(:) & isfinite(la(:)) & isfinite(hg(:));
Re = 6378137;
ii = in(k);
D(k,1) = deg2rad(plon(ii) - lo(k)) .* Re .* cosd(la(k));
D(k,2) = deg2rad(plat(ii) - la(k)) .* Re;
D(k,3) = phgt(ii) - hg(k);
dx = D(g,:);
u  = [cosd(S.el(:)).*sind(S.az(:)), cosd(S.el(:)).*cosd(S.az(:)), sind(S.el(:))];
vt = S.resp(:) - sum(u .* dx, 2);
[~, ~, gc] = unique([g(:), double(clk(:))], 'rows');
md  = accumarray(gc, vt, [], @median);
cnt = accumarray(gc, 1);
vgt = vt - md(gc);
vgt(cnt(gc) < 3) = NaN;
cnadj = S.T(:) + S.dcn(:);
Ts = table(repmat(string(run), nR, 1), ut(g), string(S.sys(:)), S.prn(:), string(clk(:)), S.el(:), S.az(:), ...
           S.snr(:), cnadj, S.dcn(:), S.resp(:), vgt, dx(:,1), dx(:,2), dx(:,3), err(g), double(keepE(g)), ...
           'VariableNames', {'run','tow','sys','prn','clk','el','az','snr','cnadj','dcn','resp','vgt', ...
                             'dE','dN','dU','err','intab'});
fn = sprintf('sat_obs_%s_%s.csv', city, run);
writetable(Ts, fn);
lb = isfinite(vgt) & keepE(g);
fprintf('   위성 표 : %s  (%d행, GT 라벨 있음 %d행 : |vgt| > 10 m %.1f%%,  < 3 m %.1f%%)\n', fn, nR, nnz(lb), ...
        100*mean(abs(vgt(lb)) > 10), 100*mean(abs(vgt(lb)) < 3));
%  높이 기준 점검 : 도심 단독측위의 높이 오차는 대부분 위쪽(+)으로 커서 중앙값은 수십 m 일 수 있다.
%  기준(타원체고 / 정표고)이 섞이면 분포 전체가 지오이드고(일본 약 37 m)만큼 밀리므로 하위 10% 값으로 본다.
if nnz(k) >= 20
    q = lq(D(k,3), [0.10 0.50]);
    fprintf('            높이 차 (측위 − GT) 하위 10%% %+.1f m, 중앙 %+.1f m', q(1), q(2));
    if abs(q(1)) > 10
        fprintf(2, '  [!] 하위 10%%가 0 에서 멀다 → GT 높이가 타원체고인지 확인 (라벨이 앙각에 따라 틀어짐)');
    end
    fprintf('\n');
end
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

function r = spear(x, y)
x = x(:);  y = y(:);
m = isfinite(x) & isfinite(y);  x = x(m);  y = y(m);
if numel(x) < 3, r = NaN; return; end
x = rnk(x);  y = rnk(y);
x = x - mean(x);  y = y - mean(y);
dn = sqrt(sum(x.^2)*sum(y.^2));
if dn < eps, r = NaN; else, r = sum(x.*y)/dn; end
end

function q = lq(x, p)
%LQ  분위수 (툴박스 없이, NaN 제외)
x = sort(x(isfinite(x)));  n = numel(x);
if n == 0, q = nan(size(p)); return; end
if n == 1, q = repmat(x, size(p)); return; end
pos = ((1:n)' - 0.5)/n;
q = interp1(pos, x, p(:), 'linear');
q(p(:) <= pos(1)) = x(1);  q(p(:) >= pos(end)) = x(end);
q = reshape(q, size(p));
end