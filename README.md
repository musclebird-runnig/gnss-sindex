# gnss-sindex

도심 GNSS 측위 품질 판단을 위한 실측 신뢰도 지표(S-index) 실험 코드.
RTKLIB 단독측위 결과에서 에폭 지표를 만들고, 가중치를 학습하고, 논문의 표와 그림을 재현한다.

## 파일

| 단계 | 파일 | 역할 |
|---|---|---|
| 1 | `SINDEX_OBS.m` | RTKLIB `.pos` / `.pos.stat` + 기준 궤적 → `train_obs_*.csv`, `sat_obs_*.csv` |
| 2 | `SINDEX_NLOS.m` | 위성별 NLOS 확률, 해 이동량 등 → `train_nlos_*.csv` |
| 3 | `SINDEX_COMBO.m` | 지표 조합 전수 비교, 빼기·더하기 검정, 최종 가중치 |
| 3 | `SINDEX_PLOT.m` | 제안 지표의 점수-오차 상관 그림 |
| 4 | `sindex_lib.py`, `run_experiments.py`, `make_figures.py` | 논문의 평가 지표 8개, 모델 비교, ablation, 그림 (MATLAB 3단계의 Python 이식) |
| - | `results.json` | 논문에 실은 수치 |
| - | `train_nlos_*.csv` (8) | 2단계 결과 (에폭 표) |
| - | `sat_obs.zip` | 1단계 결과 위성 표 `sat_obs_*.csv` 8개 (용량 때문에 압축) |

## 논문 표·그림 재현 (Python)

`run_experiments.py` 는 `sat_obs.zip` 을 자동으로 풉니다. MATLAB `SINDEX_NLOS.m` 을 돌릴 때는 먼저 같은 폴더에 압축을 푸세요.

    pip install numpy pandas scipy scikit-learn matplotlib
    python run_experiments.py . out      # results.json, scores.npz (약 1분)
    python make_figures.py out           # fig_*.png

Python 이식은 MATLAB 결과와 일치한다: fold별 가중치 0.531/0.469, 0.609/0.391, 0.625/0.375, 0.663/0.337,
최종 가중치 0.609/0.391, 데이터셋 하나 빼고 학습한 AUC 0.950/0.945/0.854/0.748 (나고야/도쿄/HK Deep/HK Harsh).

## 원시 데이터

원시 관측과 기준 궤적은 저장소에 넣지 않았다. 1단계부터 다시 돌리려면 아래에서 받아
RTKLIB(RTKPOST-EX 2.5.1, Single, 앙각 마스크 0°, Solution Status = Residuals)으로 처리한다.

- PPC-Dataset (나고야, 도쿄): https://github.com/taroz/PPC-Dataset
- UrbanNav (홍콩 Deep-Urban-1, Harsh-Urban-1): https://github.com/IPNL-POLYU/UrbanNavDataset
