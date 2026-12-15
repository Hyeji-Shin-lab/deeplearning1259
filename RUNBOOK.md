# 실행 안내서 (RUNBOOK)

모든 명령은 아래 폴더에서 실행한다.

```powershell
cd C:\Users\DS\deep-learning1259\tyk2-vs
```

진행 상황을 여기에 체크해 두면 어디까지 했는지 바로 알 수 있다.

---

## [x] 1. ChEMBL 데이터 수집 — 완료

```powershell
python scripts\01_fetch_chembl.py
```

결과: TYK2 5,833 / JAK1 10,194 / JAK2 11,831 / JAK3 7,000 화합물,
멀티태스크 학습셋 18,295개, 전체 SMILES 덤프 292MB.

## [x] 2. 타겟 단백질 준비 — 완료

```powershell
python scripts\03_prepare_protein.py
```

결과: PDB 8S9A, 기준 리간드 ZSB(TAK-279), 포켓 중심 [8.679, -37.137, 26.03],
박스 [19.5 × 19.1 × 14.1 Å].

## [x] 3. 물성 필터링 — 완료 (2,897,819개 중 1,158,838개 통과, 40.0%)

```powershell
python scripts\02_filter_properties.py --workers 8
```

끝나면 `저장: stage1_filtered...` 와 통과 개수가 나온다.
창을 클릭하면 멈춘 것처럼 보이므로 `Esc` 를 누른다.

## [x] 4. QSAR 학습셋 + 베이스라인 — 완료 (RF R² 0.55~0.74)

```powershell
python scripts\04_qsar_dataset.py
```

scaffold split 결과와 Random Forest 성능(RMSE, R²)이 출력된다.
이 숫자는 보고서의 모델 비교 표에 쓰인다.

## [x] 5. Chemprop 멀티태스크 학습 — 완료 (R² 0.725~0.763)

chemprop 2.3.1 은 `--splits-column` 과 `--separate-val-path` 를 지원하지 않는다.
실제로 통한 명령은 아래와 같다 (CPU, 약 1시간).

```powershell
C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\chemprop.exe train --data-path experiment\data\processed\qsar_all.csv --smiles-columns smiles --target-columns TYK2 JAK1 JAK2 JAK3 --task-type regression --split SCAFFOLD_BALANCED --split-sizes 0.8 0.1 0.1 --epochs 50 --batch-size 64 --accelerator cpu --save-dir experiment\results\chemprop_multitask
```

모델 경로: `experiment\results\chemprop_multitask\model_0\best.pt`

## [x] 6. 유사도 선별 — 완료 (1,158,838 → 20,000, 유사도 하한 0.395)

```powershell
python scripts\07_predict_shortlist.py --stage similarity --keep 20000
```

알려진 TYK2 활성 화합물과 구조가 닮은 순서로 2만 개를 남긴다.

## [x] 7. Chemprop 예측 + 도킹 후보 확정 — 완료 (20,000 → 2,500)

```powershell
python scripts\07_predict_shortlist.py --stage predict --chemprop "C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\chemprop.exe"
python scripts\07_predict_shortlist.py --stage select --top 2500
```

`chemprop predict` 는 `--test-path`, `--model-path`, `--preds-path` 만 쓴다.
`--smiles-columns` 를 붙이면 오류가 난다.

## [x] 8. GNINA 도킹 — 완료 (2,500개, 약 4시간)

Docker Desktop 이 켜져 있어야 한다. 먼저 20개로 확인한다.

```powershell
python scripts\05_dock_gnina.py --input experiment\results\stage3_shortlist.csv --limit 20
```

정상이면 전체를 돌린다. 중간에 끊겨도 완료된 배치는 건너뛰므로 다시 실행하면 이어진다.

```powershell
python scripts\05_dock_gnina.py --input experiment\results\stage3_shortlist.csv
```

## [x] 9. ADMET + Pareto 최종 선정 — 완료 (2,500 → 579 → Pareto 93 → 최종 20)

```powershell
python scripts\06_admet_pareto.py
```

admet_ai 가 없다고 나오면 그 환경의 파이썬으로 실행한다.

```powershell
C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\python.exe scripts\06_admet_pareto.py
```

## [x] 10. 신규 구조 생성 — 완료 (BRICS 2,000개, 전부 새 골격)

```powershell
python scripts\08_expand_chemical_space.py --n 2000
```

## [x] 10b. 생성 분자 재검증 — 완료 (2,000 → 400 도킹 → 최종 20)

생성 분자는 학습 데이터 분포 밖에 있어 QSAR 예측만으로는 근거가 약하다.
본 파이프라인과 같은 깔때기를 적용해 도킹으로 교차 검증한다.

`07_predict_shortlist.py` 는 입출력 경로가 stage2/stage3 로 고정되어 있어
그대로 쓰면 기존 결과를 덮어쓴다. 생성 분자 전용 스크립트를 따로 쓴다.

```powershell
python scripts\11_screen_generated.py --stage predict --chemprop "C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\chemprop.exe"
python scripts\11_screen_generated.py --stage select --top 400
```

도킹과 ADMET 은 `--tag _gen` 을 반드시 붙인다. 붙이지 않으면 배치 파일과
`stage4_docking_scores.csv`, `stage5_*` 가 **기존 2,500개 결과를 덮어쓴다.**

```powershell
python scripts\05_dock_gnina.py --input experiment\results\stage6_shortlist.csv --tag _gen
C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\python.exe scripts\06_admet_pareto.py --tag _gen --docking experiment\results\stage4_gen_docking_scores.csv --predictions experiment\results\stage6_predictions.csv
```

주의: 도킹 스크립트는 결과 파일이 이미 있으면 그 배치를 건너뛴다.
`--limit` 으로 적게 시험한 뒤 전체를 돌릴 때는 시험 때 생긴
`docking_raw\*_batch000_docked.sdf.gz` 를 지우고 다시 돌려야 한다.

ADMET 단계는 출력을 파이프(`|`)로 넘기지 않는다. 진행률 표시줄이
cp949 콘솔에서 `UnicodeEncodeError` 로 죽는다.

## [x] 11. 그림 생성 — 완료 (9장)

```powershell
python scripts\09_make_figures.py
```

`experiment\figures\` 에 보고서용 그림이 저장된다.
중간에 돌려도 되고, 결과가 늘어나면 다시 돌리면 된다.

## [ ] 12. 보고서 생성

`skill\SKILL.md` 를 Solar Pro4 에 읽히고 보고서를 생성한다.
문장이 어색하면 보고서를 직접 고치지 말고 `skill\SKILL.md` 의 지침을 수정해
다시 생성한다 (채점 기준 3번).

---

## 문제가 생기면

| 증상 | 조치 |
|---|---|
| 출력이 멈춘 것 같다 | 창 클릭 후 `Esc` (선택 모드 해제) |
| `ModuleNotFoundError` | `python -m pip install <이름>` |
| parquet 저장 실패 | 자동으로 csv.gz 로 저장되므로 무시해도 된다 |
| docker 연결 실패 | Docker Desktop 실행 후 고래가 Running 인지 확인 |
| 도킹이 너무 느리다 | `--limit 500` 으로 줄이거나 `--exhaustiveness 4` |
