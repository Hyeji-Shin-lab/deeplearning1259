# 인수인계 — 딥러닝 기말 프로젝트 (TYK2 가상 스크리닝)

새 대화를 시작할 때 이 파일을 첨부하거나 내용을 붙여넣으면 바로 이어갈 수 있다.

## 상황

- 마감: 2026년 12월 19일 (토)
- 제출물: GitHub repo (experiment / skill / report) + 보고서 (docx·pdf, 본문 11pt, 20장 이내)
- 보고서는 사람이 쓰지 않고 **Solar Pro4** 가 `skill/` 을 읽고 작성한다.
  문체가 어색하면 보고서를 고치지 말고 `skill/SKILL.md` 의 지침을 고쳐 다시 생성한다.
- 작업 폴더: `C:\Users\DS\deep-learning1259\tyk2-vs` (학교 PC, RTX 4060 8GB, Windows)
- 사용자는 노트북에서 원격 데스크톱으로 학교 PC를 조작한다.

## 주제

자가면역질환(건선·전신홍반루푸스) 치료를 위한 **TYK2 JH2 도메인 알로스테릭 억제제** 탐색.
기존 JAK1–3 억제제는 선택성이 낮아 안전성 우려가 있으므로,
**TYK2에는 강하고 JAK1/2/3에는 약한** 후보를 찾는 것이 목표다.
타겟 구조는 PDB **8S9A** (TAK-279 복합체, 1.83 Å).

## 진행 상황

| 단계 | 스크립트 | 상태 | 결과 |
|---|---|---|---|
| 1 데이터 수집 | `01_fetch_chembl.py` | 완료 | ChEMBL 37, TYK2 5,833 / JAK1 10,194 / JAK2 11,831 / JAK3 7,000, 멀티태스크 18,295 |
| 2 물성 필터 | `02_filter_properties.py` | 완료 | 2,897,819 → 1,158,838 (40.0%) |
| 3 단백질 준비 | `03_prepare_protein.py` | 완료 | 포켓 중심 [8.679, −37.137, 26.03], 박스 19.5×19.1×14.1 Å |
| 4 학습셋·베이스라인 | `04_qsar_dataset.py` | 완료 | scaffold split, RF R² 0.545~0.736 |
| 5 Chemprop 학습 | (CLI) | 완료 | R² TYK2 0.725 / JAK1 0.763 / JAK2 0.748 / JAK3 0.751 |
| 6 유사도·예측·선별 | `07_predict_shortlist.py` | 완료 | 1,158,838 → 20,000 → 2,500 |
| 7 도킹 | `05_dock_gnina.py` | **진행 중** | 2,500개, 약 4시간 |
| 8 ADMET·Pareto | `06_admet_pareto.py` | 대기 | |
| 9 구조 생성 | `08_expand_chemical_space.py` | 대기 | BRICS 재조합 |
| 10 그림 | `09_make_figures.py` | 대기 | |
| 11 skill 요약 | `10_build_skill_payload.py` | 대기 | |
| 12 보고서 | Solar Pro4 | 대기 | |

남은 명령은 `RUNBOOK.md` 9번부터.

## 핵심 결과 (보고서에 쓸 숫자)

- Chemprop 멀티태스크가 RF 베이스라인을 모든 타겟에서 능가. **TYK2가 0.580 → 0.725로 가장 큰 향상** —
  데이터가 가장 적은 타겟이 가장 많이 개선된 것은 멀티태스크 학습의 효과를 보여준다.
- 상위 후보 예: CHEMBL5748254 — TYK2 8.79 / JAK1 6.32 / JAK2 4.61, 선택성 +2.47.
  구조는 메톡시-아닐리노 + 사이클로프로판카복사마이드 + 트리아졸 계열로,
  데우크라바시티닙 계열의 특징과 일치한다.
- 도킹 확인(20개): CNN score 0.90~0.97, Vina −7.8~−9.5 kcal/mol.

## 환경 (중요 — 함정 모음)

- 파이썬: `C:\Users\DS\AppData\Local\Programs\Python\Python311` (명령은 그냥 `python`).
  **pyarrow 가 설치돼 있으나 pandas 가 못 읽는다** → 스크립트가 자동으로 `.csv.gz` 로 저장한다. 정상이다.
- Chemprop: `C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\chemprop.exe` (버전 2.3.1, **CPU 전용 torch**).
  - `--separate-val-path` / `--separate-test-path` **지원 안 함**.
  - `--splits-column` 도 이 버전에서는 오류가 난다.
  - 실제로 통한 방식: `--data-path qsar_all.csv --split SCAFFOLD_BALANCED --split-sizes 0.8 0.1 0.1`
  - predict 는 `--test-path`, `--preds-path`, `--model-path` 만 쓴다 (`--smiles-columns` 쓰지 말 것).
  - 모델 경로: `experiment/results/chemprop_multitask/model_0/best.pt`
- GNINA: Docker 이미지가 이미 있다(`gnina v1.3.3`, 61GB). 스크립트가 자동 탐지하므로 다시 받지 말 것.
  Docker Desktop 이 실행 중이어야 한다. 로그인은 필요 없다.
- ADMET-AI: `C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\python.exe` 로 실행.
- REINVENT4: 저장소는 있으나 **사전학습 모델(priors)이 없다.** 그래서 `08` 은 BRICS 재조합을 기본으로 쓴다.
- GPU 는 도킹에만 쓴다. CUDA용 PyTorch 를 새로 설치하지 않기로 한 판단은
  "계산자원 제약을 고려한 모델 선정"으로 보고서에 쓴다 (배점 1번).
- PowerShell 창을 클릭하면 출력이 멈춘 것처럼 보인다 → `Esc` 로 해제.

## 채점 기준 대응

| 배점 | 대응 |
|---|---|
| 1. 모델 다양성 30점 | RDKit 필터 · RF 베이스라인 · Chemprop D-MPNN 멀티태스크 · GNINA CNN 도킹 · ADMET-AI · BRICS 생성 (6종) + 자원 제약 근거 |
| 2. 가독성 30점 | `09_make_figures.py` 가 그림 8장 생성, 글 최소화 |
| 3. 재현성 20점 | `skill/SKILL.md` + `10_build_skill_payload.py` 가 수치 요약 자동 생성 |
| 4. 가산점 20점 | TYK2 타겟 선정 · 짧은 분량 · BRICS 로 탐색 공간 확장 |
