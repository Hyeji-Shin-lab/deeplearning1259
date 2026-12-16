# TYK2 알로스테릭 억제제 Virtual Screening

딥러닝 기말 프로젝트 — 자가면역질환(건선·전신홍반루푸스) 치료를 위한
**TYK2 유사효소(JH2) 도메인 알로스테릭 억제제** 후보 도출.

---

## 보고서 재현 방법 (3단계)

최종 보고서는 `report/report.docx` 입니다. 이 보고서는 **`skill/` 폴더만으로
다시 만들 수 있습니다.** 도킹·학습·예측을 다시 돌릴 필요가 없습니다.
계산 결과가 이미 숫자와 그림으로 `skill/` 안에 들어 있습니다.

1. 보고서를 쓸 모델을 **Solar Pro4** 로 맞춥니다. `pip install python-docx`
2. **`skill/` 폴더에서** 에이전트를 열고 아래 한 줄을 입력합니다.

   ```
   SKILL.md를 읽고 지침대로 보고서를 작성해줘.
   ```

3. 보고서가 `report/report.docx` 로 저장되고, 이어서 `skill/verify_report.py`
   가 실행되어 지침을 지켰는지 검사합니다. "검사 통과" 가 나오면 끝입니다.

필요한 것은 Solar Pro4 와 `python-docx` 뿐입니다. GPU, Docker, ChEMBL 원본
데이터는 보고서 재현에 필요하지 않습니다. 자세한 안내는
[`skill/README.md`](skill/README.md) 에 있습니다.

| 폴더 | 내용 |
|---|---|
| `report/` | 최종 보고서 (13장, docx, 본문 11pt) |
| `skill/` | 보고서 재현에 필요한 모든 것 — 지침·수치·그림·검사 스크립트 |
| `experiment/` | 계산 결과물 (도킹 점수, 모델 성능, 그림 원본) |
| `scripts/` | 파이프라인 코드 (01 데이터 수집 ~ 12 후보 평가) |
| `protein/` | 타겟 구조 8S9A 와 포켓 좌표 |

---

## 문제 설정

기존 JAK1–3 억제제는 작용 범위가 넓어 안전성 우려가 있다. deucravacitinib은
TYK2의 촉매 부위가 아닌 **조절 영역(JH2 pseudokinase domain)** 에 결합해 높은
선택성을 얻은 최초의 약물이다. 본 프로젝트는 같은 포켓을 노리면서
**TYK2에는 강하고 JAK1/2/3에는 약한** 신규 후보를 가상 스크리닝으로 찾는다.

- 타겟 단백질: TYK2 JH2 도메인
- 구조: PDB **8S9A** (TAK-279 복합체, X-ray 1.83 Å)
- 대조 구조: 6NZP (deucravacitinib 복합체)

## 파이프라인

| 단계 | 모델 / 방법 | 입력 → 출력 | 자원 |
|---|---|---|---|
| 1 | RDKit 물성·부분구조 필터 (멀티프로세싱) | 2,897,819 → 1,158,838 | CPU 병렬 (워커 8) |
| 2 | Morgan 지문 Tanimoto 유사도 선별 | 1,158,838 → 20,000 | CPU |
| 3 | **Chemprop** D-MPNN 멀티태스크 (TYK2/JAK1/2/3) | 20,000 → 2,500 | CPU |
| 4 | **GNINA** CNN 도킹 (8S9A) | 2,500 | GPU (Docker) |
| 5 | **ADMET-AI** 하드 필터 → Pareto 선정 | 2,500 → 579 → 20 | CPU |
| 6 | **BRICS** 재조합 구조 생성 | 최종 후보 20 → 신규 2,000 | CPU |
| 7 | 생성 분자 재검증 (3–5단계 재투입) | 2,000 → 400 도킹 → 20 | CPU + GPU |

멀티태스크 학습을 쓰는 이유: TYK2 단독 활성 데이터만으로는 학습이 부족하고,
JAK 패밀리를 함께 학습시켜야 **선택성**을 직접 점수화할 수 있기 때문이다.

구조 생성에는 REINVENT4 대신 RDKit BRICS 재조합을 썼다. REINVENT4 저장소는
확보했으나 사전학습 모델(priors)을 받지 못해 생성이 불가능했기 때문이다.

계산 자원 제약: RTX 4060(VRAM 8GB) 한 대뿐이므로 GPU는 가장 비싼 단계인
도킹에만 할당하고, Chemprop 학습·예측과 ADMET 예측은 설치되어 있던
CPU 전용 PyTorch 환경에서 돌렸다. 290만 개 전체를 도킹할 수 없으므로
값싼 필터를 앞에, 비싼 도킹을 뒤에 두는 단계적 선별 구조를 택했다.

## 폴더 구조

```
experiment/     계산 결과 (보고서 시각화의 근거 데이터)
  data/raw/         ChEMBL 원시 데이터 (대용량, git 제외)
  data/processed/   단계별 중간 결과
  results/          집계 결과 JSON/CSV (git 포함)
  figures/          matplotlib 그림 (git 포함)
skill/          Solar Pro4가 보고서를 쓸 때 읽는 지침과 데이터
report/         최종 보고서 (docx/pdf, 본문 11pt, 최대 20장)
scripts/        실행 스크립트
protein/        단백질 구조 및 전처리 결과
```

## 실행 방법

### 0. 환경 구성 (학교 PC, Windows + RTX 4060)

```powershell
conda env create -f environment.yml
conda activate tyk2
```

Chemprop 과 ADMET-AI 는 별도 가상환경에 설치되어 있다.

```
C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\chemprop.exe
C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\python.exe
```

도킹은 Docker 이미지(`gnina/gnina:v1.3.3`)로 실행한다. Docker Desktop 이
켜져 있어야 한다.

### 전체 실행 순서

단계별 명령과 예상 소요 시간은 **`RUNBOOK.md`** 에 정리되어 있다.
도킹 이후의 남은 단계는 아래 한 줄로 실행할 수 있다.

```powershell
.\run_rest.ps1
```

## 주요 결과

| 지표 | ChEMBL 유래 | BRICS 생성 |
|---|---|---|
| 도킹 수 | 2,500 | 400 |
| TYK2 예측 pIC50 (중앙값) | 8.80 | 7.74 |
| 선택성 TYK2 − max JAK (중앙값) | 1.28 | 2.32 |
| GNINA CNN affinity (중앙값) | 7.54 | 8.02 |
| ADMET 하드 필터 통과 | 579 / 2,500 | 87 / 400 |
| 최종 후보 | 20 | 20 |

모델 성능 (scaffold split, test set R²)

| 타겟 | RF 베이스라인 | Chemprop 멀티태스크 |
|---|---|---|
| TYK2 | 0.580 | **0.725** |
| JAK1 | 0.736 | 0.763 |
| JAK2 | 0.656 | 0.748 |
| JAK3 | 0.545 | 0.751 |

학습 데이터가 가장 적은 TYK2에서 향상 폭이 가장 컸다.

## 보고서 생성

최종 보고서는 사람이 쓰지 않는다. `skill/` 폴더의 지침을 **Solar Pro4** 에
읽혀서 생성하며, 문장이 어색하면 보고서를 직접 고치는 대신 `skill/` 안의
프롬프트를 수정해 다시 생성한다.
