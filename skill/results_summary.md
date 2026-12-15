# 계산 결과 요약

보고서에 쓸 수 있는 수치는 모두 아래에 있다.
여기에 없는 숫자는 사용하지 않는다.

## 타겟 단백질

| 항목 | 값 |
|---|---|
| PDB ID | 8S9A |
| 기준 리간드 | ZSB (TAK-279) |
| 포켓 중심 (x, y, z) | [8.679, -37.137, 26.03] |
| 도킹 박스 크기 (Å) | [19.51, 19.08, 14.12] |


## 데이터 수집

| 타겟 | 활성 기록 | 고유 화합물 |
|---|---|---|
| TYK2 | 16,248 | 5,833 |
| JAK1 | 19,356 | 10,194 |
| JAK2 | 22,936 | 11,831 |
| JAK3 | 13,711 | 7,000 |
ChEMBL 버전 37. 멀티태스크 학습셋 18,295개 화합물.


## 1차 물성 필터

| 항목 | 값 |
|---|---|
| 입력 화합물 | 2,897,819 |
| 통과 | 1,158,838 (40.0%) |
| 소요 시간 | 2226초 (워커 8개) |

탈락 사유:

| 사유 | 화합물 수 |
|---|---|
| substructure | 607,144 |
| mw | 558,077 |
| logp | 387,168 |
| tpsa | 53,579 |
| rings | 40,048 |
| rotb | 39,922 |
| element | 15,257 |
| hba | 14,465 |


## QSAR 학습셋

| 항목 | 값 |
|---|---|
| 전체 화합물 | 18,295 |
| 골격(scaffold) 종류 | 6,497 |
| 분할 | train 14,636 / val 1,829 / test 1,830 |
| 분할 방법 | Bemis-Murcko scaffold split (80/10/10) |

타겟별 라벨 수:

| 타겟 | 라벨 |
|---|---|
| TYK2 | 5,833 |
| JAK1 | 10,194 |
| JAK2 | 11,831 |
| JAK3 | 7,000 |


## 모델 성능 (scaffold split, test set)

| 타겟 | RF RMSE | RF R² | Chemprop RMSE | Chemprop R² |
|---|---|---|---|---|
| TYK2 | 0.827 | 0.58 | 0.647 | 0.725 |
| JAK1 | 0.661 | 0.736 | 0.631 | 0.763 |
| JAK2 | 0.753 | 0.656 | 0.678 | 0.748 |
| JAK3 | 0.842 | 0.545 | 0.737 | 0.751 |


## 유사도 선별

| 항목 | 값 |
|---|---|
| 입력 | 1,158,838 |
| 기준 활성 화합물 | 4,214 (pChEMBL ≥ 7.0) |
| 선별 | 20,000 |
| Tanimoto 유사도 범위 | 0.395 ~ 1.000 |


## 도킹 후보 선정

| 항목 | 값 |
|---|---|
| 입력 | 20,000 |
| 활성 기준 통과 (TYK2 pIC50 ≥ 6.0) | 16,688 |
| 도킹 후보 | 2,500 |


## 도킹 결과

| 항목 | 값 |
|---|---|
| 도킹 완료 화합물 | 2,500 |
| CNN affinity 중앙값 | 7.54 |
| CNN affinity 최고값 | 8.50 |
| Vina 결합에너지 (kcal/mol) 중앙값 | -8.97 |
| Vina 결합에너지 (kcal/mol) 최고값 | -10.93 |


## 최종 선정

| 항목 | 값 |
|---|---|
| 입력 | 2,500 |
| 안전성 하드 필터 통과 | 579 |
| Pareto front | 93 |
| 최종 후보 | 20 |
| ADMET-AI 사용 | 예 |

하드 필터 탈락:

| 기준 | 탈락 수 |
|---|---|
| hERG | 1,727 |
| Ames | 872 |
| 용해도 | 33 |
| QED | 527 |


## 최종 후보 상위 10개

| ID | TYK2 예측 pIC50 | 선택성 | 도킹 점수 | QED | 분자량 | cLogP |
|---|---|---|---|---|---|---|
| CHEMBL5806655 | 8.86 | 2.38 | 7.32 | 0.43 | 420.43 | 1.85 |
| CHEMBL5924799 | 8.85 | 2.21 | 7.37 | 0.44 | 406.41 | 1.55 |
| CHEMBL5880133 | 8.91 | 2.19 | 7.42 | 0.42 | 436.50 | 2.32 |
| CHEMBL5973331 | 8.72 | 2.18 | 7.40 | 0.42 | 431.46 | 1.66 |
| CHEMBL5829806 | 9.16 | 2.17 | 7.81 | 0.52 | 455.54 | 3.61 |
| CHEMBL5928949 | 8.85 | 2.16 | 7.42 | 0.43 | 422.47 | 2.01 |
| CHEMBL5786101 | 8.86 | 2.15 | 7.90 | 0.43 | 462.54 | 3.80 |
| CHEMBL5774805 | 9.17 | 2.07 | 7.80 | 0.50 | 469.57 | 3.66 |
| CHEMBL6007694 | 9.08 | 2.07 | 7.64 | 0.53 | 429.50 | 2.91 |
| CHEMBL5861635 | 8.94 | 2.05 | 7.66 | 0.42 | 437.44 | 1.43 |


## 최종 후보 SMILES

- CHEMBL5806655: `CNc1cc(Nc2cccn(-c3nc(C)co3)c2=O)nc2c(C(=O)NC3CC3)cnn12`
- CHEMBL5924799: `CNc1cc(Nc2cccn(-c3ncco3)c2=O)nc2c(C(=O)NC3CC3)cnn12`
- CHEMBL5880133: `CNc1cc(Nc2cccn(-c3ncc(C)s3)c2=O)nc2c(C(=O)NC3CC3)cnn12`
- CHEMBL5973331: `CNc1cc(Nc2cccn(-c3ccnc(C)n3)c2=O)nc2c(C(=O)NC3CC3)cnn12`
- CHEMBL5829806: `Cc1nc2c(Nc3ccc(C4CCCO4)cc3S(C)(=O)=O)cc(NC(=O)C3CC3)nc2[nH]1`
- CHEMBL5928949: `CNc1cc(Nc2cccn(-c3nccs3)c2=O)nc2c(C(=O)NC3CC3)cnn12`
- CHEMBL5786101: `COc1c(Nc2cc(NC(=O)C3CC3)ncc2-c2nnc(C)s2)cccc1-c1ncn(C)n1`
- CHEMBL5774805: `Cc1nc2c(Nc3ccc(C4CCOCC4)cc3S(C)(=O)=O)cc(NC(=O)C3CC3)nc2[nH]1`
- CHEMBL6007694: `COCc1ccc(Nc2cc(NC(=O)C3CC3)nc3[nH]c(C)nc23)c(S(C)(=O)=O)c1`
- CHEMBL5861635: `CNc1cc(Nc2cc(F)cn(-c3cnn(C)c3)c2=O)nc2c(C(=O)NC3CC3)cnn12`


## 탐색 공간 확장

| 항목 | 값 |
|---|---|
| 방법 | RDKit BRICS recombination |
| 씨앗 구조 | 20 |
| 추출된 조각 | 33 |
| 생성된 분자 | 2,000 |
| 새로운 골격 | 2,000 |


## 생성 분자 재검증 (예측 → 도킹 → ADMET)

| 항목 | 값 |
|---|---|
| 예측·선별 통과 | 1,913 |
| 도킹에 넘긴 수 | 400 |
| 도킹 완료 | 400 |
| CNN affinity 중앙값 | 7.92 |
| CNN affinity 최대 | 8.66 |
| Vina affinity 최소 | -12.11 kcal/mol |
| ADMET 하드 필터 통과 | 87 |
| 최종 생성 후보 | 20 |


## 생성 분자 최종 후보 상위 10개

| gen_id | chembl_id | TYK2 | selectivity | cnn_affinity | qed |
|---|---|---|---|---|---|
| GEN00430 | GEN00430 | 8.07 | 2.92 | 7.53 | 0.45 |
| GEN00428 | GEN00428 | 8.33 | 2.88 | 6.89 | 0.42 |
| GEN00368 | GEN00368 | 7.86 | 2.87 | 7.72 | 0.44 |
| GEN00366 | GEN00366 | 8.11 | 2.83 | 7.87 | 0.40 |
| GEN00427 | GEN00427 | 8.08 | 2.82 | 7.59 | 0.44 |
| GEN00365 | GEN00365 | 7.83 | 2.74 | 7.80 | 0.42 |
| GEN00369 | GEN00369 | 7.92 | 2.73 | 7.89 | 0.43 |
| GEN00429 | GEN00429 | 8.05 | 2.73 | 7.54 | 0.47 |
| GEN01060 | GEN01060 | 7.55 | 2.72 | 7.98 | 0.42 |
| GEN00431 | GEN00431 | 7.90 | 2.69 | 7.86 | 0.44 |


## 생성 분자 최종 후보 SMILES

- GEN00430: `Cc1coc(-n2cccc(Nc3cc(-c4nnc(C)s4)nc4[nH]c(C)nc34)c2=O)n1`
- GEN00428: `Cc1nc2c(Nc3cccn(-c4ncc(Cl)s4)c3=O)cc(-c3nnc(C)s3)nc2[nH]1`
- GEN00368: `Cc1coc(-n2cc(F)cc(Nc3cc(-c4nnc(C)s4)nc4[nH]c(C)nc34)c2=O)n1`
- GEN00366: `Cc1nc2c(Nc3cc(F)cn(-c4ncc(Cl)s4)c3=O)cc(-c3nnc(C)s3)nc2[nH]1`
- GEN00427: `Cc1nc2c(Nc3cccn(-c4ncc(F)s4)c3=O)cc(-c3nnc(C)s3)nc2[nH]1`
- GEN00365: `Cc1nc2c(Nc3cc(F)cn(-c4ncc(F)s4)c3=O)cc(-c3nnc(C)s3)nc2[nH]1`
- GEN00369: `Cc1nccc(-n2cc(F)cc(Nc3cc(-c4nnc(C)s4)nc4[nH]c(C)nc34)c2=O)n1`
- GEN00429: `Cc1nc2c(Nc3cccn(-c4ncco4)c3=O)cc(-c3nnc(C)s3)nc2[nH]1`
- GEN01060: `Cc1nc2c(-c3cc(-c4ncco4)ncc3-c3ncco3)cc(-c3nnc(C)s3)nc2[nH]1`
- GEN00431: `Cc1nccc(-n2cccc(Nc3cc(-c4nnc(C)s4)nc4[nH]c(C)nc34)c2=O)n1`


## 사용 가능한 그림

- `experiment/figures/fig1_funnel.png`
- `experiment/figures/fig2_filter_attrition.png`
- `experiment/figures/fig3_property_space.png`
- `experiment/figures/fig4_model_comparison.png`
- `experiment/figures/fig5_selectivity.png`
- `experiment/figures/fig6_docking.png`
- `experiment/figures/fig7_pareto.png`
- `experiment/figures/fig8_candidates.png`
- `experiment/figures/fig9_generated_vs_chembl.png`

