"""
12_assess_candidates.py
-----------------------
최종 후보에 두 가지 평가를 더한다.

1. 합성 접근성 (SAscore, Ertl & Schuffenhauer 2009)
   BRICS 는 조각을 기계적으로 재조합하므로 합성이 비현실적인 분자가 나올 수 있다.
   1(쉬움)~10(어려움) 척도이며, 보통 6 을 넘으면 합성이 까다롭다고 본다.

2. 도메인 적용성 (applicability domain)
   각 후보가 QSAR 학습셋에서 얼마나 떨어져 있는지를
   학습셋 화합물과의 최대 Tanimoto 유사도로 잰다.
   값이 낮을수록 모델이 외삽한 것이므로 예측을 덜 믿어야 한다.
   "생성 분자는 학습 분포 밖이라 예측이 보수적이다" 라는 해석을
   말이 아니라 수치로 뒷받침하기 위한 것이다.

사용법:
    python scripts/12_assess_candidates.py

출력:
    experiment/results/stage7_assessment.csv
    experiment/results/stage7_assessment_stats.json
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, RDConfig
from rdkit.Chem import DataStructs

RDLogger.DisableLog("rdApp.*")
sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
try:
    import sascorer
except Exception:  # pragma: no cover
    sascorer = None

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"

SA_HARD = 6.0        # 이 값을 넘으면 합성이 까다롭다고 본다
AD_NEAR = 0.4        # 학습셋과의 최대 유사도가 이 아래면 외삽으로 본다


def fps(smiles: list[str]):
    gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
    out = []
    for s in smiles:
        m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        out.append(gen.GetFingerprint(m) if m else None)
    return out


def assess(df: pd.DataFrame, label: str, train_fps: list) -> pd.DataFrame:
    rows = []
    cand_fps = fps(df["smiles"].tolist())
    for (_, r), fp in zip(df.iterrows(), cand_fps):
        mol = Chem.MolFromSmiles(r["smiles"])
        sa = sascorer.calculateScore(mol) if (sascorer and mol) else np.nan
        if fp is not None and train_fps:
            sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
            ad = max(sims)
        else:
            ad = np.nan
        rows.append({
            "source": label,
            "id": r.get("gen_id", r.get("chembl_id", "")),
            "smiles": r["smiles"],
            "TYK2": r.get("TYK2", np.nan),
            "selectivity": r.get("selectivity", np.nan),
            "cnn_affinity": r.get("cnn_affinity", np.nan),
            "sascore": sa,
            "max_train_similarity": ad,
        })
    return pd.DataFrame(rows)


def main() -> int:
    train_p = PROC / "qsar_all.csv"
    if not train_p.exists():
        print(f"학습셋이 없습니다: {train_p}")
        return 1
    train = pd.read_csv(train_p)
    print(f"학습셋 {len(train):,}개로 도메인 적용성을 계산합니다...")
    train_fps = [f for f in fps(train["smiles"].tolist()) if f is not None]

    parts = []
    for fname, label in [("stage5_final_candidates.csv", "ChEMBL 유래"),
                         ("stage5_gen_final_candidates.csv", "BRICS 생성")]:
        p = RESULTS / fname
        if not p.exists():
            print(f"  건너뜀 (없음): {fname}")
            continue
        df = pd.read_csv(p)
        print(f"  {label}: {len(df)}개 평가 중...")
        parts.append(assess(df, label, train_fps))

    if not parts:
        print("평가할 후보 파일이 없습니다.")
        return 1

    res = pd.concat(parts, ignore_index=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    res.to_csv(RESULTS / "stage7_assessment.csv", index=False)

    stats = {"sa_hard_threshold": SA_HARD, "ad_extrapolation_threshold": AD_NEAR,
             "by_source": {}}
    for label, g in res.groupby("source"):
        stats["by_source"][label] = {
            "n": int(len(g)),
            "sascore_median": round(float(g["sascore"].median()), 2),
            "sascore_min": round(float(g["sascore"].min()), 2),
            "sascore_max": round(float(g["sascore"].max()), 2),
            "n_hard_to_make": int((g["sascore"] > SA_HARD).sum()),
            "max_train_similarity_median": round(
                float(g["max_train_similarity"].median()), 3),
            "max_train_similarity_min": round(
                float(g["max_train_similarity"].min()), 3),
            "n_outside_domain": int((g["max_train_similarity"] < AD_NEAR).sum()),
        }
    (RESULTS / "stage7_assessment_stats.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")

    print("\n=== 결과 ===")
    for label, s in stats["by_source"].items():
        print(f"\n{label} ({s['n']}개)")
        print(f"  SAscore 중앙값 {s['sascore_median']} "
              f"(범위 {s['sascore_min']}~{s['sascore_max']}), "
              f"{SA_HARD} 초과 {s['n_hard_to_make']}개")
        print(f"  학습셋 최대 유사도 중앙값 {s['max_train_similarity_median']} "
              f"(최저 {s['max_train_similarity_min']}), "
              f"{AD_NEAR} 미만 {s['n_outside_domain']}개")
    print("\n-> stage7_assessment.csv / stage7_assessment_stats.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
