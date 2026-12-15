"""
06_admet_pareto.py
------------------
5단계: ADMET·물성 예측 후 다중 기준(Pareto)으로 최종 후보를 좁힌다.

교수님 지침대로 약효·물리화학적 성질·ADMET 를 '동시에' 놓고 거른다.
단일 점수로 합산하면 한쪽이 나쁜 화합물이 다른 쪽 점수로 가려지므로,
(1) 안전성 관련 항목은 하드 필터로 먼저 쳐내고
(2) 남은 것들에 대해 Pareto front 를 구한다.

평가 축:
  potency      TYK2 예측 pIC50 (Chemprop)
  selectivity  TYK2 - max(JAK1, JAK2, JAK3)   <- 이 프로젝트의 핵심 지표
  docking      GNINA CNN affinity
  admet        ADMET-AI 종합 (용해도/독성/대사)

사용법:
    python scripts/06_admet_pareto.py \
      --docking experiment/results/stage4_docking_scores.csv \
      --predictions experiment/results/stage3_predictions.csv

출력:
    experiment/results/stage5_admet.csv
    experiment/results/stage5_final_candidates.csv
    experiment/results/stage5_selection_summary.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "experiment" / "results"

# 안전성·물성 하드 필터 (여기 걸리면 Pareto 계산 전에 제외)
HARD_FILTERS = {
    "herg_max": 0.7,        # hERG 저해 확률 — 심장 독성
    "ames_max": 0.7,        # 변이원성 확률
    "logs_min": -6.0,       # 수용해도 log mol/L
    "qed_min": 0.4,         # 약물유사성
}


def rdkit_props(smiles: list[str]) -> pd.DataFrame:
    rows = []
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            rows.append({})
            continue
        rows.append({
            "mw": Descriptors.MolWt(mol),
            "logp": Crippen.MolLogP(mol),
            "tpsa": rdMolDescriptors.CalcTPSA(mol),
            "hbd": rdMolDescriptors.CalcNumHBD(mol),
            "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "qed": QED.qed(mol),
        })
    return pd.DataFrame(rows)


def run_admet_ai(smiles: list[str]) -> pd.DataFrame | None:
    """ADMET-AI 예측. 미설치면 None 을 반환하고 호출부에서 처리."""
    try:
        from admet_ai import ADMETModel
    except ImportError:
        print("!! admet_ai 가 설치되어 있지 않습니다. `pip install admet-ai`")
        return None
    print(f"ADMET-AI 예측 중 ({len(smiles)}개)...")
    model = ADMETModel()
    preds = model.predict(smiles=smiles)
    if isinstance(preds, dict):
        preds = pd.DataFrame(preds)
    preds = preds.reset_index(drop=True)
    print(f"  예측 완료: {preds.shape[1]}개 항목")
    return preds


def pick_column(df: pd.DataFrame, *candidates: str) -> str | None:
    """ADMET-AI 버전에 따라 열 이름이 다를 수 있어 유연하게 찾는다."""
    lower = {c.lower(): c for c in df.columns}
    for cand in candidates:
        for key, orig in lower.items():
            if cand.lower() in key:
                return orig
    return None


def pareto_front(df: pd.DataFrame, objectives: dict[str, bool]) -> np.ndarray:
    """objectives: {열이름: True=클수록좋음}. 비지배 해 마스크를 반환."""
    cols = [c for c in objectives if c in df.columns]
    if not cols:
        return np.ones(len(df), dtype=bool)
    mat = df[cols].to_numpy(dtype=float)
    # 최대화 기준으로 부호 정렬
    for j, c in enumerate(cols):
        if not objectives[c]:
            mat[:, j] = -mat[:, j]
    mat = np.nan_to_num(mat, nan=-np.inf)

    n = len(mat)
    keep = np.ones(n, dtype=bool)
    for i in range(n):
        if not keep[i]:
            continue
        # i 보다 모든 축에서 크거나 같고, 하나 이상에서 더 큰 해가 있으면 지배당함
        dominated = np.all(mat >= mat[i], axis=1) & np.any(mat > mat[i], axis=1)
        if dominated.any():
            keep[i] = False
    return keep


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--docking", default="experiment/results/stage4_docking_scores.csv")
    ap.add_argument("--predictions", default="experiment/results/stage3_predictions.csv")
    ap.add_argument("--top", type=int, default=20, help="최종 후보 수 상한")
    ap.add_argument("--tag", default="",
                    help="별도 실행 구분용 꼬리표. 예: _gen -> stage5_gen_final_candidates.csv "
                         "(기본값은 기존 동작과 동일)")
    args = ap.parse_args()
    tag = args.tag

    dock_path, pred_path = ROOT / args.docking, ROOT / args.predictions
    if not dock_path.exists():
        print(f"도킹 결과가 없습니다: {dock_path}")
        return 1
    df = pd.read_csv(dock_path)

    # Chemprop 예측(활성·선택성)을 붙인다
    if pred_path.exists():
        pred = pd.read_csv(pred_path)
        key = "chembl_id" if "chembl_id" in pred.columns else "smiles"
        df = df.merge(pred, on=key, how="left", suffixes=("", "_pred"))
    else:
        print(f"(경고) 예측 파일이 없어 도킹 점수만 사용합니다: {pred_path}")

    if "smiles" not in df.columns:
        print("smiles 열이 필요합니다.")
        return 1
    df = df[df["smiles"].notna()].reset_index(drop=True)
    print(f"입력 화합물 {len(df):,}개")

    # 선택성 지표 — 이 프로젝트의 핵심
    jaks = [c for c in ["JAK1", "JAK2", "JAK3"] if c in df.columns]
    if "TYK2" in df.columns and jaks:
        df["selectivity"] = df["TYK2"] - df[jaks].max(axis=1)
        print(f"선택성 지표 계산 완료 (중앙값 {df['selectivity'].median():.2f})")

    # 입력 표에 mw/logp/qed 가 이미 있을 수 있다(생성 분자 표 등).
    # 같은 이름이 두 번 들어가면 df["qed"] 가 Series 가 아니라 DataFrame 이 되어
    # 뒤의 하드 필터에서 int() 변환이 깨지므로, RDKit 으로 다시 계산한 값으로 갈아끼운다.
    props = rdkit_props(df["smiles"].tolist())
    dup = [c for c in props.columns if c in df.columns]
    if dup:
        print(f"(중복 열 교체: {', '.join(dup)})")
        df = df.drop(columns=dup)
    df = pd.concat([df, props], axis=1)

    admet = run_admet_ai(df["smiles"].tolist())
    if admet is not None:
        admet = admet.loc[:, ~admet.columns.duplicated()]
        admet = admet.drop(columns=[c for c in admet.columns if c in df.columns],
                           errors="ignore")
        df = pd.concat([df, admet], axis=1)
    df = df.loc[:, ~df.columns.duplicated()]
    df.to_csv(RESULTS / f"stage5{tag}_admet.csv", index=False)

    # --- 하드 필터 ---------------------------------------------------------
    before = len(df)
    reasons: dict[str, int] = {}
    mask = pd.Series(True, index=df.index)

    herg = pick_column(df, "hERG")
    ames = pick_column(df, "AMES", "mutagen")
    logs = pick_column(df, "solubility_aqsoldb", "solubility", "logS")

    for col, limit, direction, label in [
        (herg, HARD_FILTERS["herg_max"], "max", "hERG"),
        (ames, HARD_FILTERS["ames_max"], "max", "Ames"),
        (logs, HARD_FILTERS["logs_min"], "min", "용해도"),
        ("qed", HARD_FILTERS["qed_min"], "min", "QED"),
    ]:
        if col and col in df.columns:
            bad = (df[col] > limit) if direction == "max" else (df[col] < limit)
            bad = bad.fillna(False)
            reasons[label] = int(bad.sum())
            mask &= ~bad

    kept = df[mask].copy()
    print(f"\n하드 필터: {before} -> {len(kept)}개")
    for k, v in reasons.items():
        print(f"  {k} 탈락 {v}개")

    # --- Pareto 선정 -------------------------------------------------------
    objectives = {}
    if "cnn_affinity" in kept.columns:
        objectives["cnn_affinity"] = True
    if "TYK2" in kept.columns:
        objectives["TYK2"] = True
    if "selectivity" in kept.columns:
        objectives["selectivity"] = True
    if logs and logs in kept.columns:
        objectives[logs] = True

    front = pareto_front(kept, objectives)
    kept["pareto_front"] = front
    final = kept[front].copy()
    print(f"Pareto front: {len(final)}개 (평가 축 {list(objectives)})")

    # 상한을 넘으면 선택성 -> 도킹 순으로 정렬해 자른다
    sort_cols = [c for c in ["selectivity", "cnn_affinity", "TYK2"] if c in final.columns]
    if sort_cols:
        final = final.sort_values(sort_cols, ascending=False)
    if len(final) > args.top:
        print(f"  상위 {args.top}개로 축소")
        final = final.head(args.top)

    final.to_csv(RESULTS / f"stage5{tag}_final_candidates.csv", index=False)
    summary = {
        "input": before,
        "after_hard_filter": int(len(kept)),
        "hard_filter_rejections": reasons,
        "hard_filter_criteria": HARD_FILTERS,
        "pareto_objectives": {k: ("max" if v else "min") for k, v in objectives.items()},
        "pareto_front_size": int(front.sum()),
        "final_candidates": int(len(final)),
        "admet_ai_used": admet is not None,
    }
    (RESULTS / f"stage5{tag}_selection_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n최종 후보 {len(final)}개 -> stage5{tag}_final_candidates.csv")
    show = [c for c in ["chembl_id", "TYK2", "selectivity", "cnn_affinity", "qed"]
            if c in final.columns]
    if show:
        print(final[show].head(20).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
