"""
11_screen_generated.py
----------------------
6b단계: BRICS 로 생성한 신규 구조를 본 파이프라인과 같은 깔때기에 통과시킨다.

08_expand_chemical_space.py 가 만든 분자는 학습 데이터 분포 밖에 있을 수 있어
Chemprop 예측값만으로는 근거가 약하다. 본 파이프라인과 동일하게
  Chemprop 예측 -> 활성·선택성 기준 상위 선별 -> (도킹 -> ADMET)
순으로 좁힌 뒤, 구조 기반 도킹으로 교차 검증한다.

07_predict_shortlist.py 는 입출력 경로가 stage2/stage3 로 고정되어 있어
그대로 쓰면 기존 결과를 덮어쓴다. 그래서 생성 분자 전용으로 분리했다.

사용법:
    python scripts/11_screen_generated.py --stage predict \
      --chemprop "C:/Users/DS/deep-learning1259/admet_ai/.venv/Scripts/chemprop.exe"
    python scripts/11_screen_generated.py --stage select --top 400

출력:
    experiment/data/processed/stage6_raw_preds.csv
    experiment/results/stage6_predictions.csv
    experiment/results/stage6_shortlist.csv      <- 도킹 입력
    experiment/results/stage6_selection_stats.json
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"
TASKS = ["TYK2", "JAK1", "JAK2", "JAK3"]


def stage_predict(model: Path, chemprop_exe: str) -> int:
    test_path = PROC / "stage6_for_prediction.csv"
    if not test_path.exists():
        print(f"입력이 없습니다: {test_path}\n먼저 08_expand_chemical_space.py 를 실행하세요.")
        return 1

    gen_path = RESULTS / "stage6_generated.csv"
    if not gen_path.exists():
        print(f"생성 분자 표가 없습니다: {gen_path}")
        return 1

    ckpt = model if model.is_absolute() else ROOT / model
    preds_path = PROC / "stage6_raw_preds.csv"
    cmd = [
        chemprop_exe, "predict",
        "--test-path", str(test_path),
        "--model-path", str(ckpt),
        "--preds-path", str(preds_path),
    ]
    print("실행:", " ".join(cmd))
    r = subprocess.run(cmd, text=True)
    if r.returncode != 0:
        print(f"\nchemprop predict 실패 (code {r.returncode})")
        return 1

    preds = pd.read_csv(preds_path)
    base = pd.read_csv(gen_path)
    if len(preds) != len(base):
        print(f"(주의) 예측 {len(preds)}행 vs 생성 분자 {len(base)}행 — 앞에서부터 맞춥니다")

    # 예측 CSV 는 입력 순서를 유지하므로 열만 붙인다
    for t in TASKS:
        hits = [c for c in preds.columns if c.lower().startswith(t.lower())]
        if hits:
            base[t] = preds[hits[0]].to_numpy()[: len(base)]

    jaks = [t for t in ["JAK1", "JAK2", "JAK3"] if t in base.columns]
    if "TYK2" in base.columns and jaks:
        base["selectivity"] = base["TYK2"] - base[jaks].max(axis=1)

    # 도킹 스크립트가 chembl_id 열을 요구하므로 gen_id 를 그대로 복사해 둔다
    if "gen_id" in base.columns:
        base["chembl_id"] = base["gen_id"]

    base.to_csv(RESULTS / "stage6_predictions.csv", index=False)
    print(f"예측 완료: {len(base):,}개 -> stage6_predictions.csv")
    if "selectivity" in base.columns:
        print(f"  TYK2 중앙값 {base['TYK2'].median():.2f}, 최대 {base['TYK2'].max():.2f}")
        print(f"  선택성 중앙값 {base['selectivity'].median():.2f}, "
              f"최대 {base['selectivity'].max():.2f}")
    return 0


def stage_select(top: int, min_tyk2: float) -> int:
    src = RESULTS / "stage6_predictions.csv"
    if not src.exists():
        print(f"예측 결과가 없습니다: {src}\n먼저 --stage predict 를 실행하세요.")
        return 1
    df = pd.read_csv(src)
    before = len(df)

    # 기존 활성 화합물과 겹치는 분자는 '신규 구조'가 아니므로 제외
    if "in_chembl_actives" in df.columns:
        df = df[~df["in_chembl_actives"].astype(bool)]
        print(f"기존 활성과 중복 제거: {before:,} -> {len(df):,}")

    after_dup = len(df)
    if "TYK2" in df.columns:
        df = df[df["TYK2"] >= min_tyk2]
        print(f"TYK2 예측 pIC50 >= {min_tyk2}: {after_dup:,} -> {len(df):,}")

    sort_cols = [c for c in ["selectivity", "TYK2"] if c in df.columns]
    if sort_cols:
        df = df.sort_values(sort_cols, ascending=False)
    out = df.head(top)

    cols = [c for c in ["chembl_id", "gen_id", "smiles", "scaffold", "novel_scaffold",
                        "mw", "logp", "qed", *TASKS, "selectivity"] if c in out.columns]
    out[cols].to_csv(RESULTS / "stage6_shortlist.csv", index=False)

    (RESULTS / "stage6_selection_stats.json").write_text(json.dumps({
        "generated": before,
        "after_duplicate_filter": after_dup,
        "after_potency_filter": len(df),
        "shortlist": len(out),
        "min_tyk2_pchembl": min_tyk2,
        "sorted_by": sort_cols,
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n도킹 후보 {len(out):,}개 -> stage6_shortlist.csv")
    show = [c for c in ["gen_id", "TYK2", "selectivity", "qed"] if c in out.columns]
    if show:
        print(out[show].head(10).to_string(index=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["predict", "select"])
    ap.add_argument("--model", type=Path,
                    default=Path("experiment/results/chemprop_multitask/model_0/best.pt"))
    ap.add_argument("--chemprop", default="chemprop", help="chemprop 실행 파일 경로")
    ap.add_argument("--top", type=int, default=400)
    ap.add_argument("--min-tyk2", type=float, default=6.0)
    args = ap.parse_args()

    RESULTS.mkdir(parents=True, exist_ok=True)
    PROC.mkdir(parents=True, exist_ok=True)

    if args.stage == "predict":
        return stage_predict(args.model, args.chemprop)
    return stage_select(args.top, args.min_tyk2)


if __name__ == "__main__":
    sys.exit(main())
