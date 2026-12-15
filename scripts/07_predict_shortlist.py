"""
07_predict_shortlist.py
-----------------------
2b~3단계: 유사도 선별 -> Chemprop 멀티태스크 예측 -> 도킹 후보 확정.

2단계를 통과한 수십만 개를 전부 딥러닝 모델에 넣는 것은 낭비이므로,
먼저 알려진 JAK/TYK2 활성 화합물과의 구조 유사도로 범위를 좁힌 뒤
Chemprop 으로 네 타겟 활성을 예측하고, TYK2 선택성 기준으로 정렬한다.

Chemprop 은 admet_ai 가상환경에 이미 설치된 것을 그대로 쓴다 (CPU).

사용법:
    # 1) 유사도 선별만
    python scripts/07_predict_shortlist.py --stage similarity --keep 20000

    # 2) 예측 (chemprop 실행 파일 경로 지정)
    python scripts/07_predict_shortlist.py --stage predict ^
      --model experiment/results/chemprop_multitask ^
      --chemprop "C:/Users/DS/deep-learning1259/admet_ai/.venv/Scripts/chemprop.exe"

    # 3) 선택성 기준 상위 N개를 도킹 후보로
    python scripts/07_predict_shortlist.py --stage select --top 2500

출력:
    experiment/data/processed/stage2_similarity.parquet
    experiment/results/stage3_predictions.csv
    experiment/results/stage3_shortlist.csv
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "experiment" / "data" / "raw"
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"
TASKS = ["TYK2", "JAK1", "JAK2", "JAK3"]


def save_table(df, path: Path) -> Path:
    """parquet 으로 저장하되, 엔진이 없으면 csv.gz 로 떨어뜨린다."""
    try:
        df.to_parquet(path, index=False)
        return path
    except Exception as e:  # noqa: BLE001
        alt = path.with_suffix(".csv.gz")
        print(f"(parquet 저장 실패: {type(e).__name__}) -> {alt.name} 으로 저장합니다")
        df.to_csv(alt, index=False, compression="gzip")
        return alt


def load_table(path: Path):
    """save_table 이 저장한 파일을 확장자에 상관없이 읽는다."""
    import pandas as _pd
    if path.exists():
        return _pd.read_parquet(path)
    alt = path.with_suffix(".csv.gz")
    if alt.exists():
        return _pd.read_csv(alt)
    raise FileNotFoundError(f"{path} 또는 {alt} 가 없습니다")


def table_exists(path: Path) -> bool:
    return path.exists() or path.with_suffix(".csv.gz").exists()



def fingerprints(smiles: list[str]):
    gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
    fps, ok = [], []
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        fps.append(gen.GetFingerprint(mol))
        ok.append(i)
    return fps, ok


def stage_similarity(keep: int, min_pchembl: float) -> int:
    """알려진 활성 화합물과의 최대 Tanimoto 유사도로 후보를 좁힌다."""
    src = PROC / "stage1_filtered.parquet"
    if not table_exists(src):
        print(f"입력이 없습니다: {src}\n먼저 02_filter_properties.py 를 실행하세요.")
        return 1
    ref_path = RAW / "jak_family_multitask.csv"
    if not ref_path.exists():
        print(f"참조 활성 데이터가 없습니다: {ref_path}")
        return 1

    df = load_table(src)
    print(f"2단계 통과 화합물 {len(df):,}개")

    ref = pd.read_csv(ref_path)
    # TYK2 활성이 확실한 것들을 기준점으로 삼는다 (없으면 JAK 패밀리 전체)
    if "TYK2" in ref.columns and (ref["TYK2"] >= min_pchembl).sum() >= 20:
        actives = ref.loc[ref["TYK2"] >= min_pchembl, "smiles"].tolist()
        print(f"기준: TYK2 pChEMBL >= {min_pchembl} 인 {len(actives)}개")
    else:
        mask = ref[[t for t in TASKS if t in ref.columns]].max(axis=1) >= min_pchembl
        actives = ref.loc[mask, "smiles"].tolist()
        print(f"기준: JAK 패밀리 활성 {len(actives)}개 (TYK2 단독은 부족)")

    ref_fps, _ = fingerprints(actives)
    if not ref_fps:
        print("참조 지문을 만들지 못했습니다.")
        return 1

    print("Tanimoto 유사도 계산 중...")
    smis = df["smiles"].tolist()
    sims = np.zeros(len(smis), dtype=np.float32)
    gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
    for i, smi in enumerate(smis):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        fp = gen.GetFingerprint(mol)
        sims[i] = max(DataStructs.BulkTanimotoSimilarity(fp, ref_fps))
        if (i + 1) % 50000 == 0:
            print(f"  {i+1:,}/{len(smis):,}", flush=True)

    df["max_sim_to_actives"] = sims
    out = df.sort_values("max_sim_to_actives", ascending=False).head(keep)
    save_table(out, PROC / "stage2_similarity.parquet")

    # Chemprop 입력용 CSV
    out[["smiles"]].to_csv(PROC / "stage2_for_prediction.csv", index=False)

    stats = {
        "input": len(df),
        "reference_actives": len(actives),
        "min_pchembl": min_pchembl,
        "kept": len(out),
        "similarity_cutoff": float(out["max_sim_to_actives"].min()),
        "similarity_max": float(out["max_sim_to_actives"].max()),
    }
    (RESULTS / "stage2_similarity_stats.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{len(df):,} -> {len(out):,}개 (유사도 하한 "
          f"{stats['similarity_cutoff']:.3f})")
    return 0


def stage_predict(model: Path, chemprop_exe: str) -> int:
    """Chemprop 모델로 네 타겟 활성을 예측."""
    test_path = PROC / "stage2_for_prediction.csv"
    if not test_path.exists():
        print(f"입력이 없습니다: {test_path}\n먼저 --stage similarity 를 실행하세요.")
        return 1

    ckpt = model if model.is_absolute() else ROOT / model
    preds_path = PROC / "stage3_raw_preds.csv"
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
    base = load_table(PROC / "stage2_similarity.parquet")
    # 예측 CSV 는 입력 순서를 유지하므로 열만 붙인다
    for t in TASKS:
        hits = [c for c in preds.columns if c.lower().startswith(t.lower())]
        if hits:
            base[t] = preds[hits[0]].to_numpy()[: len(base)]

    jaks = [t for t in ["JAK1", "JAK2", "JAK3"] if t in base.columns]
    if "TYK2" in base.columns and jaks:
        base["selectivity"] = base["TYK2"] - base[jaks].max(axis=1)

    cols = ["chembl_id", "smiles"] + [t for t in TASKS if t in base.columns]
    if "selectivity" in base.columns:
        cols.append("selectivity")
    base[cols].to_csv(RESULTS / "stage3_predictions.csv", index=False)
    print(f"예측 완료: {len(base):,}개 -> stage3_predictions.csv")
    if "selectivity" in base.columns:
        print(f"  선택성 중앙값 {base['selectivity'].median():.2f}, "
              f"최대 {base['selectivity'].max():.2f}")
    return 0


def stage_select(top: int, min_tyk2: float) -> int:
    """도킹에 넘길 후보를 확정."""
    src = RESULTS / "stage3_predictions.csv"
    if not src.exists():
        print(f"예측 결과가 없습니다: {src}")
        return 1
    df = pd.read_csv(src)
    before = len(df)

    if "TYK2" in df.columns:
        df = df[df["TYK2"] >= min_tyk2]
        print(f"TYK2 예측 pIC50 >= {min_tyk2}: {before:,} -> {len(df):,}")

    sort_cols = [c for c in ["selectivity", "TYK2"] if c in df.columns]
    if sort_cols:
        df = df.sort_values(sort_cols, ascending=False)
    out = df.head(top)
    out.to_csv(RESULTS / "stage3_shortlist.csv", index=False)

    (RESULTS / "stage3_selection_stats.json").write_text(json.dumps({
        "input": before,
        "after_potency_filter": len(df),
        "shortlist": len(out),
        "min_tyk2_pchembl": min_tyk2,
        "sorted_by": sort_cols,
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"도킹 후보 {len(out):,}개 -> stage3_shortlist.csv")
    show = [c for c in ["chembl_id", "TYK2", "selectivity"] if c in out.columns]
    print(out[show].head(10).to_string(index=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True,
                    choices=["similarity", "predict", "select"])
    ap.add_argument("--keep", type=int, default=20000)
    ap.add_argument("--min-pchembl", type=float, default=7.0)
    ap.add_argument("--model", type=Path,
                    default=Path("experiment/results/chemprop_multitask/model_0/best.pt"))
    ap.add_argument("--chemprop", default="chemprop",
                    help="chemprop 실행 파일 경로")
    ap.add_argument("--top", type=int, default=2500)
    ap.add_argument("--min-tyk2", type=float, default=6.0)
    args = ap.parse_args()

    RESULTS.mkdir(parents=True, exist_ok=True)
    PROC.mkdir(parents=True, exist_ok=True)

    if args.stage == "similarity":
        return stage_similarity(args.keep, args.min_pchembl)
    if args.stage == "predict":
        return stage_predict(args.model, args.chemprop)
    return stage_select(args.top, args.min_tyk2)


if __name__ == "__main__":
    sys.exit(main())
