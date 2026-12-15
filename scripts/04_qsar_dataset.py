"""
04_qsar_dataset.py
------------------
3단계 준비: JAK 패밀리 멀티태스크 QSAR 학습셋 구성 + 베이스라인 모델.

TYK2 단독 데이터만으로는 학습량이 부족하므로 JAK1/JAK2/JAK3/TYK2 를
하나의 멀티태스크 문제로 묶는다. 이렇게 하면
  (1) 적은 TYK2 데이터를 패밀리 전체 정보로 보완할 수 있고
  (2) 네 타겟 예측값의 차이로 '선택성'을 직접 점수화할 수 있다.

하는 일:
  1) scaffold split (80/10/10) — 무작위 분할보다 엄격한 일반화 평가
  2) Chemprop 용 train/val/test CSV 저장
  3) Random Forest + ECFP4 베이스라인 학습 (D-MPNN 과 성능 비교용)
  4) Chemprop 실행 명령 출력

사용법:
    python scripts/04_qsar_dataset.py
    python scripts/04_qsar_dataset.py --no-baseline

출력:
    experiment/data/processed/qsar_{train,val,test}.csv
    experiment/results/qsar_split_stats.json
    experiment/results/qsar_baseline_metrics.json
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "experiment" / "data" / "raw"
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"

TASKS = ["TYK2", "JAK1", "JAK2", "JAK3"]
SEED = 42


def scaffold_split(smiles: list[str], frac=(0.8, 0.1, 0.1), seed=SEED):
    """Bemis-Murcko 골격 기준 분할. 큰 골격 그룹부터 train 에 채운다."""
    groups: dict[str, list[int]] = defaultdict(list)
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            groups["__invalid__"].append(i)
            continue
        try:
            scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        except Exception:  # noqa: BLE001
            scaf = ""
        groups[scaf].append(i)

    rng = np.random.RandomState(seed)
    sets = sorted(groups.values(), key=lambda s: (-len(s), rng.rand()))
    n = len(smiles)
    n_train, n_val = int(frac[0] * n), int(frac[1] * n)

    train, val, test = [], [], []
    for grp in sets:
        if len(train) + len(grp) <= n_train:
            train += grp
        elif len(val) + len(grp) <= n_val:
            val += grp
        else:
            test += grp

    # 골격 그룹이 크면 val/test 가 비어버릴 수 있으므로 최소 크기를 보장한다
    need_val = max(1, int(0.05 * n))
    while len(val) < need_val and len(train) > need_val * 2:
        val.append(train.pop())
    need_test = max(1, int(0.05 * n))
    while len(test) < need_test and len(train) > need_test * 2:
        test.append(train.pop())

    return train, val, test, len(groups)


def ecfp(smiles: list[str], n_bits=2048, radius=2) -> np.ndarray:
    gen = AllChem.GetMorganGenerator(radius=radius, fpSize=n_bits)
    arr = np.zeros((len(smiles), n_bits), dtype=np.uint8)
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        fp = gen.GetFingerprint(mol)
        arr[i] = np.frombuffer(fp.ToBitString().encode(), "u1") - ord("0")
    return arr


def run_baseline(train: pd.DataFrame, test: pd.DataFrame) -> dict:
    """타겟별 Random Forest 베이스라인. D-MPNN 과 비교하기 위한 기준선."""
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.metrics import mean_squared_error, r2_score

    print("\n베이스라인 (Random Forest + ECFP4) 학습 중...")
    Xtr_all = ecfp(train["smiles"].tolist())
    Xte_all = ecfp(test["smiles"].tolist())
    metrics = {}

    for task in TASKS:
        if task not in train.columns:
            continue
        tr_mask = train[task].notna().to_numpy()
        te_mask = test[task].notna().to_numpy()
        if tr_mask.sum() < 50 or te_mask.sum() < 10:
            print(f"  {task}: 데이터 부족 (train {tr_mask.sum()}, test {te_mask.sum()}) — 건너뜀")
            continue

        model = RandomForestRegressor(
            n_estimators=300, n_jobs=-1, random_state=SEED, min_samples_leaf=2
        )
        model.fit(Xtr_all[tr_mask], train.loc[tr_mask, task].to_numpy())
        pred = model.predict(Xte_all[te_mask])
        truth = test.loc[te_mask, task].to_numpy()

        metrics[task] = {
            "n_train": int(tr_mask.sum()),
            "n_test": int(te_mask.sum()),
            "rmse": round(float(np.sqrt(mean_squared_error(truth, pred))), 3),
            "r2": round(float(r2_score(truth, pred)), 3),
        }
        print(f"  {task}: RMSE {metrics[task]['rmse']}, R2 {metrics[task]['r2']} "
              f"(train {metrics[task]['n_train']}, test {metrics[task]['n_test']})")
    return metrics


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-baseline", action="store_true")
    args = ap.parse_args()

    src = RAW / "jak_family_multitask.csv"
    if not src.exists():
        print(f"입력이 없습니다: {src}\n먼저 01_fetch_chembl.py 를 실행하세요.")
        return 1

    df = pd.read_csv(src)
    cols = ["smiles"] + [t for t in TASKS if t in df.columns]
    df = df[cols].dropna(subset=["smiles"]).drop_duplicates("smiles").reset_index(drop=True)
    print(f"전체 화합물 {len(df):,}개")
    for t in TASKS:
        if t in df.columns:
            print(f"  {t}: 라벨 {df[t].notna().sum():,}개")

    tr_idx, va_idx, te_idx, n_scaf = scaffold_split(df["smiles"].tolist())
    train, val, test = df.iloc[tr_idx], df.iloc[va_idx], df.iloc[te_idx]
    print(f"\nscaffold split: 골격 {n_scaf:,}종 -> "
          f"train {len(train):,} / val {len(val):,} / test {len(test):,}")

    PROC.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    for name, part in [("train", train), ("val", val), ("test", test)]:
        part.to_csv(PROC / f"qsar_{name}.csv", index=False)

    # 설치된 chemprop 은 train/val/test 를 한 파일의 split 열로 구분한다
    combined = pd.concat([
        train.assign(split="train"), val.assign(split="val"),
        test.assign(split="test")], ignore_index=True)
    combined.to_csv(PROC / "qsar_all_with_split.csv", index=False)

    stats = {
        "total_compounds": len(df),
        "n_scaffolds": n_scaf,
        "split": {"train": len(train), "val": len(val), "test": len(test)},
        "labels_per_task": {
            t: int(df[t].notna().sum()) for t in TASKS if t in df.columns
        },
        "split_method": "Bemis-Murcko scaffold split (80/10/10)",
    }
    (RESULTS / "qsar_split_stats.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")

    if not args.no_baseline:
        metrics = run_baseline(train, test)
        (RESULTS / "qsar_baseline_metrics.json").write_text(
            json.dumps({"model": "RandomForest-ECFP4", "per_task": metrics},
                       indent=2, ensure_ascii=False), encoding="utf-8")

    tasks = " ".join(t for t in TASKS if t in df.columns)
    print("\n" + "=" * 70)
    print("다음으로 Chemprop 멀티태스크 D-MPNN 을 학습시킵니다 (GPU):\n")
    print(f"""chemprop train \\
  --data-path experiment/data/processed/qsar_all_with_split.csv \\
  --smiles-columns smiles \\
  --target-columns {tasks} \\
  --task-type regression \\
  --splits-column split \\
  --epochs 50 --batch-size 64 \\
  --accelerator cpu \\
  --save-dir experiment/results/chemprop_multitask""")
    print("=" * 70)
    return 0


if __name__ == "__main__":
    sys.exit(main())
