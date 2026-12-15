"""
08_expand_chemical_space.py
---------------------------
6단계: 상위 후보로부터 새로운 분자 구조를 생성해 탐색 공간을 넓힌다.

ChEMBL 은 '이미 합성된 분자' 목록이므로, 거기에만 의존하면 탐색 범위가
기존 화학 공간에 갇힌다. 상위 후보의 구조를 변형·재조합해 ChEMBL 에 없는
분자를 만들고, 이를 다시 3~5단계에 투입해 더 나은 후보를 찾는다.

두 가지 방식을 지원한다.

  brics  (기본) RDKit BRICS 기반. 상위 후보를 결합 가능한 조각으로 쪼갠 뒤
         재조합해 신규 분자를 만든다. 추가 다운로드가 필요 없다.
  reinvent  REINVENT4 의 사전학습 모델로 생성. priors 파일이 있어야 한다.

사용법:
    python scripts/08_expand_chemical_space.py --n 2000
    python scripts/08_expand_chemical_space.py --mode reinvent

출력:
    experiment/results/stage6_generated.csv          신규 구조
    experiment/results/stage6_generation_stats.json  생성·필터 통계
    experiment/data/processed/stage6_for_prediction.csv
"""

from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS, Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "experiment" / "data" / "raw"
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"
REINVENT_DIR = Path("C:/Users/DS/deep-learning1259/REINVENT4")

# 생성된 분자에도 2단계와 같은 기준을 적용한다
LIMITS = {"mw": (250, 550), "logp": (-1, 5), "hbd": 5, "hba": 10,
          "tpsa": 140, "rotb": 10, "qed": 0.35}


def acceptable(mol) -> bool:
    try:
        return (
            LIMITS["mw"][0] <= Descriptors.MolWt(mol) <= LIMITS["mw"][1]
            and LIMITS["logp"][0] <= Crippen.MolLogP(mol) <= LIMITS["logp"][1]
            and Lipinski.NumHDonors(mol) <= LIMITS["hbd"]
            and Lipinski.NumHAcceptors(mol) <= LIMITS["hba"]
            and rdMolDescriptors.CalcTPSA(mol) <= LIMITS["tpsa"]
            and Lipinski.NumRotatableBonds(mol) <= LIMITS["rotb"]
            and QED.qed(mol) >= LIMITS["qed"]
        )
    except Exception:  # noqa: BLE001
        return False


def load_seeds(seed_file: Path, top: int) -> list[str]:
    if not seed_file.exists():
        print(f"씨앗 구조 파일이 없습니다: {seed_file}")
        return []
    df = pd.read_csv(seed_file)
    if "smiles" not in df.columns:
        print("smiles 열이 없습니다.")
        return []
    sort_cols = [c for c in ["selectivity", "cnn_affinity", "TYK2"] if c in df.columns]
    if sort_cols:
        df = df.sort_values(sort_cols, ascending=False)
    return df["smiles"].dropna().head(top).tolist()


def known_smiles() -> set[str]:
    """ChEMBL 에 이미 있는 구조인지 판단하기 위한 집합."""
    known = set()
    for f in [RAW / "jak_family_multitask.csv"]:
        if f.exists():
            d = pd.read_csv(f)
            if "smiles" in d.columns:
                for s in d["smiles"].dropna():
                    m = Chem.MolFromSmiles(s)
                    if m:
                        known.add(Chem.MolToSmiles(m))
    return known


def generate_brics(seeds: list[str], n_target: int, seed_val: int) -> tuple[list[dict], dict]:
    """상위 후보를 BRICS 조각으로 분해한 뒤 재조합한다."""
    random.seed(seed_val)
    mols = [m for m in (Chem.MolFromSmiles(s) for s in seeds) if m is not None]
    print(f"씨앗 구조 {len(mols)}개")

    fragments: set[str] = set()
    for m in mols:
        fragments |= BRICS.BRICSDecompose(m)
    print(f"BRICS 조각 {len(fragments)}개 추출")
    if len(fragments) < 4:
        print("조각이 너무 적어 생성이 어렵습니다.")
        return [], {}

    frag_mols = [Chem.MolFromSmiles(f) for f in fragments]
    frag_mols = [f for f in frag_mols if f is not None]

    seed_canon = {Chem.MolToSmiles(m) for m in mols}
    seed_scaffolds = {MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in mols}

    print(f"신규 분자 생성 중 (목표 {n_target}개)...")
    out: list[dict] = []
    seen: set[str] = set()
    builder = BRICS.BRICSBuild(frag_mols, scrambleReagents=True, maxDepth=3)

    attempts = 0
    for mol in builder:
        attempts += 1
        if attempts > n_target * 60 or len(out) >= n_target:
            break
        try:
            mol.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(mol)
        except Exception:  # noqa: BLE001
            continue
        smi = Chem.MolToSmiles(mol)
        if smi in seen or smi in seed_canon:
            continue
        seen.add(smi)
        if not acceptable(mol):
            continue
        try:
            scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
        except Exception:  # noqa: BLE001
            scaf = ""
        out.append({
            "gen_id": f"GEN{len(out):05d}",
            "smiles": smi,
            "scaffold": scaf,
            "novel_scaffold": scaf not in seed_scaffolds,
            "mw": round(Descriptors.MolWt(mol), 1),
            "logp": round(Crippen.MolLogP(mol), 2),
            "qed": round(QED.qed(mol), 3),
        })
        if len(out) % 250 == 0:
            print(f"  {len(out)}개 (시도 {attempts})", flush=True)

    stats = {
        "method": "RDKit BRICS recombination",
        "seed_molecules": len(mols),
        "brics_fragments": len(fragments),
        "attempts": attempts,
        "generated": len(out),
        "property_filter": LIMITS,
    }
    return out, stats


def write_reinvent_config(seeds: list[str], n_target: int) -> int:
    """REINVENT4 용 설정 파일과 입력을 만들어둔다 (priors 필요)."""
    cfg_dir = ROOT / "experiment" / "reinvent"
    cfg_dir.mkdir(parents=True, exist_ok=True)
    smi_path = cfg_dir / "seeds.smi"
    smi_path.write_text("\n".join(seeds) + "\n", encoding="utf-8")

    priors = REINVENT_DIR / "priors"
    prior_file = priors / "mol2mol_similarity.prior"
    toml = f"""run_type = "sampling"
device = "cpu"
json_out_config = "sampling.json"

[parameters]
model_file = "{prior_file.as_posix()}"
smiles_file = "{smi_path.as_posix()}"
sample_strategy = "multinomial"
output_file = "{(cfg_dir / 'generated.csv').as_posix()}"
num_smiles = {n_target}
unique_molecules = true
randomize_smiles = true
"""
    cfg_path = cfg_dir / "sampling.toml"
    cfg_path.write_text(toml, encoding="utf-8")

    print(f"설정 파일 생성: {cfg_path}")
    if not prior_file.exists():
        print("\n!! REINVENT 사전학습 모델이 없습니다.")
        print(f"   필요한 파일: {prior_file}")
        print("   REINVENT4 저장소의 priors 폴더를 받아야 합니다.")
        print("   받은 뒤 아래 명령으로 실행하세요:\n")
    else:
        print("\n아래 명령으로 실행하세요:\n")
    venv = Path("C:/Users/DS/deep-learning1259/reinvent4-venv/Scripts/reinvent.exe")
    print(f'   "{venv}" {cfg_path}')
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="brics", choices=["brics", "reinvent"])
    ap.add_argument("--seeds", type=Path,
                    default=Path("experiment/results/stage5_final_candidates.csv"))
    ap.add_argument("--top", type=int, default=20, help="씨앗으로 쓸 상위 후보 수")
    ap.add_argument("--n", type=int, default=2000, help="생성할 분자 수")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    RESULTS.mkdir(parents=True, exist_ok=True)
    PROC.mkdir(parents=True, exist_ok=True)

    seed_file = args.seeds if args.seeds.is_absolute() else ROOT / args.seeds
    seeds = load_seeds(seed_file, args.top)
    if not seeds:
        # 5단계 결과가 아직 없으면 도킹 상위 후보로 대체
        alt = RESULTS / "stage4_docking_scores.csv"
        seeds = load_seeds(alt, args.top)
        if not seeds:
            print("씨앗으로 쓸 후보가 없습니다. 5단계를 먼저 끝내세요.")
            return 1
        print(f"(5단계 결과가 없어 도킹 상위 {len(seeds)}개를 씨앗으로 사용)")

    if args.mode == "reinvent":
        return write_reinvent_config(seeds, args.n)

    generated, stats = generate_brics(seeds, args.n, args.seed)
    if not generated:
        return 1

    df = pd.DataFrame(generated)
    known = known_smiles()
    df["in_chembl_actives"] = df["smiles"].isin(known)
    stats["novel_vs_known_actives"] = int((~df["in_chembl_actives"]).sum())
    stats["novel_scaffolds"] = int(df["novel_scaffold"].sum())

    df.to_csv(RESULTS / "stage6_generated.csv", index=False)
    df[["smiles"]].to_csv(PROC / "stage6_for_prediction.csv", index=False)
    (RESULTS / "stage6_generation_stats.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n생성 완료: {len(df):,}개")
    print(f"  새로운 골격: {stats['novel_scaffolds']:,}개")
    print(f"  기존 활성 화합물과 겹치지 않음: {stats['novel_vs_known_actives']:,}개")
    print("\n이 분자들을 3~5단계에 다시 투입하려면:")
    print("  Chemprop 예측 -> 도킹 -> ADMET (RUNBOOK.md 6단계 참고)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
