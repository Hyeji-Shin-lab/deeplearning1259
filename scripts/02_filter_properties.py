"""
02_filter_properties.py
-----------------------
1-2단계: ChEMBL 전체 화합물(약 2.9M)에 물리화학적 필터를 병렬로 적용.

CPU 코어를 모두 써서 (multiprocessing) 청크 단위로 처리한다.
각 필터에서 몇 개가 탈락했는지 기록해두고 (보고서 깔때기 그림용),
통과한 화합물의 물성 값을 함께 저장한다 (분포 그림 + 5단계 Pareto 선정용).

사용법:
    python scripts/02_filter_properties.py
    python scripts/02_filter_properties.py --workers 8 --chunk 50000
    python scripts/02_filter_properties.py --limit 100000     # 빠른 테스트

출력:
    experiment/data/processed/stage1_filtered.parquet
    experiment/data/processed/stage1_property_sample.parquet   (필터 전 분포용 샘플)
    experiment/results/stage1_filter_stats.json
"""

from __future__ import annotations

import argparse
import gzip
import json
import multiprocessing as mp
import sys
import time
from collections import Counter
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "experiment" / "data" / "raw"
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"

# --- 필터 기준 -------------------------------------------------------------
# 키나아제 억제제의 일반적인 물성 범위 + Lipinski/Veber.
CRITERIA = {
    "mw_min": 250.0, "mw_max": 550.0,
    "logp_min": -1.0, "logp_max": 5.0,
    "hbd_max": 5, "hba_max": 10,
    "tpsa_max": 140.0,
    "rotb_max": 10,
    "heavy_min": 17, "heavy_max": 40,
    "rings_min": 2,
    "max_charge": 1,
}
ALLOWED_ELEMENTS = {"H", "C", "N", "O", "F", "S", "Cl", "Br", "I", "P"}

_catalog = None
_chooser = None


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



def _init_worker() -> None:
    """워커 프로세스마다 PAINS 카탈로그를 한 번만 만든다."""
    global _catalog, _chooser
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    _catalog = FilterCatalog(params)
    _chooser = rdMolStandardize.LargestFragmentChooser()


def evaluate(smiles: str):
    """한 분자를 평가. (통과여부, 탈락사유, 물성dict) 반환."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False, "parse_error", None

    # 염 제거: 가장 큰 조각만 남긴다
    mol = _chooser.choose(mol)
    if mol is None or mol.GetNumAtoms() == 0:
        return False, "parse_error", None

    syms = {a.GetSymbol() for a in mol.GetAtoms()}
    if not syms <= ALLOWED_ELEMENTS:
        return False, "element", None

    props = {
        "mw": Descriptors.MolWt(mol),
        "logp": Crippen.MolLogP(mol),
        "hbd": Lipinski.NumHDonors(mol),
        "hba": Lipinski.NumHAcceptors(mol),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "rotb": Lipinski.NumRotatableBonds(mol),
        "heavy": mol.GetNumHeavyAtoms(),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "charge": abs(Chem.GetFormalCharge(mol)),
        "qed": None,
        "smiles_std": Chem.MolToSmiles(mol),
    }
    try:
        from rdkit.Chem import QED
        props["qed"] = QED.qed(mol)
    except Exception:  # noqa: BLE001
        pass

    c = CRITERIA
    checks = [
        ("mw", c["mw_min"] <= props["mw"] <= c["mw_max"]),
        ("logp", c["logp_min"] <= props["logp"] <= c["logp_max"]),
        ("hbd", props["hbd"] <= c["hbd_max"]),
        ("hba", props["hba"] <= c["hba_max"]),
        ("tpsa", props["tpsa"] <= c["tpsa_max"]),
        ("rotb", props["rotb"] <= c["rotb_max"]),
        ("heavy", c["heavy_min"] <= props["heavy"] <= c["heavy_max"]),
        ("rings", props["rings"] >= c["rings_min"]),
        ("charge", props["charge"] <= c["max_charge"]),
    ]
    for name, ok in checks:
        if not ok:
            return False, name, props

    if _catalog.HasMatch(mol):
        entry = _catalog.GetFirstMatch(mol)
        return False, f"substructure:{entry.GetDescription()[:40]}", props

    return True, None, props


def process_chunk(chunk: list[tuple[str, str]]):
    """(chembl_id, smiles) 리스트를 받아 통과 목록과 탈락 사유 집계를 반환."""
    passed, sample, reasons = [], [], Counter()
    for cid, smi in chunk:
        ok, reason, props = evaluate(smi)
        if props is not None and len(sample) < 60:
            # 필터 전 물성 분포 그림을 위한 샘플 (청크마다 소량)
            sample.append({"chembl_id": cid, **{k: v for k, v in props.items()
                                                if k != "smiles_std"}})
        if ok:
            passed.append({"chembl_id": cid, "smiles": props["smiles_std"],
                           **{k: v for k, v in props.items() if k != "smiles_std"}})
        else:
            reasons[reason] += 1
    return passed, sample, reasons


def read_chunks(path: Path, chunk_size: int, limit: int | None):
    """chemreps.txt.gz 를 스트리밍으로 읽어 (id, smiles) 청크를 내보낸다."""
    n = 0
    buf: list[tuple[str, str]] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline()  # chembl_id, canonical_smiles, inchi, inchi_key
        if "chembl_id" not in header:
            raise RuntimeError(f"예상과 다른 헤더입니다: {header[:80]}")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 or not parts[1]:
                continue
            buf.append((parts[0], parts[1]))
            n += 1
            if len(buf) >= chunk_size:
                yield buf
                buf = []
            if limit and n >= limit:
                break
    if buf:
        yield buf


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, mp.cpu_count() - 1))
    ap.add_argument("--chunk", type=int, default=20000)
    ap.add_argument("--limit", type=int, default=None, help="테스트용 상한")
    args = ap.parse_args()

    src = RAW / "chembl_chemreps.txt.gz"
    if not src.exists():
        print(f"입력 파일이 없습니다: {src}\n먼저 01_fetch_chembl.py 를 실행하세요.")
        return 1

    PROC.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    print(f"워커 {args.workers}개, 청크 {args.chunk}개씩 병렬 처리 시작", flush=True)
    t0 = time.time()
    total = 0
    all_passed: list[dict] = []
    all_sample: list[dict] = []
    reasons: Counter = Counter()

    with mp.Pool(args.workers, initializer=_init_worker) as pool:
        chunks = read_chunks(src, args.chunk, args.limit)
        for passed, sample, rsn in pool.imap_unordered(process_chunk, chunks):
            all_passed.extend(passed)
            all_sample.extend(sample)
            reasons.update(rsn)
            total += sum(rsn.values()) + len(passed)
            if total % (args.chunk * 10) < args.chunk:
                el = time.time() - t0
                print(f"  {total:,}개 처리 / 통과 {len(all_passed):,}개 "
                      f"({el:.0f}초, {total/max(el,1):.0f}/s)", flush=True)

    df = pd.DataFrame(all_passed)
    out_main = save_table(df, PROC / "stage1_filtered.parquet")
    save_table(pd.DataFrame(all_sample), PROC / "stage1_property_sample.parquet")
    print(f"저장: {out_main.name}")

    # 기질(substructure) 탈락은 세부 패턴이 많으므로 묶어서 집계
    grouped: Counter = Counter()
    for k, v in reasons.items():
        grouped["substructure" if k.startswith("substructure") else k] += v

    stats = {
        "input_compounds": total,
        "passed": len(df),
        "pass_rate": round(len(df) / total, 4) if total else 0,
        "rejected_by": dict(grouped.most_common()),
        "criteria": CRITERIA,
        "elapsed_sec": round(time.time() - t0, 1),
        "workers": args.workers,
    }
    with open(RESULTS / "stage1_filter_stats.json", "w", encoding="utf-8") as f:
        json.dump(stats, f, indent=2, ensure_ascii=False)

    print(f"\n완료: {total:,}개 중 {len(df):,}개 통과 "
          f"({stats['pass_rate']:.1%}, {stats['elapsed_sec']:.0f}초)")
    print("탈락 사유 상위:")
    for k, v in grouped.most_common(8):
        print(f"  {k:<16} {v:,}")
    return 0


if __name__ == "__main__":
    # Windows 에서 multiprocessing 을 쓰려면 이 가드가 반드시 필요하다
    mp.freeze_support()
    sys.exit(main())
