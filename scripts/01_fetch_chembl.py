"""
01_fetch_chembl.py
------------------
ChEMBL 원시 데이터 수집.

(1) 전체 화합물 SMILES 덤프 (chembl_XX_chemreps.txt.gz, 약 2.9M 화합물)
(2) JAK1 / JAK2 / JAK3 / TYK2 4개 타겟의 생물활성 데이터 (멀티태스크 QSAR 학습용)

사용법 (학교 PC, conda 환경 tyk2 활성화 후):
    python scripts/01_fetch_chembl.py
    python scripts/01_fetch_chembl.py --skip-dump      # 덤프 이미 받았으면
    python scripts/01_fetch_chembl.py --only-dump

출력:
    experiment/data/raw/chembl_chemreps.txt.gz
    experiment/data/raw/activities_<GENE>.csv
    experiment/data/raw/fetch_summary.json
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "experiment" / "data" / "raw"

CHEMBL_FTP = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/"
API = "https://www.ebi.ac.uk/chembl/api/data"

# JAK 패밀리 4종. UniProt accession 으로 조회해서 ChEMBL target id 를 찾는다
# (target id 를 하드코딩하면 ChEMBL 버전이 바뀔 때 깨지므로).
TARGETS = {
    "TYK2": "P29597",
    "JAK1": "P23458",
    "JAK2": "O60674",
    "JAK3": "P52333",
}

ACTIVITY_TYPES = ["IC50", "Ki", "Kd"]
SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "tyk2-vs/1.0 (coursework)"})


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ----------------------------------------------------------------------------
# (1) 전체 화합물 덤프
# ----------------------------------------------------------------------------
def find_chemreps_url() -> str:
    """latest 디렉터리 목록에서 chembl_XX_chemreps.txt.gz 파일명을 찾는다."""
    r = SESSION.get(CHEMBL_FTP, timeout=60)
    r.raise_for_status()
    names = re.findall(r'chembl_(\d+)_chemreps\.txt\.gz', r.text)
    if not names:
        raise RuntimeError("chemreps 파일을 찾지 못했습니다. FTP 경로를 확인하세요.")
    version = max(int(n) for n in names)
    log(f"ChEMBL 버전 감지: {version}")
    return f"{CHEMBL_FTP}chembl_{version}_chemreps.txt.gz", version


def download(url: str, dest: Path) -> None:
    """이어받기 지원 다운로드."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    pos = dest.stat().st_size if dest.exists() else 0
    headers = {"Range": f"bytes={pos}-"} if pos else {}
    with SESSION.get(url, headers=headers, stream=True, timeout=120) as r:
        if r.status_code == 416:  # 이미 완료
            log(f"이미 받아져 있음: {dest.name}")
            return
        r.raise_for_status()
        total = int(r.headers.get("Content-Length", 0)) + pos
        mode = "ab" if pos else "wb"
        done = pos
        last = 0.0
        with open(dest, mode) as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                f.write(chunk)
                done += len(chunk)
                if total and time.time() - last > 5:
                    log(f"  {done/1e6:.0f} / {total/1e6:.0f} MB ({done/total:.0%})")
                    last = time.time()
    log(f"완료: {dest.name} ({dest.stat().st_size/1e6:.0f} MB)")


# ----------------------------------------------------------------------------
# (2) 생물활성 데이터
# ----------------------------------------------------------------------------
def resolve_target(accession: str) -> list[str]:
    """UniProt accession -> 사람 단일 단백질 ChEMBL target id 목록."""
    r = SESSION.get(
        f"{API}/target.json",
        params={
            "target_components__accession": accession,
            "target_type": "SINGLE PROTEIN",
            "organism": "Homo sapiens",
            "limit": 20,
        },
        timeout=60,
    )
    r.raise_for_status()
    ids = [t["target_chembl_id"] for t in r.json()["targets"]]
    if not ids:
        raise RuntimeError(f"{accession} 에 해당하는 타겟을 찾지 못했습니다.")
    return ids


def fetch_activities(gene: str, accession: str) -> pd.DataFrame:
    """한 타겟의 결합 활성 데이터를 페이지 단위로 모두 수집."""
    target_ids = resolve_target(accession)
    log(f"{gene}: target {target_ids}")

    fields = [
        "molecule_chembl_id", "canonical_smiles", "standard_type",
        "standard_relation", "standard_value", "standard_units",
        "pchembl_value", "assay_chembl_id", "target_chembl_id",
        "assay_type", "data_validity_comment",
    ]
    params = {
        "target_chembl_id__in": ",".join(target_ids),
        "standard_type__in": ",".join(ACTIVITY_TYPES),
        "assay_type": "B",                 # binding assay 만
        "limit": 1000,
        "only": ",".join(fields),
    }

    rows: list[dict] = []
    url = f"{API}/activity.json"
    page = 0
    while url:
        r = SESSION.get(url, params=params if page == 0 else None, timeout=120)
        r.raise_for_status()
        data = r.json()
        rows.extend(data["activities"])
        page += 1
        if page % 5 == 0:
            log(f"  {gene}: {len(rows)}건 수집")
        nxt = data["page_meta"].get("next")
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else None

    df = pd.DataFrame(rows)
    log(f"{gene}: 총 {len(df)}건")
    return df


def clean_activities(df: pd.DataFrame, gene: str) -> pd.DataFrame:
    """QSAR 학습에 쓸 수 있게 정리: pChEMBL 기준, 중복은 화합물별 중앙값."""
    if df.empty:
        return df
    df = df[df["canonical_smiles"].notna()].copy()
    df = df[df["data_validity_comment"].isna()]
    df = df[df["standard_relation"].isin(["=", None])]
    df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")
    df = df[df["pchembl_value"].notna()]
    agg = (
        df.groupby("molecule_chembl_id")
        .agg(
            smiles=("canonical_smiles", "first"),
            pchembl=("pchembl_value", "median"),
            n_records=("pchembl_value", "size"),
        )
        .reset_index()
    )
    agg["gene"] = gene
    log(f"{gene}: 정리 후 고유 화합물 {len(agg)}개 "
        f"(pChEMBL 중앙값 {agg['pchembl'].median():.2f})")
    return agg


# ----------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-dump", action="store_true", help="전체 화합물 덤프 건너뛰기")
    ap.add_argument("--only-dump", action="store_true", help="덤프만 받기")
    args = ap.parse_args()

    RAW.mkdir(parents=True, exist_ok=True)
    summary: dict = {"fetched_at": time.strftime("%Y-%m-%d %H:%M:%S")}

    if not args.skip_dump:
        url, version = find_chemreps_url()
        summary["chembl_version"] = version
        download(url, RAW / "chembl_chemreps.txt.gz")

    if not args.only_dump:
        results = {}
        # 4개 타겟을 병렬로 수집 (네트워크 대기 시간이 대부분이라 스레드로 충분)
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(fetch_activities, g, a): g for g, a in TARGETS.items()}
            for fut in as_completed(futs):
                gene = futs[fut]
                try:
                    results[gene] = fut.result()
                except Exception as e:  # noqa: BLE001
                    log(f"!! {gene} 수집 실패: {e}")

        cleaned = []
        for gene, raw_df in results.items():
            raw_df.to_csv(RAW / f"activities_{gene}_raw.csv", index=False)
            c = clean_activities(raw_df, gene)
            c.to_csv(RAW / f"activities_{gene}.csv", index=False)
            cleaned.append(c)
            summary[f"{gene}_raw_records"] = len(raw_df)
            summary[f"{gene}_compounds"] = len(c)

        if cleaned:
            allc = pd.concat(cleaned, ignore_index=True)
            wide = allc.pivot_table(
                index="smiles", columns="gene", values="pchembl", aggfunc="median"
            ).reset_index()
            wide.to_csv(RAW / "jak_family_multitask.csv", index=False)
            summary["multitask_rows"] = len(wide)
            log(f"멀티태스크 학습셋: {len(wide)}개 화합물 -> jak_family_multitask.csv")
            for g in TARGETS:
                if g in wide.columns:
                    log(f"  {g}: 라벨 있는 화합물 {wide[g].notna().sum()}개")

    with open(RAW / "fetch_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    log("fetch_summary.json 저장 완료")
    return 0


if __name__ == "__main__":
    sys.exit(main())
