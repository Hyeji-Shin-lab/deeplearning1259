"""
03_prepare_protein.py
---------------------
타겟 단백질 구조 준비: TYK2 JH2 도메인.

기본 구조는 8S9A (TAK-279 복합체, X-ray 1.83 A).
대조군으로 6NZP (데우크라바시티닙 복합체)도 함께 받아 포켓 비교에 쓴다.

하는 일:
  1) RCSB 에서 PDB 파일 다운로드
  2) 물/이온/완충용액 분자를 제거한 수용체(receptor) 생성
  3) 결합해 있던 리간드를 따로 추출 -> GNINA --autobox_ligand 용 기준 리간드
  4) 포켓 중심 좌표와 박스 크기를 JSON 으로 기록 (보고서 재현용)

사용법:
    python scripts/03_prepare_protein.py
    python scripts/03_prepare_protein.py --pdb 6NZP

출력:
    protein/<PDB>_receptor.pdb
    protein/<PDB>_ligand.sdf
    protein/<PDB>_pocket.json
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import requests
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
PROTEIN = ROOT / "protein"
RCSB = "https://files.rcsb.org/download/{pdb}.pdb"

# 결정화 과정에서 들어간 분자들 — 리간드 후보에서 제외
EXCLUDE = {
    "HOH", "DOD", "WAT", "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ZN",
    "MN", "FE", "NI", "CD", "ACT", "EDO", "GOL", "PEG", "PG4", "DMS",
    "TRS", "MES", "EPE", "IMD", "FMT", "NO3", "BME", "IOD", "BR",
}
# 박스는 기준 리간드 크기 + 여유분(A)
BOX_PADDING = 4.0


def download_pdb(pdb: str) -> Path:
    PROTEIN.mkdir(parents=True, exist_ok=True)
    dest = PROTEIN / f"{pdb}_raw.pdb"
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"이미 있음: {dest.name}")
        return dest
    url = RCSB.format(pdb=pdb)
    print(f"다운로드: {url}")
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    dest.write_text(r.text, encoding="utf-8")
    print(f"  저장 완료 ({dest.stat().st_size/1000:.0f} KB)")
    return dest


def split_structure(pdb_path: Path, pdb: str, chain: str | None):
    """수용체와 리간드를 분리한다."""
    receptor_lines: list[str] = []
    het: dict[tuple, list[str]] = defaultdict(list)

    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        rec = line[:6].strip()
        if rec == "ATOM":
            ch = line[21]
            if chain is None or ch == chain:
                receptor_lines.append(line)
        elif rec == "HETATM":
            resname = line[17:20].strip()
            ch = line[21]
            resseq = line[22:26].strip()
            if resname in EXCLUDE:
                continue
            if chain is not None and ch != chain:
                continue
            het[(resname, ch, resseq)].append(line)

    if not receptor_lines:
        raise RuntimeError("ATOM 레코드를 찾지 못했습니다. 체인 지정을 확인하세요.")

    # 원자 수가 가장 많은 헤테로 분자를 결합 리간드로 본다
    if not het:
        raise RuntimeError("결합 리간드를 찾지 못했습니다.")
    key = max(het, key=lambda k: len(het[k]))
    ligand_lines = het[key]
    print(f"기준 리간드: {key[0]} (체인 {key[1]}, 잔기 {key[2]}, "
          f"원자 {len(ligand_lines)}개)")

    rec_path = PROTEIN / f"{pdb}_receptor.pdb"
    rec_path.write_text("\n".join(receptor_lines) + "\nEND\n", encoding="utf-8")

    lig_pdb = "\n".join(ligand_lines) + "\nEND\n"
    return rec_path, lig_pdb, key


def write_ligand(lig_pdb: str, pdb: str):
    """리간드 PDB 블록을 SDF 로 저장하고 포켓 중심/크기를 계산한다."""
    mol = Chem.MolFromPDBBlock(lig_pdb, sanitize=False, removeHs=False)
    if mol is None:
        raise RuntimeError("리간드를 RDKit 으로 읽지 못했습니다.")

    conf = mol.GetConformer()
    xs, ys, zs = [], [], []
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        xs.append(p.x), ys.append(p.y), zs.append(p.z)

    center = [round(sum(v) / len(v), 3) for v in (xs, ys, zs)]
    size = [round(max(v) - min(v) + 2 * BOX_PADDING, 2) for v in (xs, ys, zs)]

    sdf_path = PROTEIN / f"{pdb}_ligand.sdf"
    w = Chem.SDWriter(str(sdf_path))
    w.write(mol)
    w.close()

    return sdf_path, center, size


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", default="8S9A", help="PDB ID (기본 8S9A)")
    ap.add_argument("--chain", default=None, help="체인 지정 (기본: 전체)")
    args = ap.parse_args()
    pdb = args.pdb.upper()

    raw = download_pdb(pdb)
    rec_path, lig_pdb, key = split_structure(raw, pdb, args.chain)
    sdf_path, center, size = write_ligand(lig_pdb, pdb)

    info = {
        "pdb_id": pdb,
        "ligand_resname": key[0],
        "ligand_chain": key[1],
        "ligand_resseq": key[2],
        "pocket_center": center,
        "box_size": size,
        "box_padding": BOX_PADDING,
        "receptor_file": rec_path.name,
        "reference_ligand_file": sdf_path.name,
    }
    out = PROTEIN / f"{pdb}_pocket.json"
    out.write_text(json.dumps(info, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n수용체: {rec_path.name}")
    print(f"기준 리간드: {sdf_path.name}")
    print(f"포켓 중심: {center}")
    print(f"박스 크기: {size}")
    print(f"저장: {out.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
