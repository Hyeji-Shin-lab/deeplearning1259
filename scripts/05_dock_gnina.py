"""
05_dock_gnina.py
----------------
4단계: GNINA 로 TYK2 JH2 포켓에 도킹.

GNINA 는 Vina 계열 도킹에 CNN 기반 재채점을 결합한 모델이다.
Windows 네이티브 빌드가 없으므로 Docker(WSL2 + GPU 패스스루)로 실행한다.

흐름:
  1) 후보 SMILES -> RDKit ETKDG 로 3D 구조 생성 (CPU 멀티프로세싱)
  2) 배치 SDF 로 나눠 저장
  3) 배치마다 GNINA 도킹 (GPU) — 중간에 끊겨도 완료된 배치는 건너뛴다
  4) 결과 SDF 에서 점수를 모아 CSV 로 정리

사용법:
    # 먼저 적은 수로 동작 확인
    python scripts/05_dock_gnina.py --input experiment/results/stage3_shortlist.csv --limit 20
    # 본 실행 (하룻밤)
    python scripts/05_dock_gnina.py --input experiment/results/stage3_shortlist.csv

출력:
    experiment/data/processed/ligands_batch*.sdf
    experiment/results/docking_raw/*.sdf.gz
    experiment/results/stage4_docking_scores.csv
"""

from __future__ import annotations

import argparse
import gzip
import json
import multiprocessing as mp
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"
PROTEIN = ROOT / "protein"
DOCK_RAW = RESULTS / "docking_raw"

DOCKER_IMAGE = "gnina/gnina"  # --image 로 바꾸거나, 이미 받아둔 이미지를 자동 탐지


def detect_gnina_image(explicit: str | None) -> str:
    """로컬에 이미 있는 gnina 이미지를 찾는다 (61GB 재다운로드 방지)."""
    if explicit:
        return explicit
    try:
        r = subprocess.run(
            ["docker", "images", "--format", "{{.Repository}}:{{.Tag}}"],
            capture_output=True, text=True, timeout=60,
        )
        tags = [t.strip() for t in r.stdout.splitlines() if "gnina" in t.lower()]
        if tags:
            # :latest 가 있으면 그것을, 없으면 첫 번째를 쓴다
            pick = next((t for t in tags if t.endswith(":latest")), tags[0])
            print(f"로컬 gnina 이미지 사용: {pick}")
            return pick
    except Exception:  # noqa: BLE001
        pass
    print(f"로컬에서 gnina 이미지를 찾지 못해 {DOCKER_IMAGE} 를 사용합니다.")
    return DOCKER_IMAGE


def embed_one(args: tuple[str, str]) -> str | None:
    """SMILES -> 3D 좌표가 붙은 분자 블록. 실패하면 None."""
    cid, smi = args
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.useSmallRingTorsions = True
    if AllChem.EmbedMolecule(mol, params) != 0:
        # 한 번 더, 랜덤 좌표로 시도
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:  # noqa: BLE001
        pass
    mol.SetProp("_Name", cid)
    mol.SetProp("chembl_id", cid)
    mol.SetProp("input_smiles", smi)
    return Chem.MolToMolBlock(mol)


def build_ligand_batches(df: pd.DataFrame, batch_size: int, workers: int,
                         tag: str = "") -> list[Path]:
    """3D 구조를 병렬 생성해 배치 SDF 로 저장.

    tag 가 비어 있으면 기존과 동일한 ligands_batch000.sdf 이름을 쓴다.
    생성 분자 등 별도 실행에는 tag 를 주어 기존 배치를 덮어쓰지 않게 한다.
    """
    PROC.mkdir(parents=True, exist_ok=True)
    id_col = "chembl_id" if "chembl_id" in df.columns else "gen_id"
    items = list(zip(df[id_col].astype(str), df["smiles"]))
    print(f"3D 구조 생성: {len(items):,}개, 워커 {workers}개")

    blocks: list[str] = []
    t0 = time.time()
    with mp.Pool(workers) as pool:
        for i, blk in enumerate(pool.imap(embed_one, items, chunksize=20), 1):
            if blk:
                blocks.append(blk)
            if i % 500 == 0:
                print(f"  {i:,}/{len(items):,} ({time.time()-t0:.0f}초)", flush=True)
    print(f"  성공 {len(blocks):,} / 실패 {len(items)-len(blocks):,}")

    paths = []
    for b in range(0, len(blocks), batch_size):
        p = PROC / f"ligands{tag}_batch{b//batch_size:03d}.sdf"
        p.write_text("".join(blk + "$$$$\n" for blk in blocks[b:b+batch_size]),
                     encoding="utf-8")
        paths.append(p)
    print(f"  배치 {len(paths)}개 저장 (배치당 최대 {batch_size}개)")
    return paths


def dock_batch(batch: Path, pocket: dict, exhaustiveness: int,
               cnn_mode: str, dry_run: bool, image: str) -> Path | None:
    """배치 하나를 GNINA 로 도킹. Docker 경로는 컨테이너 기준으로 변환."""
    DOCK_RAW.mkdir(parents=True, exist_ok=True)
    out = DOCK_RAW / f"{batch.stem}_docked.sdf.gz"
    if out.exists() and out.stat().st_size > 100:
        print(f"  건너뜀 (이미 완료): {out.name}")
        return out

    rel_batch = batch.relative_to(ROOT).as_posix()
    rel_out = out.relative_to(ROOT).as_posix()
    rec = f"protein/{pocket['receptor_file']}"
    ref = f"protein/{pocket['reference_ligand_file']}"

    cmd = [
        "docker", "run", "--rm", "--gpus", "all",
        "-v", f"{ROOT}:/work", "-w", "/work",
        image, "gnina",
        "-r", f"/work/{rec}",
        "-l", f"/work/{rel_batch}",
        "--autobox_ligand", f"/work/{ref}",
        "--autobox_add", "4",
        "-o", f"/work/{rel_out}",
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", "3",
        "--cnn_scoring", cnn_mode,
        "--seed", "42",
    ]
    print("  " + " ".join(cmd[:6]) + f" ... {batch.name}")
    if dry_run:
        print("  (dry-run: 실행하지 않음)")
        return None

    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"  !! 실패 (code {r.returncode})")
        print("  " + (r.stderr or "")[-800:])
        return None
    print(f"  완료: {out.name} ({time.time()-t0:.0f}초)")
    return out


def parse_scores(sdf_gz: Path) -> list[dict]:
    """도킹 결과에서 분자별 최고 점수를 뽑는다."""
    opener = gzip.open if sdf_gz.suffix == ".gz" else open
    with opener(sdf_gz, "rb") as f:
        supplier = Chem.ForwardSDMolSupplier(f)
        best: dict[str, dict] = {}
        for mol in supplier:
            if mol is None:
                continue
            cid = mol.GetProp("chembl_id") if mol.HasProp("chembl_id") else mol.GetProp("_Name")
            rec = {"chembl_id": cid}
            for key, name in [
                ("CNNscore", "cnn_score"),
                ("CNNaffinity", "cnn_affinity"),
                ("minimizedAffinity", "vina_affinity"),
                ("CNN_VS", "cnn_vs"),
            ]:
                if mol.HasProp(key):
                    try:
                        rec[name] = float(mol.GetProp(key))
                    except ValueError:
                        pass
            if mol.HasProp("input_smiles"):
                rec["smiles"] = mol.GetProp("input_smiles")
            prev = best.get(cid)
            # CNNaffinity 는 클수록 좋고, vina affinity 는 작을수록 좋다
            if prev is None or rec.get("cnn_affinity", -99) > prev.get("cnn_affinity", -99):
                best[cid] = rec
    return list(best.values())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="chembl_id, smiles 열을 가진 CSV")
    ap.add_argument("--pocket", default="protein/8S9A_pocket.json")
    ap.add_argument("--batch-size", type=int, default=250)
    ap.add_argument("--workers", type=int, default=max(1, mp.cpu_count() - 1))
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--cnn", default="rescore",
                    help="rescore(빠름) / refinement(정확, 느림)")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--image", default=None, help="gnina 도커 이미지 (미지정 시 자동 탐지)")
    ap.add_argument("--tag", default="",
                    help="별도 실행 구분용 꼬리표. 예: _gen -> ligands_gen_batch000.sdf, "
                         "stage4_gen_docking_scores.csv (기본값은 기존 동작과 동일)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    pocket_path = ROOT / args.pocket
    if not pocket_path.exists():
        print(f"포켓 정보가 없습니다: {pocket_path}\n먼저 03_prepare_protein.py 를 실행하세요.")
        return 1
    pocket = json.loads(pocket_path.read_text(encoding="utf-8"))

    src = Path(args.input)
    if not src.is_absolute():
        src = ROOT / src
    if not src.exists():
        print(f"입력 CSV 가 없습니다: {src}")
        return 1
    df = pd.read_csv(src)
    if args.limit:
        df = df.head(args.limit)
    print(f"도킹 대상 {len(df):,}개 / 포켓 중심 {pocket['pocket_center']}")

    image = detect_gnina_image(args.image)
    batches = build_ligand_batches(df, args.batch_size, args.workers, args.tag)

    print(f"\nGNINA 도킹 시작 (cnn_scoring={args.cnn}, "
          f"exhaustiveness={args.exhaustiveness})")
    done = []
    for i, b in enumerate(batches, 1):
        print(f"[{i}/{len(batches)}] {b.name}")
        out = dock_batch(b, pocket, args.exhaustiveness, args.cnn,
                         args.dry_run, image)
        if out:
            done.append(out)

    if not done:
        print("\n완료된 배치가 없습니다.")
        return 1

    rows: list[dict] = []
    for out in done:
        rows.extend(parse_scores(out))
    res = pd.DataFrame(rows)
    if "cnn_affinity" in res.columns:
        res = res.sort_values("cnn_affinity", ascending=False)
    RESULTS.mkdir(parents=True, exist_ok=True)
    scores_name = f"stage4{args.tag}_docking_scores.csv"
    res.to_csv(RESULTS / scores_name, index=False)

    print(f"\n점수 정리 완료: {len(res):,}개 -> {scores_name}")
    if "cnn_affinity" in res.columns:
        print(res.head(10).to_string(index=False))
    return 0


if __name__ == "__main__":
    mp.freeze_support()
    sys.exit(main())
