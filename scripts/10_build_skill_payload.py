"""
10_build_skill_payload.py
-------------------------
Solar Pro4 가 보고서를 쓸 때 읽을 수치 요약(skill/results_summary.md)을 생성한다.

보고서 작성 모델이 CSV·JSON 을 직접 뒤지게 하면 숫자를 잘못 읽거나 지어낼 수
있으므로, 필요한 값만 미리 뽑아 하나의 문서로 정리해 준다.
계산 결과가 바뀌면 이 스크립트를 다시 돌리기만 하면 된다 (재현성).

사용법:
    python scripts/10_build_skill_payload.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "experiment" / "results"
PROTEIN = ROOT / "protein"
SKILL = ROOT / "skill"


def jload(name: str):
    p = RESULTS / name if not name.startswith("protein/") else ROOT / name
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return None


def section(title: str, body: str) -> str:
    return f"\n## {title}\n\n{body}\n"


def main() -> int:
    out = ["# 계산 결과 요약",
           "",
           "보고서에 쓸 수 있는 수치는 모두 아래에 있다.",
           "여기에 없는 숫자는 사용하지 않는다."]

    pocket = jload("protein/8S9A_pocket.json")
    if pocket:
        out.append(section("타겟 단백질", "\n".join([
            "| 항목 | 값 |", "|---|---|",
            f"| PDB ID | {pocket['pdb_id']} |",
            f"| 기준 리간드 | {pocket['ligand_resname']} (TAK-279) |",
            f"| 포켓 중심 (x, y, z) | {pocket['pocket_center']} |",
            f"| 도킹 박스 크기 (Å) | {pocket['box_size']} |",
        ])))

    fetch = jload("../data/raw/fetch_summary.json")
    if fetch is None:
        try:
            fetch = json.loads((ROOT / "experiment" / "data" / "raw" /
                                "fetch_summary.json").read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            fetch = None
    if fetch:
        rows = ["| 타겟 | 활성 기록 | 고유 화합물 |", "|---|---|---|"]
        for g in ["TYK2", "JAK1", "JAK2", "JAK3"]:
            if f"{g}_compounds" in fetch:
                rows.append(f"| {g} | {fetch[f'{g}_raw_records']:,} | "
                            f"{fetch[f'{g}_compounds']:,} |")
        extra = (f"\nChEMBL 버전 {fetch.get('chembl_version')}. "
                 f"멀티태스크 학습셋 {fetch.get('multitask_rows', 0):,}개 화합물.")
        out.append(section("데이터 수집", "\n".join(rows) + extra))

    s1 = jload("stage1_filter_stats.json")
    if s1:
        rows = ["| 항목 | 값 |", "|---|---|",
                f"| 입력 화합물 | {s1['input_compounds']:,} |",
                f"| 통과 | {s1['passed']:,} ({s1['pass_rate']:.1%}) |",
                f"| 소요 시간 | {s1['elapsed_sec']:.0f}초 (워커 {s1['workers']}개) |"]
        rej = ["", "탈락 사유:", "", "| 사유 | 화합물 수 |", "|---|---|"]
        for k, v in list(s1.get("rejected_by", {}).items())[:8]:
            rej.append(f"| {k} | {v:,} |")
        out.append(section("1차 물성 필터", "\n".join(rows + rej)))

    sp = jload("qsar_split_stats.json")
    if sp:
        rows = ["| 항목 | 값 |", "|---|---|",
                f"| 전체 화합물 | {sp['total_compounds']:,} |",
                f"| 골격(scaffold) 종류 | {sp['n_scaffolds']:,} |",
                f"| 분할 | train {sp['split']['train']:,} / "
                f"val {sp['split']['val']:,} / test {sp['split']['test']:,} |",
                f"| 분할 방법 | {sp['split_method']} |"]
        lab = ["", "타겟별 라벨 수:", "", "| 타겟 | 라벨 |", "|---|---|"]
        for k, v in sp.get("labels_per_task", {}).items():
            lab.append(f"| {k} | {v:,} |")
        out.append(section("QSAR 학습셋", "\n".join(rows + lab)))

    base = jload("qsar_baseline_metrics.json")
    chem = jload("chemprop_metrics.json")
    if base:
        rows = ["| 타겟 | RF RMSE | RF R² | Chemprop RMSE | Chemprop R² |",
                "|---|---|---|---|---|"]
        for t, m in base.get("per_task", {}).items():
            c = (chem or {}).get(t, {})
            rows.append(f"| {t} | {m.get('rmse','-')} | {m.get('r2','-')} | "
                        f"{c.get('rmse','-')} | {c.get('r2','-')} |")
        out.append(section("모델 성능 (scaffold split, test set)", "\n".join(rows)))

    s2 = jload("stage2_similarity_stats.json")
    if s2:
        out.append(section("유사도 선별", "\n".join([
            "| 항목 | 값 |", "|---|---|",
            f"| 입력 | {s2['input']:,} |",
            f"| 기준 활성 화합물 | {s2['reference_actives']:,} "
            f"(pChEMBL ≥ {s2['min_pchembl']}) |",
            f"| 선별 | {s2['kept']:,} |",
            f"| Tanimoto 유사도 범위 | {s2['similarity_cutoff']:.3f} ~ "
            f"{s2['similarity_max']:.3f} |"])))

    s3 = jload("stage3_selection_stats.json")
    if s3:
        out.append(section("도킹 후보 선정", "\n".join([
            "| 항목 | 값 |", "|---|---|",
            f"| 입력 | {s3['input']:,} |",
            f"| 활성 기준 통과 (TYK2 pIC50 ≥ {s3['min_tyk2_pchembl']}) | "
            f"{s3['after_potency_filter']:,} |",
            f"| 도킹 후보 | {s3['shortlist']:,} |"])))

    dock = RESULTS / "stage4_docking_scores.csv"
    if dock.exists():
        d = pd.read_csv(dock)
        rows = ["| 항목 | 값 |", "|---|---|", f"| 도킹 완료 화합물 | {len(d):,} |"]
        for c, label in [("cnn_affinity", "CNN affinity"),
                         ("vina_affinity", "Vina 결합에너지 (kcal/mol)")]:
            if c in d.columns:
                rows.append(f"| {label} 중앙값 | {d[c].median():.2f} |")
                rows.append(f"| {label} 최고값 | "
                            f"{(d[c].max() if 'cnn' in c else d[c].min()):.2f} |")
        out.append(section("도킹 결과", "\n".join(rows)))

    s5 = jload("stage5_selection_summary.json")
    if s5:
        rows = ["| 항목 | 값 |", "|---|---|",
                f"| 입력 | {s5['input']:,} |",
                f"| 안전성 하드 필터 통과 | {s5['after_hard_filter']:,} |",
                f"| Pareto front | {s5['pareto_front_size']:,} |",
                f"| 최종 후보 | {s5['final_candidates']:,} |",
                f"| ADMET-AI 사용 | {'예' if s5.get('admet_ai_used') else '아니오'} |"]
        rej = ["", "하드 필터 탈락:", "", "| 기준 | 탈락 수 |", "|---|---|"]
        for k, v in s5.get("hard_filter_rejections", {}).items():
            rej.append(f"| {k} | {v:,} |")
        out.append(section("최종 선정", "\n".join(rows + rej)))

    final = RESULTS / "stage5_final_candidates.csv"
    if final.exists():
        f = pd.read_csv(final).head(10)
        cols = [c for c in ["chembl_id", "TYK2", "selectivity", "cnn_affinity",
                            "qed", "mw", "logp"] if c in f.columns]
        names = {"chembl_id": "ID", "TYK2": "TYK2 예측 pIC50",
                 "selectivity": "선택성", "cnn_affinity": "도킹 점수",
                 "qed": "QED", "mw": "분자량", "logp": "cLogP"}
        head = "| " + " | ".join(names.get(c, c) for c in cols) + " |"
        sep = "|" + "---|" * len(cols)
        rows = [head, sep]
        for _, r in f.iterrows():
            vals = [f"{r[c]:.2f}" if isinstance(r[c], float) else str(r[c])
                    for c in cols]
            rows.append("| " + " | ".join(vals) + " |")
        out.append(section("최종 후보 상위 10개", "\n".join(rows)))
        out.append(section("최종 후보 SMILES",
                           "\n".join(f"- {r.get('chembl_id','')}: `{r['smiles']}`"
                                     for _, r in f.iterrows())))

    s6 = jload("stage6_generation_stats.json")
    if s6:
        out.append(section("탐색 공간 확장", "\n".join([
            "| 항목 | 값 |", "|---|---|",
            f"| 방법 | {s6['method']} |",
            f"| 씨앗 구조 | {s6['seed_molecules']} |",
            f"| 추출된 조각 | {s6['brics_fragments']} |",
            f"| 생성된 분자 | {s6['generated']:,} |",
            f"| 새로운 골격 | {s6.get('novel_scaffolds', 0):,} |"])))

    # 생성 분자를 본 파이프라인에 다시 통과시킨 결과 (11_screen_generated.py + --tag _gen)
    s6sel = jload("stage6_selection_stats.json")
    gen_dock = RESULTS / "stage4_gen_docking_scores.csv"
    s5gen = jload("stage5_gen_selection_summary.json")
    if s6sel or gen_dock.exists() or s5gen:
        rows = ["| 항목 | 값 |", "|---|---|"]
        if s6sel:
            rows.append(f"| 예측·선별 통과 | {s6sel.get('after_potency_filter', 0):,} |")
            rows.append(f"| 도킹에 넘긴 수 | {s6sel.get('shortlist', 0):,} |")
        if gen_dock.exists():
            gd = pd.read_csv(gen_dock)
            rows.append(f"| 도킹 완료 | {len(gd):,} |")
            if "cnn_affinity" in gd.columns:
                rows.append(f"| CNN affinity 중앙값 | {gd['cnn_affinity'].median():.2f} |")
                rows.append(f"| CNN affinity 최대 | {gd['cnn_affinity'].max():.2f} |")
            if "vina_affinity" in gd.columns:
                rows.append(f"| Vina affinity 최소 | {gd['vina_affinity'].min():.2f} kcal/mol |")
        if s5gen:
            rows.append(f"| ADMET 하드 필터 통과 | {s5gen.get('after_hard_filter', 0):,} |")
            rows.append(f"| 최종 생성 후보 | {s5gen.get('final_candidates', 0):,} |")
        out.append(section("생성 분자 재검증 (예측 → 도킹 → ADMET)", "\n".join(rows)))

        gen_final = RESULTS / "stage5_gen_final_candidates.csv"
        if gen_final.exists():
            gf = pd.read_csv(gen_final).head(10)
            cols = [c for c in ["gen_id", "chembl_id", "TYK2", "selectivity",
                                "cnn_affinity", "qed"] if c in gf.columns]
            if cols:
                lines = ["| " + " | ".join(cols) + " |",
                         "|" + "---|" * len(cols)]
                for _, r in gf.iterrows():
                    lines.append("| " + " | ".join(
                        f"{r[c]:.2f}" if isinstance(r[c], float) else str(r[c])
                        for c in cols) + " |")
                out.append(section("생성 분자 최종 후보 상위 10개", "\n".join(lines)))
            if "smiles" in gf.columns:
                out.append(section("생성 분자 최종 후보 SMILES", "\n".join(
                    f"- {r.get('gen_id', r.get('chembl_id',''))}: `{r['smiles']}`"
                    for _, r in gf.iterrows())))

    figs = jload("figures_manifest.json")
    if figs:
        out.append(section("사용 가능한 그림",
                           "\n".join(f"- `experiment/figures/{n}`"
                                     for n in figs["figures"])))

    SKILL.mkdir(parents=True, exist_ok=True)
    text = "\n".join(out) + "\n"
    (SKILL / "results_summary.md").write_text(text, encoding="utf-8")
    print(f"skill/results_summary.md 생성 완료 ({len(text):,}자)")
    print("아직 없는 단계는 자동으로 빠졌습니다. 파이프라인이 진행되면 다시 실행하세요.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
