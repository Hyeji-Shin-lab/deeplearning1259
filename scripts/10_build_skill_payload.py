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


try:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from structure_features import describe as _describe
except Exception:
    _describe = None


def struct_section(df: pd.DataFrame, id_col: str) -> str:
    """후보들의 고리·작용기를 RDKit 으로 판정해 글로 만든다.

    SMILES 만 넘기면 보고서 작성 모델이 작용기를 지어내므로
    (옥솔란을 옥세탄으로, 메틸설포닐을 티오펜으로 적은 사례가 있었다)
    여기서 확정한 서술만 쓰게 한다.
    """
    if _describe is None:
        return "(rdkit 을 불러오지 못해 구조 특징을 생성하지 못했습니다.)"
    lines = []
    for _, r in df.iterrows():
        d = _describe(r["smiles"]) if "smiles" in r else None
        if d:
            lines.append(f"- **{r.get(id_col, '')}**: {d}")
    return "\n".join(lines) if lines else "(판정 결과 없음)"


# 그림 캡션은 여기서 확정한다.
# 그림 배치 규칙을 글로 설명하면 보고서 작성 모델이 번호를 뒤섞거나
# 그림이 보여주지 않는 것을 캡션에 적는다(최종 후보 20개의 물성이라고 쓰는 등).
# 그래서 순서와 문장을 그대로 베끼게 한다. 내용은 09_make_figures.py 기준이다.
FIGURES: list[tuple[int, str, str, str]] = [
    (1, "fig1_funnel.png", "3장 방법 첫머리",
     "가상 스크리닝 단계별 후보 화합물 수의 변화. ChEMBL 전체에서 물성 필터, "
     "유사도 선별, Chemprop 예측, GNINA 도킹을 거쳐 최종 후보에 이르는 과정이다."),
    (2, "fig2_filter_attrition.png", "4장 결과 (1차 물성 필터)",
     "1차 물성 필터에서 기준별로 탈락한 화합물 수."),
    (3, "fig3_property_space.png", "4장 결과 (1차 물성 필터 바로 뒤)",
     "1차 물성 필터 전과 후의 화합물 라이브러리 물성 분포 비교. "
     "분자량, cLogP, TPSA, QED 분포가 필터로 어떻게 좁혀졌는지 보여준다."),
    (4, "fig4_model_comparison.png", "4장 결과 (모델 성능)",
     "Random Forest 베이스라인과 Chemprop D-MPNN의 타겟별 예측 성능 비교 "
     "(scaffold split 테스트셋)."),
    (5, "fig5_selectivity.png", "4장 결과 (선택성)",
     "Chemprop으로 예측한 화합물의 TYK2 활성과 JAK1/2/3 최대 활성의 산점도. "
     "대각선 위쪽에 놓인 화합물이 TYK2 선택적이다."),
    (6, "fig6_docking.png", "4장 결과 (도킹)",
     "도킹을 수행한 화합물의 GNINA 점수 분포 (CNN affinity, Vina 결합에너지, CNN score)."),
    (7, "fig7_pareto.png", "5장 최종 후보",
     "선택성과 CNN affinity 평면에서의 Pareto 선정 결과. "
     "최종 후보가 나머지 화합물과 구분되어 표시된다."),
    (8, "fig8_candidates.png", "5장 최종 후보",
     "최종 후보 상위 8개의 2차원 화학구조."),
    (9, "fig9_generated_vs_chembl.png", "6장 탐색 공간 확장",
     "BRICS로 생성한 분자와 ChEMBL 유래 후보의 TYK2 예측 활성, 선택성, "
     "도킹 점수 분포 비교."),
    (10, "fig10_assessment.png", "6장 탐색 공간 확장 (그림 9 다음)",
     "최종 후보의 합성 접근성(SAscore)과 학습셋과의 최대 유사도. "
     "오른쪽은 새로움과 선택성의 관계를 나타낸다."),
]


def figure_section() -> str:
    rows = ["그림은 아래 **번호 순서대로** 배치한다. 번호를 다시 매기지 않는다.",
            "캡션은 아래 문장을 **글자 그대로** 옮긴다. 고쳐 쓰거나 숫자를 덧붙이지 않는다.",
            "",
            "| 번호 | 파일 | 넣을 위치 | 캡션 (그대로 쓸 것) |",
            "|---|---|---|---|"]
    for num, fname, where, cap in FIGURES:
        rows.append(f"| 그림 {num} | `figures/{fname}` | {where} | {cap} |")
    return "\n".join(rows)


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

        full = pd.read_csv(final)
        rng = []
        if "TYK2" in full.columns:
            rng.append(f"- TYK2 예측 pIC50 범위: {full['TYK2'].min():.2f} ~ "
                       f"{full['TYK2'].max():.2f}")
            top = full.loc[full['TYK2'].idxmax()]
            rng.append(f"- 활성이 가장 높은 화합물: **{top['chembl_id']}** "
                       f"(TYK2 {top['TYK2']:.2f})")
        if "selectivity" in full.columns:
            rng.append(f"- 선택성 범위: {full['selectivity'].min():.2f} ~ "
                       f"{full['selectivity'].max():.2f}")
            tops = full.loc[full['selectivity'].idxmax()]
            rng.append(f"- 선택성이 가장 높은 화합물: **{tops['chembl_id']}** "
                       f"(선택성 {tops['selectivity']:.2f})")
        if "cnn_affinity" in full.columns:
            rng.append(f"- CNN affinity 범위: {full['cnn_affinity'].min():.2f} ~ "
                       f"{full['cnn_affinity'].max():.2f}")
        if rng:
            out.append(section("최종 후보 20개의 값 범위 (본문에 쓸 때 이 값을 그대로 쓴다)",
                               "\n".join(rng)))

        out.append(section("최종 후보 SMILES",
                           "\n".join(f"- {r.get('chembl_id','')}: `{r['smiles']}`"
                                     for _, r in f.iterrows())))
        out.append(section("최종 후보 구조 특징 (RDKit 판정, 이 서술만 사용할 것)",
                           struct_section(f, "chembl_id")))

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
                idc = "gen_id" if "gen_id" in gf.columns else "chembl_id"
                out.append(section(
                    "생성 분자 최종 후보 구조 특징 (RDKit 판정, 이 서술만 사용할 것)",
                    struct_section(gf, idc)))
            gfull = pd.read_csv(gen_final)
            grng = []
            for col, label in [("TYK2", "TYK2 예측 pIC50"), ("selectivity", "선택성"),
                               ("cnn_affinity", "CNN affinity")]:
                if col in gfull.columns:
                    grng.append(f"- {label} 범위: {gfull[col].min():.2f} ~ "
                                f"{gfull[col].max():.2f}")
            if grng:
                out.append(section("생성 분자 최종 후보 20개의 값 범위", "\n".join(grng)))

    s7 = jload("stage7_assessment_stats.json")
    if s7 and s7.get("by_source"):
        rows = ["| 계열 | SAscore 중앙값 (범위) | 합성 곤란(>6) | "
                "학습셋 최대 유사도 중앙값 (최저) | 도메인 밖(<0.4) |",
                "|---|---|---|---|---|"]
        for label, v in s7["by_source"].items():
            rows.append(
                f"| {label} | {v['sascore_median']} "
                f"({v['sascore_min']}~{v['sascore_max']}) | {v['n_hard_to_make']}개 | "
                f"{v['max_train_similarity_median']} "
                f"({v['max_train_similarity_min']}) | {v['n_outside_domain']}개 |")
        note = (
            "\n\n해석 지침:\n"
            "- SAscore 는 1(쉬움)~10(어려움) 이며 6 을 넘으면 합성이 까다롭다고 본다.\n"
            "- 학습셋 최대 유사도가 1.0 인 화합물은 QSAR 학습셋에 그대로 들어 있다.\n"
            "  그 화합물의 예측 활성은 모델이 학습한 값이므로 새로운 예측이 아니다.\n"
            "- 유사도가 0.4 미만이면 모델이 학습 분포 밖에서 외삽한 것이므로\n"
            "  예측 활성을 덜 신뢰해야 하고, 구조 기반 도킹의 교차 검증이 중요해진다.")
        out.append(section("합성 접근성과 도메인 적용성", "\n".join(rows) + note))

        asses = RESULTS / "stage7_assessment.csv"
        if asses.exists():
            a = pd.read_csv(asses)
            c = a[a["source"].str.contains("ChEMBL", na=False)]
            if len(c):
                n_exact = int((c["max_train_similarity"] >= 0.999).sum())
                out.append(section(
                    "한계로 반드시 적을 사실",
                    f"ChEMBL 유래 최종 후보 {len(c)}개 가운데 **{n_exact}개**는 "
                    f"QSAR 학습셋에 이미 포함된 화합물이다(최대 유사도 1.0).\n"
                    f"유사도 선별 단계에서 알려진 활성 화합물과 닮은 것을 골랐으므로 "
                    f"구조적으로 예상되는 결과이지만, 이 화합물들의 예측 활성은 "
                    f"새로운 예측이 아니다.\n"
                    f"따라서 ChEMBL 유래 후보는 기존 지식의 재확인에 가깝고, "
                    f"학습 분포 밖에서 새로운 화학 공간을 탐색한 것은 BRICS 생성 분자 쪽이다.\n"
                    f"이 사실을 숨기지 말고 한계 절과 결론에 각각 한 문장으로 적는다."))

    figs = jload("figures_manifest.json")
    if figs:
        have = set(figs["figures"])
        missing = [f for _, f, _, _ in FIGURES if f not in have]
        body = figure_section()
        if missing:
            body += "\n\n(아직 생성되지 않은 그림: " + ", ".join(missing) + \
                    " — 이 그림은 보고서에서 빼고 번호를 당겨 매긴다.)"
        out.append(section("그림 배치와 캡션 (이 표를 그대로 따른다)", body))

    SKILL.mkdir(parents=True, exist_ok=True)
    text = "\n".join(out) + "\n"
    (SKILL / "results_summary.md").write_text(text, encoding="utf-8")
    print(f"skill/results_summary.md 생성 완료 ({len(text):,}자)")
    print("아직 없는 단계는 자동으로 빠졌습니다. 파이프라인이 진행되면 다시 실행하세요.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
