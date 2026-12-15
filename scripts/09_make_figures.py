"""
09_make_figures.py
------------------
보고서에 들어갈 matplotlib 그림을 한 번에 생성한다.

배점 2번(가독성 30점)은 "글을 줄이고 시각화와 표를 적절히 배치"가 기준이므로,
각 단계의 결과 파일이 있으면 그에 해당하는 그림을 만들고 없으면 조용히 건너뛴다.
따라서 파이프라인 중간에 돌려도 되고, 끝나고 다시 돌려도 된다.

생성 그림:
  fig1_funnel.png             단계별 화합물 수 (깔때기)
  fig2_filter_attrition.png   1차 필터 탈락 사유
  fig3_property_space.png     물성 분포 (필터 전/후)
  fig4_model_comparison.png   RF 베이스라인 vs Chemprop
  fig5_selectivity.png        TYK2 vs JAK 선택성 산점도
  fig6_docking.png            도킹 점수 분포 및 상위 후보
  fig7_pareto.png             약효-선택성-ADMET Pareto
  fig8_candidates.png         최종 후보 구조 그리드
  fig9_generated_vs_chembl.png  BRICS 생성 분자 vs ChEMBL 유래 후보
  fig10_assessment.png        합성 접근성·도메인 적용성

사용법:
    python scripts/09_make_figures.py
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# 한글 라벨이 네모로 깨지지 않도록 시스템에 있는 한글 폰트를 찾아 지정한다
_installed = {f.name for f in fm.fontManager.ttflist}
for _cand in ["Malgun Gothic", "NanumGothic", "NanumBarunGothic",
              "AppleGothic", "Noto Sans CJK KR"]:
    if _cand in _installed:
        plt.rcParams["font.family"] = _cand
        break
else:
    print("(주의) 한글 폰트를 찾지 못했습니다. 라벨이 깨질 수 있습니다.")
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "experiment" / "data" / "processed"
RESULTS = ROOT / "experiment" / "results"
FIG = ROOT / "experiment" / "figures"

# 보고서 인쇄를 고려한 공통 스타일 — 글자가 작아지지 않게 크게 잡는다
plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "legend.frameon": False,
})
C = {"main": "#2B6CB0", "accent": "#DD6B20", "muted": "#A0AEC0",
     "good": "#2F855A", "bad": "#C53030"}
made: list[str] = []


def save(fig, name: str) -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    path = FIG / name
    fig.savefig(path)
    plt.close(fig)
    made.append(name)
    print(f"  저장: {name}")


def load_table(path: Path):
    """parquet 또는 csv.gz 어느 쪽이든 읽는다."""
    if path.exists():
        return pd.read_parquet(path)
    alt = path.with_suffix(".csv.gz")
    return pd.read_csv(alt) if alt.exists() else None


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def fig_funnel() -> None:
    """단계별로 후보가 줄어드는 과정 — 보고서의 중심 그림."""
    s1 = load_json(RESULTS / "stage1_filter_stats.json")
    s2 = load_json(RESULTS / "stage2_similarity_stats.json")
    s3 = load_json(RESULTS / "stage3_selection_stats.json")
    s5 = load_json(RESULTS / "stage5_selection_summary.json")
    if not s1:
        return

    steps, counts = ["ChEMBL 전체"], [s1["input_compounds"]]
    steps.append("물성·PAINS 필터"); counts.append(s1["passed"])
    if s2:
        steps.append("유사도 선별"); counts.append(s2["kept"])
    if s3:
        steps.append("Chemprop 예측"); counts.append(s3["shortlist"])
    dock = RESULTS / "stage4_docking_scores.csv"
    if dock.exists():
        steps.append("GNINA 도킹"); counts.append(len(pd.read_csv(dock)))
    if s5:
        steps.append("ADMET·Pareto"); counts.append(s5["final_candidates"])

    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    y = np.arange(len(steps))[::-1]
    ax.barh(y, counts, color=[C["main"]] * (len(steps) - 1) + [C["accent"]],
            height=0.6)
    ax.set_yticks(y, steps)
    ax.set_xscale("log")
    ax.set_xlabel("화합물 수 (로그 척도)")
    ax.set_title("단계별 후보 축소 과정")
    for yi, c in zip(y, counts):
        ax.text(c * 1.15, yi, f"{c:,}", va="center", fontsize=10)
    ax.set_xlim(right=max(counts) * 4)
    save(fig, "fig1_funnel.png")


def fig_attrition() -> None:
    s1 = load_json(RESULTS / "stage1_filter_stats.json")
    if not s1 or not s1.get("rejected_by"):
        return
    items = sorted(s1["rejected_by"].items(), key=lambda kv: -kv[1])[:8]
    labels = [k for k, _ in items]
    vals = [v for _, v in items]

    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    ax.bar(labels, vals, color=C["main"])
    ax.set_ylabel("탈락 화합물 수")
    ax.set_title("1차 필터 탈락 사유")
    ax.tick_params(axis="x", rotation=30)
    for i, v in enumerate(vals):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=9)
    save(fig, "fig2_filter_attrition.png")


def fig_property_space() -> None:
    before_p = PROC / "stage1_property_sample.parquet"
    after_p = PROC / "stage1_filtered.parquet"
    before = load_table(before_p)
    after = load_table(after_p)
    if before is None or after is None:
        return
    if len(after) > 20000:
        after = after.sample(20000, random_state=0)

    pairs = [("mw", "분자량 (Da)"), ("logp", "cLogP"),
             ("tpsa", "TPSA (Å²)"), ("qed", "QED")]
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.2))
    for ax, (col, label) in zip(axes, pairs):
        if col not in before.columns or col not in after.columns:
            ax.axis("off"); continue
        b, a = before[col].dropna(), after[col].dropna()
        # 라이브러리 전체에는 극단값이 있어 그대로 그리면 분포가 한 줄로 뭉개진다.
        # 필터가 얼마나 좁혔는지를 보이는 것이 목적이므로,
        # 필터 후 분포를 기준으로 여유를 두고 x 축을 잡는다.
        lo = hi = None
        if len(a):
            a_lo, a_hi = float(a.min()), float(a.max())
            pad = 0.6 * (a_hi - a_lo) if a_hi > a_lo else 1.0
            lo, hi = a_lo - pad, a_hi + pad
            if len(b):   # 필터 전 데이터가 없는 구간까지 넓히지 않는다
                lo, hi = max(lo, float(b.min())), min(hi, float(b.max()))
        bins = np.linspace(lo, hi, 41) if lo is not None and hi > lo else 40
        ax.hist(b, bins=bins, color=C["muted"], alpha=0.8,
                density=True, label="필터 전")
        ax.hist(a, bins=bins, color=C["main"], alpha=0.7,
                density=True, label="필터 후")
        if lo is not None and hi > lo:
            ax.set_xlim(lo, hi)
        ax.set_xlabel(label)
        ax.set_yticks([])
    axes[0].set_ylabel("분포 밀도")
    axes[0].legend(fontsize=9)
    fig.suptitle("물리화학적 성질 분포 변화", y=1.04)
    save(fig, "fig3_property_space.png")


def fig_model_comparison() -> None:
    base = load_json(RESULTS / "qsar_baseline_metrics.json")
    if not base:
        return
    per = base.get("per_task", {})
    if not per:
        return

    chem_path = RESULTS / "chemprop_metrics.json"
    chem = load_json(chem_path) or {}

    tasks = list(per)
    x = np.arange(len(tasks))
    w = 0.36
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))

    for ax, metric, name, better in [
        (axes[0], "rmse", "RMSE (낮을수록 좋음)", "low"),
        (axes[1], "r2", "R² (높을수록 좋음)", "high"),
    ]:
        rf = [per[t].get(metric, np.nan) for t in tasks]
        ax.bar(x - w/2, rf, w, label="RF + ECFP4", color=C["muted"])
        if chem:
            cp = [chem.get(t, {}).get(metric, np.nan) for t in tasks]
            ax.bar(x + w/2, cp, w, label="Chemprop D-MPNN", color=C["main"])
        ax.set_xticks(x, tasks)
        ax.set_title(name)
    axes[0].legend(fontsize=9)
    fig.suptitle("QSAR 모델 성능 비교 (scaffold split)", y=1.03)
    save(fig, "fig4_model_comparison.png")


def fig_selectivity() -> None:
    src = RESULTS / "stage3_predictions.csv"
    if not src.exists():
        return
    df = pd.read_csv(src)
    jaks = [c for c in ["JAK1", "JAK2", "JAK3"] if c in df.columns]
    if "TYK2" not in df.columns or not jaks:
        return
    df["jak_max"] = df[jaks].max(axis=1)
    sel = df["TYK2"] - df["jak_max"]

    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    sc = ax.scatter(df["jak_max"], df["TYK2"], c=sel, cmap="RdYlBu",
                    s=6, alpha=0.6, vmin=-2, vmax=2)
    lim = [min(df["jak_max"].min(), df["TYK2"].min()) - 0.2,
           max(df["jak_max"].max(), df["TYK2"].max()) + 0.2]
    ax.plot(lim, lim, "--", color=C["muted"], lw=1)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("JAK1/2/3 중 최대 예측 pIC50")
    ax.set_ylabel("TYK2 예측 pIC50")
    ax.set_title("TYK2 선택성\n(대각선 위쪽 = TYK2 선택적)")
    fig.colorbar(sc, ax=ax, label="선택성 지표")
    save(fig, "fig5_selectivity.png")


def fig_docking() -> None:
    src = RESULTS / "stage4_docking_scores.csv"
    if not src.exists():
        return
    df = pd.read_csv(src)
    cols = [c for c in ["cnn_affinity", "vina_affinity", "cnn_score"]
            if c in df.columns]
    if not cols:
        return

    fig, axes = plt.subplots(1, len(cols), figsize=(4.2 * len(cols), 3.4))
    if len(cols) == 1:
        axes = [axes]
    names = {"cnn_affinity": "GNINA CNN affinity", "cnn_score": "CNN score",
             "vina_affinity": "Vina 결합에너지 (kcal/mol)"}
    for ax, c in zip(axes, cols):
        ax.hist(df[c].dropna(), bins=40, color=C["main"])
        ax.set_xlabel(names.get(c, c))
        ax.set_ylabel("화합물 수")
    fig.suptitle("도킹 점수 분포", y=1.03)
    save(fig, "fig6_docking.png")


def fig_pareto() -> None:
    src = RESULTS / "stage5_admet.csv"
    if not src.exists():
        return
    df = pd.read_csv(src)
    if not {"selectivity", "cnn_affinity"} <= set(df.columns):
        return
    final_p = RESULTS / "stage5_final_candidates.csv"
    finals = set()
    if final_p.exists():
        f = pd.read_csv(final_p)
        key = "chembl_id" if "chembl_id" in f.columns else "smiles"
        finals = set(f[key])
        dfkey = df[key]
    else:
        dfkey = pd.Series([None] * len(df))

    is_final = dfkey.isin(finals)
    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    ax.scatter(df.loc[~is_final, "selectivity"], df.loc[~is_final, "cnn_affinity"],
               s=14, color=C["muted"], alpha=0.6, label="탈락")
    if is_final.any():
        ax.scatter(df.loc[is_final, "selectivity"], df.loc[is_final, "cnn_affinity"],
                   s=42, color=C["accent"], label="최종 후보", zorder=3)
    ax.set_xlabel("TYK2 선택성 (TYK2 - max JAK)")
    ax.set_ylabel("GNINA CNN affinity")
    ax.set_title("약효 vs 선택성 — Pareto 선정")
    ax.legend(fontsize=9)
    save(fig, "fig7_pareto.png")


def fig_candidates() -> None:
    src = RESULTS / "stage5_final_candidates.csv"
    if not src.exists():
        return
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw
    except ImportError:
        return
    df = pd.read_csv(src).head(8)
    mols, legends = [], []
    for _, r in df.iterrows():
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        mols.append(m)
        parts = [str(r.get("chembl_id", ""))]
        if "TYK2" in r and pd.notna(r["TYK2"]):
            parts.append(f"TYK2 {r['TYK2']:.1f}")
        if "selectivity" in r and pd.notna(r["selectivity"]):
            parts.append(f"선택성 {r['selectivity']:+.1f}")
        legends.append("  ".join(parts))
    if not mols:
        return
    img = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(300, 240),
                               legends=legends, returnPNG=False)
    FIG.mkdir(parents=True, exist_ok=True)
    img.save(FIG / "fig8_candidates.png")
    made.append("fig8_candidates.png")
    print("  저장: fig8_candidates.png")


def fig_generated() -> None:
    """BRICS 생성 분자 vs ChEMBL 유래 후보 — 보고서 결론부의 근거 그림.

    같은 깔때기 단계(선별 후 -> 도킹)끼리 비교해야 공정하므로
    ChEMBL 쪽은 stage3_shortlist, 생성 분자 쪽은 stage6_shortlist 를 쓴다.
    """
    ref_p, gen_p = RESULTS / "stage3_shortlist.csv", RESULTS / "stage6_shortlist.csv"
    if not ref_p.exists() or not gen_p.exists():
        raise FileNotFoundError("stage3_shortlist.csv 또는 stage6_shortlist.csv 가 없습니다")
    ref, gen = pd.read_csv(ref_p), pd.read_csv(gen_p)

    panels: list[tuple[str, pd.Series, pd.Series]] = []
    for col, title in [("TYK2", "TYK2 예측 pIC50"),
                       ("selectivity", "선택성 (TYK2 - max JAK)")]:
        if col in ref.columns and col in gen.columns:
            panels.append((title, ref[col], gen[col]))

    dock_r, dock_g = (RESULTS / "stage4_docking_scores.csv",
                      RESULTS / "stage4_gen_docking_scores.csv")
    if dock_r.exists() and dock_g.exists():
        dr, dg = pd.read_csv(dock_r), pd.read_csv(dock_g)
        if "cnn_affinity" in dr.columns and "cnn_affinity" in dg.columns:
            panels.append(("GNINA CNN affinity", dr["cnn_affinity"], dg["cnn_affinity"]))

    if not panels:
        raise ValueError("비교할 공통 열이 없습니다")

    fig, axes = plt.subplots(1, len(panels), figsize=(4.7 * len(panels), 3.9))
    if len(panels) == 1:
        axes = [axes]
    for ax, (title, a, b) in zip(axes, panels):
        a = pd.to_numeric(a, errors="coerce").dropna()
        b = pd.to_numeric(b, errors="coerce").dropna()
        if a.empty or b.empty:
            continue
        bins = np.histogram_bin_edges(np.concatenate([a.to_numpy(), b.to_numpy()]), bins=30)
        # 표본 수가 크게 달라 density 로 그려야 분포 모양이 비교된다
        ax.hist(a, bins=bins, density=True, color=C["muted"], alpha=0.85,
                label=f"ChEMBL 유래 (n={len(a):,})")
        ax.hist(b, bins=bins, density=True, color=C["accent"], alpha=0.60,
                label=f"BRICS 생성 (n={len(b):,})")
        ax.axvline(a.median(), color=C["main"], ls="--", lw=1.3)
        ax.axvline(b.median(), color=C["bad"], ls="--", lw=1.3)
        ax.set_title(f"{title}\n중앙값 {a.median():.2f} → {b.median():.2f}")
        ax.set_ylabel("밀도")
        ax.legend(fontsize=9)
    fig.suptitle("BRICS 생성 분자와 ChEMBL 유래 후보 비교", fontsize=13)
    fig.tight_layout()
    save(fig, "fig9_generated_vs_chembl.png")




def fig_assessment() -> None:
    """합성 접근성과 도메인 적용성 — 후보가 정말 새롭고 만들 수 있는가."""
    src = RESULTS / "stage7_assessment.csv"
    if not src.exists():
        raise FileNotFoundError("stage7_assessment.csv 가 없습니다")
    df = pd.read_csv(src)
    groups = list(df["source"].unique())
    if not groups:
        raise ValueError("source 열이 비어 있습니다")

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.0))
    rng = np.random.default_rng(0)
    colors = {groups[0]: C["muted"]}
    if len(groups) > 1:
        colors[groups[1]] = C["accent"]

    for ax, (col, title, line) in zip(
            axes[:2],
            [("sascore", "합성 접근성 (SAscore)\n낮을수록 만들기 쉽다", 6.0),
             ("max_train_similarity",
              "학습셋과의 최대 유사도\n낮을수록 모델이 외삽한 것", 0.4)]):
        for i, g in enumerate(groups):
            v = pd.to_numeric(df.loc[df["source"] == g, col],
                              errors="coerce").dropna()
            if v.empty:
                continue
            x = i + rng.uniform(-0.09, 0.09, len(v))
            ax.scatter(x, v, s=34, alpha=0.75, color=colors.get(g, C["main"]),
                       edgecolor="white", linewidth=0.5, zorder=3)
            ax.hlines(v.median(), i - 0.22, i + 0.22, color=C["main"],
                      lw=2.2, zorder=4)
        ax.axhline(line, color=C["bad"], ls="--", lw=1.2, zorder=2)
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels(groups, fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.margins(x=0.3)

    ax = axes[2]
    for g in groups:
        sub = df[df["source"] == g]
        ax.scatter(sub["max_train_similarity"], sub["selectivity"], s=40,
                   alpha=0.8, color=colors.get(g, C["main"]),
                   edgecolor="white", linewidth=0.5, label=g)
    ax.axvline(0.4, color=C["bad"], ls="--", lw=1.2)
    ax.set_xlabel("학습셋과의 최대 유사도")
    ax.set_ylabel("선택성 (TYK2 - max JAK)")
    ax.set_title("새로움과 선택성의 관계", fontsize=10)
    ax.legend(fontsize=9)

    fig.suptitle("최종 후보의 합성 접근성과 도메인 적용성", fontsize=13)
    fig.tight_layout()
    save(fig, "fig10_assessment.png")


def main() -> int:
    print("그림 생성 중...")
    for fn in [fig_funnel, fig_attrition, fig_property_space,
               fig_model_comparison, fig_selectivity, fig_docking,
               fig_pareto, fig_candidates, fig_generated,
               fig_assessment]:
        try:
            fn()
        except Exception as e:  # noqa: BLE001
            print(f"  (건너뜀) {fn.__name__}: {e}")

    if not made:
        print("\n아직 결과 파일이 없어 만든 그림이 없습니다. "
              "파이프라인을 진행한 뒤 다시 실행하세요.")
        return 0
    (RESULTS / "figures_manifest.json").write_text(
        json.dumps({"figures": made}, indent=2, ensure_ascii=False),
        encoding="utf-8")
    print(f"\n{len(made)}장 생성 완료 -> experiment/figures/")

    # skill/ 은 그것만으로 보고서를 쓸 수 있어야 한다(교수가 skill 만 올려 재현한다).
    # 그림을 여기로 복사하지 않으면, 보고서를 쓰는 모델이 없는 그림을 제 손으로
    # 다시 그린다. 실제로 fig10 이 그렇게 다른 그림으로 바뀐 적이 있다.
    skill_figs = ROOT / "skill" / "figures"
    skill_figs.mkdir(parents=True, exist_ok=True)
    copied = 0
    for name in made:
        src, dst = FIG / name, skill_figs / name
        if src.exists():
            shutil.copyfile(src, dst)
            copied += 1
    print(f"{copied}장을 skill/figures/ 에 복사했습니다.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
