#!/usr/bin/env python3
"""
Phase A: Local Clinical Ecological Anchor Figures (Figure 2 Extension)
Cohort: Modern_Flow_RNAseq_N42 (N = 42 pediatric ETV6-RUNX1 B-ALL)
Source: TELAML1_Merged_Master_N129_Analysis.xlsx

Outputs (saved to results/PhaseA/):
  - Fig2Ext_A_Flow12_Spearman_ClusterHeatmap.(pdf|png)  [300 dpi]
  - Fig2Ext_B_Clinical_Ecological_Anchors.(pdf|png)     [300 dpi]
  - PhaseA_Flow12_Spearman_Rho.csv
  - PhaseA_Flow12_Spearman_Pval.csv
  - PhaseA_Flow14_Pairwise_Long.csv
  - PhaseA_Clinical_Anchor_Stats.csv
  - PhaseA_PMA_Flow_PatientLevel.csv
"""

import os
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu, fisher_exact
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns

warnings.filterwarnings("ignore")

# Publication styling (Nature/Blood/Leukemia inspired)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.9,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#111111",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

BASE_DIR = r"."
XLSX_PATH = os.path.join(BASE_DIR, "TELAML1_Merged_Master_N129_Analysis.xlsx")
OUT_DIR = os.path.join(BASE_DIR, "results", "PhaseA")
os.makedirs(OUT_DIR, exist_ok=True)

# Journal color palette (NPG / Lancet inspired)
COL_PMA = "#D64550"      # Warm crimson (PMA-high / CD33+)
COL_CM = "#2B6CB0"       # Deep steel blue (CM-high / CD33-)
COL_TEAL = "#1F9D8B"     # Teal accent
COL_AMBER = "#E08E26"    # Warm amber
COL_SLATE = "#4A5568"    # Neutral slate
COL_LIGHT = "#EDF2F7"

def fmt_p(p):
    if pd.isna(p):
        return "NA"
    if p < 0.0001:
        return "P < 0.0001"
    elif p < 0.001:
        return f"P = {p:.4f}"
    else:
        return f"P = {p:.3f}"

def p_stars(p):
    if pd.isna(p):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""

def load_and_prepare():
    df = pd.read_excel(XLSX_PATH, sheet_name="Modern_Flow_RNAseq_N42")

    # Compute local flow-derived PMA_Flow_Score (rank-percentile normalized so missing CD38/CD123 handled cleanly)
    # Full 6-marker PMA_Flow_Score (n=24-25 with CD38 & CD123) and core 4-marker (CD33+CD34 - CD9-HLADR, n=42)
    pma_pos = ["CD33_Pct", "CD34_Pct", "CD123_Pct"]
    pma_neg = ["CD38_Pct", "CD9_Pct", "HLADR_Pct"]
    for c in pma_pos + pma_neg:
        df[c + "_rank"] = df[c].rank(pct=True)

    # Available-marker average difference (handles partial missingness in CD38/CD123 transparently)
    df["PMA_Flow_Pos_Mean"] = df[[c + "_rank" for c in pma_pos]].mean(axis=1)
    df["PMA_Flow_Neg_Mean"] = df[[c + "_rank" for c in pma_neg]].mean(axis=1)
    df["PMA_Flow_Score_6CD"] = df["PMA_Flow_Pos_Mean"] - df["PMA_Flow_Neg_Mean"]

    # Strict complete 6-CD score (only patients with all 6 measured)
    mask6 = df[pma_pos + pma_neg].notnull().all(axis=1)
    df["PMA_Flow_Score_6CD_Complete"] = np.where(mask6, df["PMA_Flow_Score_6CD"], np.nan)

    # Core 4-CD score available in all N=42 (CD33, CD34 vs CD9, HLA-DR)
    df["PMA_Flow_Score_4CD"] = (
        df[["CD33_Pct_rank", "CD34_Pct_rank"]].mean(axis=1)
        - df[["CD9_Pct_rank", "HLADR_Pct_rank"]].mean(axis=1)
    )
    med_pma = df["PMA_Flow_Score_6CD"].median()
    df["PMA_Flow_Group"] = np.where(df["PMA_Flow_Score_6CD"] >= med_pma, "PMA-high", "CM-high")

    # CD10 median split for grouped boxplot
    med_cd10 = df["CD10_Pct"].median()
    df["CD10_Group"] = np.where(df["CD10_Pct"] >= med_cd10, f"CD10-high\n(≥{med_cd10:.1f}%)", f"CD10-low\n(<{med_cd10:.1f}%)")
    return df

def compute_spearman_matrices(df):
    markers12 = [
        ("CD33_Pct", "CD33"),
        ("CD34_Pct", "CD34"),
        ("CD123_Pct", "CD123"),
        ("CD13_Pct", "CD13"),
        ("CD38_Pct", "CD38"),
        ("CD9_Pct", "CD9"),
        ("HLADR_Pct", "HLA-DR"),
        ("CD10_Pct", "CD10"),
        ("CD19_Pct", "CD19"),
        ("CD22_Pct", "CD22"),
        ("CD20_Pct", "CD20"),
        ("TDT_Pct", "TdT"),
    ]
    markers14 = markers12 + [
        ("cCD22_Pct", "cCD22"),
        ("cCD79a_Pct", "cCD79a"),
    ]

    def build(mlist):
        labels = [lbl for _, lbl in mlist]
        cols = [c for c, _ in mlist]
        k = len(cols)
        rho_mat = pd.DataFrame(np.eye(k), index=labels, columns=labels)
        p_mat = pd.DataFrame(np.zeros((k, k)), index=labels, columns=labels)
        n_mat = pd.DataFrame(np.zeros((k, k), dtype=int), index=labels, columns=labels)
        long_rows = []
        for i in range(k):
            n_mat.iloc[i, i] = int(df[cols[i]].notnull().sum())
            for j in range(i + 1, k):
                sub = df[[cols[i], cols[j]]].dropna()
                r, p = spearmanr(sub.iloc[:, 0], sub.iloc[:, 1])
                rho_mat.iloc[i, j] = rho_mat.iloc[j, i] = r
                p_mat.iloc[i, j] = p_mat.iloc[j, i] = p
                n_mat.iloc[i, j] = n_mat.iloc[j, i] = len(sub)
                long_rows.append({
                    "Marker_1": labels[i],
                    "Marker_2": labels[j],
                    "N_pairs": len(sub),
                    "Spearman_rho": round(float(r), 4),
                    "P_value": float(p),
                    "Significance": p_stars(p) if p < 0.05 else "ns",
                })
        long_df = pd.DataFrame(long_rows).sort_values("P_value")
        return rho_mat, p_mat, n_mat, long_df

    rho12, p12, n12, long12 = build(markers12)
    _, _, _, long14 = build(markers14)

    rho12.round(4).to_csv(os.path.join(OUT_DIR, "PhaseA_Flow12_Spearman_Rho.csv"))
    p12.to_csv(os.path.join(OUT_DIR, "PhaseA_Flow12_Spearman_Pval.csv"))
    n12.to_csv(os.path.join(OUT_DIR, "PhaseA_Flow12_Spearman_N.csv"))
    long14.to_csv(os.path.join(OUT_DIR, "PhaseA_Flow14_Pairwise_Long.csv"), index=False)
    return rho12, p12, n12, long12

def plot_fig2ext_a_heatmap(rho12, p12, n12):
    # Hierarchical clustering on correlation distance (1 - rho)
    dist = np.clip(1.0 - rho12.values, 0.0, 2.0)
    np.fill_diagonal(dist, 0.0)
    Z = linkage(squareform(dist, checks=False), method="average")
    order = leaves_list(Z)
    ord_labels = [rho12.index[i] for i in order]
    rho_ord = rho12.loc[ord_labels, ord_labels]
    p_ord = p12.loc[ord_labels, ord_labels]

    # Functional module annotation bar
    module_map = {
        "CD33": ("PMA Core", COL_PMA),
        "CD34": ("PMA Core", COL_PMA),
        "CD123": ("PMA Core", COL_PMA),
        "CD13": ("Myeloid Co-expr", "#E68A6E"),
        "CD38": ("CM / Antigen-Pres", COL_CM),
        "CD9": ("CM / Antigen-Pres", COL_CM),
        "HLA-DR": ("CM / Antigen-Pres", COL_CM),
        "CD10": ("B-Lineage Core", COL_TEAL),
        "CD19": ("B-Lineage Core", COL_TEAL),
        "CD22": ("B-Lineage Core", COL_TEAL),
        "CD20": ("B-Lineage Core", COL_TEAL),
        "TdT": ("B-Lineage Core", COL_TEAL),
    }

    cmap = LinearSegmentedColormap.from_list(
        "journal_div", ["#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"], N=256
    )

    from scipy.cluster.hierarchy import dendrogram

    fig = plt.figure(figsize=(10.2, 9.0))
    gs = gridspec.GridSpec(
        3, 3,
        width_ratios=[1.2, 0.25, 8.0],
        height_ratios=[1.2, 0.25, 8.0],
        wspace=0.03, hspace=0.03
    )

    # Top dendrogram
    ax_top = fig.add_subplot(gs[0, 2])
    dendrogram(Z, ax=ax_top, orientation="top", color_threshold=0, above_threshold_color="#444444")
    ax_top.axis("off")

    # Left dendrogram
    ax_left = fig.add_subplot(gs[2, 0])
    dendrogram(Z, ax=ax_left, orientation="left", color_threshold=0, above_threshold_color="#444444")
    ax_left.invert_yaxis()
    ax_left.axis("off")

    # Top module bar
    ax_tbar = fig.add_subplot(gs[1, 2])
    for idx, lbl in enumerate(ord_labels):
        ax_tbar.add_patch(plt.Rectangle((idx, 0), 1, 1, facecolor=module_map[lbl][1], edgecolor="white", lw=0.8))
    ax_tbar.set_xlim(0, len(ord_labels))
    ax_tbar.set_ylim(0, 1)
    ax_tbar.axis("off")

    # Left module bar
    ax_lbar = fig.add_subplot(gs[2, 1])
    for idx, lbl in enumerate(ord_labels):
        ax_lbar.add_patch(plt.Rectangle((0, idx), 1, 1, facecolor=module_map[lbl][1], edgecolor="white", lw=0.8))
    ax_lbar.set_xlim(0, 1)
    ax_lbar.set_ylim(len(ord_labels), 0)
    ax_lbar.axis("off")

    # Main heatmap
    ax_hm = fig.add_subplot(gs[2, 2])
    im = ax_hm.imshow(rho_ord.values, cmap=cmap, vmin=-0.85, vmax=0.85, aspect="equal")

    # Grid lines
    k = len(ord_labels)
    ax_hm.set_xticks(np.arange(k))
    ax_hm.set_yticks(np.arange(k))
    ax_hm.set_xticklabels(ord_labels, rotation=42, ha="right", fontsize=10.5, fontweight="bold")
    ax_hm.set_yticklabels(ord_labels, fontsize=10.5, fontweight="bold")
    ax_hm.set_xticks(np.arange(-0.5, k, 1), minor=True)
    ax_hm.set_yticks(np.arange(-0.5, k, 1), minor=True)
    ax_hm.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax_hm.tick_params(which="minor", bottom=False, left=False)
    ax_hm.yaxis.tick_right()

    # Cell annotations: rho + stars for P < 0.05
    for i in range(k):
        for j in range(k):
            r = rho_ord.iloc[i, j]
            p = p_ord.iloc[i, j]
            if i == j:
                ax_hm.text(j, i, "—", ha="center", va="center", fontsize=10.0, fontweight="bold", color="#F7FAFC")
            else:
                st = p_stars(p)
                txt_col = "white" if abs(r) >= 0.48 else "#1A202C"
                if st:
                    ax_hm.text(j, i - 0.14, f"{r:+.2f}", ha="center", va="center", fontsize=8.3, fontweight="bold", color=txt_col)
                    ax_hm.text(j, i + 0.24, st, ha="center", va="center", fontsize=10.5, fontweight="bold", color=txt_col)
                else:
                    ax_hm.text(j, i, f"{r:+.2f}", ha="center", va="center", fontsize=7.6, color="#555555" if abs(r) < 0.3 else txt_col)

    # Colorbar
    cbar_ax = fig.add_axes([0.04, 0.08, 0.16, 0.022])
    cb = fig.colorbar(im, cax=cbar_ax, orientation="horizontal")
    cb.set_label("Spearman ρ", fontsize=9.5, fontweight="bold")
    cb.set_ticks([-0.8, -0.4, 0, 0.4, 0.8])
    cb.ax.tick_params(labelsize=8.5)

    # Module legend cleanly placed inside top-left whitespace with zero title overlap
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor=COL_PMA, label="PMA Core (CD33/CD34/CD123)"),
        Patch(facecolor="#E68A6E", label="Myeloid Co-expr (CD13)"),
        Patch(facecolor=COL_CM, label="CM / MHC-II (CD38/CD9/HLA-DR)"),
        Patch(facecolor=COL_TEAL, label="B-Lineage Core"),
    ]
    fig.legend(
        handles=legend_handles, loc="upper left", bbox_to_anchor=(0.01, 0.905),
        frameon=True, facecolor="white", edgecolor="#CBD5E0", fontsize=7.8, title="Functional Module", title_fontsize=8.3
    )

    fig.suptitle(
        "Immunophenotypic Co-expression Architecture in Pediatric ETV6-RUNX1 B-ALL\n"
        "(Modern Flow Cohort N = 42; Pairwise Spearman Correlation, *P < 0.05, **P < 0.01, ***P < 0.001)",
        fontsize=12.0, fontweight="bold", y=1.015
    )

    for ext in ["pdf", "png"]:
        out = os.path.join(OUT_DIR, f"Fig2Ext_A_Flow12_Spearman_ClusterHeatmap.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)

def add_scatter_panel(ax, df, xcol, ycol, xlabel, ylabel, title, color_col="CD33_Pos", robust=False):
    from scipy.stats import theilslopes
    sub = df[[xcol, ycol, color_col]].dropna()
    r, p = spearmanr(sub[xcol], sub[ycol])
    x = sub[xcol].values
    y = sub[ycol].values
    xs = np.linspace(x.min(), x.max(), 100)

    if robust:
        slope, intercept, _, _ = theilslopes(y, x)
    else:
        slope, intercept = np.polyfit(x, y, 1)
    ys = slope * xs + intercept

    # Bootstrap CI
    rng = np.random.default_rng(42)
    boots = []
    for _ in range(400):
        idx = rng.integers(0, len(x), len(x))
        if np.std(x[idx]) > 0:
            if robust:
                b1, b0, _, _ = theilslopes(y[idx], x[idx])
            else:
                b1, b0 = np.polyfit(x[idx], y[idx], 1)
            boots.append(b1 * xs + b0)
    boots = np.array(boots)
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)

    ax.fill_between(xs, lo, hi, color="#A0AEC0", alpha=0.22, zorder=1)
    ax.plot(xs, ys, color="#2D3748", lw=1.6, ls="--", zorder=2)

    for val, lbl, col, mk in [(1, "CD33+ (≥20%)", COL_PMA, "o"), (0, "CD33− (<20%)", COL_CM, "s")]:
        s2 = sub[sub[color_col] == val]
        ax.scatter(s2[xcol], s2[ycol], c=col, marker=mk, s=46, alpha=0.88, edgecolors="white", linewidths=0.7, label=lbl, zorder=3)

    ax.set_xlabel(xlabel, fontsize=9.8, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=9.8, fontweight="bold")
    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.22, ls=":")

    y_top = sub[ycol].max()
    y_min = sub[ycol].min()
    span = y_top - y_min if y_top > y_min else 1.0
    ax.set_ylim(y_min - 0.08 * span, y_top + 0.20 * span)
    ax.text(
        0.04, 0.96,
        f"Spearman ρ = {r:+.3f}\n{fmt_p(p)} (n = {len(sub)})",
        transform=ax.transAxes, ha="left", va="top", fontsize=8.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E0", alpha=0.92)
    )
    return {"Comparison": f"{xcol} vs {ycol}", "Test": "Spearman", "N": len(sub), "Statistic": round(float(r), 4), "P_value": float(p), "Group_Summary": f"median_x={sub[xcol].median():.2f}; median_y={sub[ycol].median():.2f}"}

def add_boxplot_panel(ax, df, gcol, ycol, g_order, palette, ylabel, title):
    sub = df[[gcol, ycol]].dropna()
    g0 = sub[sub[gcol] == g_order[0]][ycol]
    g1 = sub[sub[gcol] == g_order[1]][ycol]
    stat, p = mannwhitneyu(g0, g1, alternative="two-sided")

    data = [g0.values, g1.values]
    bp = ax.boxplot(
        data, positions=[0, 1], widths=0.44, patch_artist=True, showfliers=False,
        medianprops=dict(color="#111111", lw=1.8),
        whiskerprops=dict(color="#333333", lw=1.1),
        capprops=dict(color="#333333", lw=1.1),
        boxprops=dict(edgecolor="#222222", lw=1.1)
    )
    for patch, col in zip(bp["boxes"], palette):
        patch.set_facecolor(col)
        patch.set_alpha(0.32)

    rng = np.random.default_rng(123)
    for pos, vals, col in zip([0, 1], data, palette):
        jitter = rng.uniform(-0.11, 0.11, size=len(vals))
        ax.scatter(pos + jitter, vals, c=col, s=38, alpha=0.88, edgecolors="white", lw=0.6, zorder=4)

    ymax = max(g0.max(), g1.max())
    ymin = min(g0.min(), g1.min())
    span = ymax - ymin if ymax > ymin else 1.0
    bar_y = ymax + 0.08 * span
    ax.plot([0, 0, 1, 1], [bar_y, bar_y + 0.03 * span, bar_y + 0.03 * span, bar_y], color="#222222", lw=1.1)
    ax.text(0.5, bar_y + 0.05 * span, f"Mann-Whitney {fmt_p(p)}", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
    ax.set_ylim(ymin - 0.08 * span, ymax + 0.24 * span)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"{g_order[0]}\n(n={len(g0)})", f"{g_order[1]}\n(n={len(g1)})"], fontsize=9.2, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=9.8, fontweight="bold")
    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", alpha=0.22, ls=":")

    return {
        "Comparison": f"{ycol} by {gcol}",
        "Test": "Mann-Whitney U",
        "N": len(sub),
        "Statistic": round(float(stat), 2),
        "P_value": float(p),
        "Group_Summary": f"{g_order[0]}: med={g0.median():.2f} (IQR {g0.quantile(0.25):.1f}-{g0.quantile(0.75):.1f}) vs {g_order[1]}: med={g1.median():.2f} (IQR {g1.quantile(0.25):.1f}-{g1.quantile(0.75):.1f})"
    }

def plot_fig2ext_b_anchors(df):
    stats_rows = []
    fig, axes = plt.subplots(2, 3, figsize=(15.4, 9.8))
    plt.subplots_adjust(wspace=0.30, hspace=0.40)

    med_cd10 = df["CD10_Pct"].median()
    cd10_low_lbl = f"CD10-low\n(<{med_cd10:.1f}%)"
    cd10_high_lbl = f"CD10-high\n(≥{med_cd10:.1f}%)"
    cd10_order = [cd10_low_lbl, cd10_high_lbl]

    df["CD33_Label"] = np.where(df["CD33_Pos"] == 1, "CD33+ (≥20%)", "CD33− (<20%)")

    # Row 1: CD10 ecological anchors (BM Blasts & Baseline PLT) + Grouped Boxplots
    stats_rows.append(add_scatter_panel(
        axes[0, 0], df, "CD10_Pct", "BM_Blasts_D0",
        "CD10 Expression (%)", "Diagnosis BM Blasts (%)",
        "A. CD10 vs. Diagnosis BM Blast Burden", robust=True
    ))
    stats_rows.append(add_scatter_panel(
        axes[0, 1], df, "CD10_Pct", "PLT",
        "CD10 Expression (%)", "Baseline Platelets (×10⁹/L)",
        "B. CD10 vs. Baseline Platelets (Robust Fit)", robust=True
    ))
    stats_rows.append(add_boxplot_panel(
        axes[0, 2], df, "CD10_Group", "BM_Blasts_D0", cd10_order,
        [COL_TEAL, COL_AMBER], "Diagnosis BM Blasts (%)",
        "C. BM Blast Burden by CD10 Dichotomy"
    ))

    # Row 2: CD10->PLT boxplot, CD34 vs CD9 inverse polarity, and non-circular CD9/CD123 by CD33 status
    stats_rows.append(add_boxplot_panel(
        axes[1, 0], df, "CD10_Group", "PLT", cd10_order,
        [COL_TEAL, COL_AMBER], "Baseline Platelets (×10⁹/L)",
        "D. Baseline PLT by CD10 Dichotomy"
    ))
    stats_rows.append(add_scatter_panel(
        axes[1, 1], df, "CD34_Pct", "CD9_Pct",
        "CD34 Expression (%)", "CD9 Expression (%)",
        "E. CD34 vs. CD9 Inverse Polarity (PMA–CM Axis)", robust=False
    ))

    # Panel F: Dual-marker grouped boxplot of CD9 & CD123 by CD33 status (non-circular)
    ax = axes[1, 2]
    rng = np.random.default_rng(77)
    positions = [0, 0.75, 2.0, 2.75]
    sub_cd9_neg = df[df["CD33_Pos"] == 0]["CD9_Pct"].dropna()
    sub_cd9_pos = df[df["CD33_Pos"] == 1]["CD9_Pct"].dropna()
    sub_123_neg = df[df["CD33_Pos"] == 0]["CD123_Pct"].dropna()
    sub_123_pos = df[df["CD33_Pos"] == 1]["CD123_Pct"].dropna()
    _, p_cd9 = mannwhitneyu(sub_cd9_neg, sub_cd9_pos)
    _, p_123 = mannwhitneyu(sub_123_neg, sub_123_pos)

    dlist = [sub_cd9_neg.values, sub_cd9_pos.values, sub_123_neg.values, sub_123_pos.values]
    cols = [COL_CM, COL_PMA, COL_CM, COL_PMA]
    bp = ax.boxplot(
        dlist, positions=positions, widths=0.48, patch_artist=True, showfliers=False,
        medianprops=dict(color="#111111", lw=1.7),
        whiskerprops=dict(color="#333333", lw=1.1),
        capprops=dict(color="#333333", lw=1.1),
        boxprops=dict(edgecolor="#222222", lw=1.1)
    )
    for patch, col in zip(bp["boxes"], cols):
        patch.set_facecolor(col)
        patch.set_alpha(0.32)
    for pos, vals, col in zip(positions, dlist, cols):
        jit = rng.uniform(-0.12, 0.12, size=len(vals))
        ax.scatter(pos + jit, vals, c=col, s=32, alpha=0.88, edgecolors="white", lw=0.6, zorder=4)

    for (x1, x2, pval) in [(0, 0.75, p_cd9), (2.0, 2.75, p_123)]:
        ax.plot([x1, x1, x2, x2], [100, 103, 103, 100], color="#222222", lw=1.1)
        ax.text((x1 + x2) / 2, 105, fmt_p(pval), ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.axvline(1.375, color="#CBD5E0", ls="--", lw=1.0)
    ax.set_ylim(-6, 118)
    ax.set_xticks([0.375, 2.375])
    ax.set_xticklabels([f"CD9 (%)\n(n={len(sub_cd9_neg)} vs {len(sub_cd9_pos)})", f"CD123 (%)\n(n={len(sub_123_neg)} vs {len(sub_123_pos)})"], fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Surface Expression (%)", fontsize=9.8, fontweight="bold")
    ax.set_title("F. CD9 & CD123 Polarity by CD33 Status", fontsize=10.5, fontweight="bold", pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", alpha=0.22, ls=":")

    stats_rows.append({
        "Comparison": "CD9_Pct by CD33_Pos", "Test": "Mann-Whitney U",
        "N": len(sub_cd9_neg) + len(sub_cd9_pos), "Statistic": round(float(mannwhitneyu(sub_cd9_neg, sub_cd9_pos)[0]), 2),
        "P_value": float(p_cd9),
        "Group_Summary": f"CD33- med={sub_cd9_neg.median():.1f}% vs CD33+ med={sub_cd9_pos.median():.1f}%"
    })
    stats_rows.append({
        "Comparison": "CD123_Pct by CD33_Pos", "Test": "Mann-Whitney U",
        "N": len(sub_123_neg) + len(sub_123_pos), "Statistic": round(float(mannwhitneyu(sub_123_neg, sub_123_pos)[0]), 2),
        "P_value": float(p_123),
        "Group_Summary": f"CD33- med={sub_123_neg.median():.1f}% vs CD33+ med={sub_123_pos.median():.1f}%"
    })

    # Shared legend for CD33+ / CD33-
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.955),
        ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E0", fontsize=9.5
    )

    fig.suptitle(
        "Clinical & Immunophenotypic Ecological Anchors in Pediatric ETV6-RUNX1 B-ALL (Modern Flow Cohort, N = 42)",
        fontsize=13.0, fontweight="bold", y=0.99
    )
    fig.text(
        0.5, 0.005,
        "Note: Spleen/liver enlargement columns are not present in TELAML1_Merged_Master_N129_Analysis.xlsx; panels E–F anchor CD9/CD123 to CD34/CD33 functional polarity.",
        ha="center", va="bottom", fontsize=8.5, style="italic", color="#4A5568"
    )

    for ext in ["pdf", "png"]:
        out = os.path.join(OUT_DIR, f"Fig2Ext_B_Clinical_Ecological_Anchors.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # Additional clinical & genetic stats for comprehensive Phase A summary table
    for ycol in ["BM_Blasts_D0", "PLT", "WBC", "Hb", "D5_PB_Blasts", "D19_MRD", "CD33_Pct", "CD34_Pct", "CD38_Pct", "HLADR_Pct"]:
        sub = df[["CD10_Group", ycol]].dropna()
        if len(sub) >= 6:
            g0 = sub[sub["CD10_Group"] == cd10_low_lbl][ycol]
            g1 = sub[sub["CD10_Group"] == cd10_high_lbl][ycol]
            stat, p = mannwhitneyu(g0, g1)
            stats_rows.append({
                "Comparison": f"{ycol} by CD10_Group",
                "Test": "Mann-Whitney U",
                "N": len(sub),
                "Statistic": round(float(stat), 2),
                "P_value": float(p),
                "Group_Summary": f"CD10-low med={g0.median():.2f} vs CD10-high med={g1.median():.2f}"
            })

    # Additional CD123 & CD9 clinical correlations
    for m in ["CD123_Pct", "CD9_Pct", "PMA_Flow_Score_6CD", "PMA_Flow_Score_4CD"]:
        for c in ["WBC", "Hb", "PLT", "BM_Blasts_D0", "D5_PB_Blasts", "D19_MRD"]:
            sub = df[[m, c]].dropna()
            r, p = spearmanr(sub[m], sub[c])
            stats_rows.append({
                "Comparison": f"{m} vs {c}",
                "Test": "Spearman",
                "N": len(sub),
                "Statistic": round(float(r), 4),
                "P_value": float(p),
                "Group_Summary": f"med_x={sub[m].median():.2f}; med_y={sub[c].median():.2f}"
            })

    # PAX5/BTG1 enrichment in CM-high vs PMA-high (Fisher's exact test)
    tab = pd.crosstab(df["PMA_Flow_Group"], df["Alt_PAX5_BTG1"])
    if tab.shape == (2, 2):
        odds, pf = fisher_exact(tab)
        stats_rows.append({
            "Comparison": "Alt_PAX5_BTG1 in CM-high vs PMA-high",
            "Test": "Fisher exact",
            "N": len(df),
            "Statistic": round(float(odds), 4) if np.isfinite(odds) else np.inf,
            "P_value": float(pf),
            "Group_Summary": f"CM-high: {tab.loc['CM-high', 1]}/{tab.loc['CM-high'].sum()} vs PMA-high: {tab.loc['PMA-high', 1]}/{tab.loc['PMA-high'].sum()}"
        })

    stats_df = pd.DataFrame(stats_rows).drop_duplicates(subset=["Comparison", "Test"])
    stats_df.to_csv(os.path.join(OUT_DIR, "PhaseA_Clinical_Anchor_Stats.csv"), index=False)
    df.to_csv(os.path.join(OUT_DIR, "PhaseA_PMA_Flow_PatientLevel.csv"), index=False)
    return stats_df

def main():
    df = load_and_prepare()
    rho12, p12, n12, long12 = compute_spearman_matrices(df)
    plot_fig2ext_a_heatmap(rho12, p12, n12)
    stats_df = plot_fig2ext_b_anchors(df)
    print("Phase A completed successfully!")
    print("\nTop significant flow-flow Spearman pairs (12 markers):")
    print(long12[long12["P_value"] < 0.05].to_string(index=False))
    print("\nTop significant clinical/ecological anchor tests (P < 0.10):")
    print(stats_df[stats_df["P_value"] < 0.10].sort_values("P_value").to_string(index=False))

if __name__ == "__main__":
    main()
