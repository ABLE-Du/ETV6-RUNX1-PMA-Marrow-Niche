"""
Reproduce Figure 1: Institutional ETV6-RUNX1 B-ALL Cohort Structure,
Long-Term EFS/OS (N = 108), CD33-Stratified EFS (N = 61), and Modern
Flow/RNA-seq Phenotypic-Genetic Bifurcation (N = 42).

Note: Requires the authorized institutional workbook
`TELAML1_Merged_Master_N129_Analysis.xlsx` in the project root directory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
from scipy.stats import mannwhitneyu, fisher_exact

ROOT = Path(".")
EXCEL_PATH = ROOT / "TELAML1_Merged_Master_N129_Analysis.xlsx"
OUT_DIR = ROOT / "results" / "PhaseA"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main():
    df_m = pd.read_excel(EXCEL_PATH, sheet_name="Master_Merged_N129")
    df_s = pd.read_excel(EXCEL_PATH, sheet_name="Survival_Cohort_N108")
    df_c = pd.read_excel(EXCEL_PATH, sheet_name="Verified_CD33_N81")
    df_f = pd.read_excel(EXCEL_PATH, sheet_name="Modern_Flow_RNAseq_N42")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    COL_NAVY = "#1B365D"
    COL_RED = "#C0392B"
    COL_BLUE = "#2471A3"
    COL_GRAY = "#566573"

    fig = plt.figure(figsize=(16.0, 11.6), dpi=300, facecolor="white")
    gs_top = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.0, 1.05],
        width_ratios=[1.02, 1.05],
        hspace=0.42, wspace=0.28,
        left=0.125, right=0.975, top=0.935, bottom=0.095
    )

    # Panel A: Nested Cohort & Protocol Eras
    gs_a = gs_top[0, 0].subgridspec(2, 1, height_ratios=[1.0, 1.1], hspace=0.52)
    ax_a1 = fig.add_subplot(gs_a[0])
    era_order = ["CCCG-2005/2009", "CCCG-2015", "CCCG-2020", "CCCG-2025"]
    era_counts = [int((df_m["Protocol_Group"] == e).sum()) for e in era_order]
    era_cols = ["#7F8C8D", "#2E86C1", "#1F618D", "#154360"]
    bars1 = ax_a1.bar(era_order, era_counts, color=era_cols, width=0.58, edgecolor="#1B2631", linewidth=0.7)
    for b, cnt in zip(bars1, era_counts):
        ax_a1.text(b.get_x() + b.get_width() / 2, cnt + 1.5, f"n = {cnt}", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
    ax_a1.set_ylim(0, max(era_counts) * 1.25)
    ax_a1.set_ylabel("Patients (n)")
    ax_a1.set_title("A   Institutional ETV6-RUNX1 Cohort Across Four CCCG Eras (2009–2026, N = 129)", loc="left", pad=8)

    ax_a2 = fig.add_subplot(gs_a[1])
    tiers = ["Total Cohort\n(2009–2026)", "Survival Tier\n(FU 58.5 mo)", "Verified CD33\n(QC-passed)", "Modern Flow +\nRNA-seq Tier"]
    t_vals = [129, 108, 81, 42]
    t_cols = ["#1B365D", "#2874A6", "#148F77", "#C0392B"]
    y_pos = np.arange(len(tiers))[::-1]
    bars2 = ax_a2.barh(y_pos, t_vals, color=t_cols, height=0.64, edgecolor="#1B2631", linewidth=0.7)
    ax_a2.set_yticks(y_pos)
    ax_a2.set_yticklabels(tiers, fontsize=8.4)
    ax_a2.set_xlim(0, 165)
    ax_a2.set_xlabel("Nested Analytic Tier Size (N)")
    for b, v in zip(bars2, t_vals):
        ax_a2.text(v + 2.8, b.get_y() + b.get_height() / 2, f"N = {v} ({100.0 * v / 129.0:.1f}%)", va="center", fontsize=8.6, fontweight="bold")

    # Panel B: KM EFS & OS (N = 108)
    ax_b = fig.add_subplot(gs_top[0, 1])
    km_efs = KaplanMeierFitter().fit(df_s["EFS_Months"] / 12.0, df_s["EFS_Event"], label="Event-Free Survival (12 events: 9 relapses, 3 TRMs)")
    km_os = KaplanMeierFitter().fit(df_s["OS_Months"] / 12.0, df_s["OS_Event"], label="Overall Survival (5 deaths)")
    km_os.plot_survival_function(ax=ax_b, ci_show=True, color=COL_NAVY, lw=2.2, ci_alpha=0.14)
    km_efs.plot_survival_function(ax=ax_b, ci_show=True, color=COL_RED, lw=2.2, ci_alpha=0.14)

    efs_5y = float(km_efs.predict(5.0)) * 100
    efs_10y = float(km_efs.predict(10.0)) * 100
    os_5y = float(km_os.predict(5.0)) * 100
    ax_b.axvline(5.0, color="#95A5A6", ls="--", lw=0.9)
    ax_b.axvline(10.0, color="#95A5A6", ls=":", lw=0.9)
    ax_b.set_xlim(0, 12.2)
    ax_b.set_ylim(0.55, 1.03)
    ax_b.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0])
    ax_b.set_yticklabels(["60%", "70%", "80%", "90%", "100%"])
    ax_b.set_xlabel("Time from Diagnosis (Years)")
    ax_b.set_ylabel("Survival Probability")
    ax_b.set_title("B   Long-Term EFS and OS in Institutional Survival Tier (N = 108)", loc="left", pad=8)
    ax_b.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.9, edgecolor="#D5D8DC")
    box_txt = (
        f"5-yr OS: {os_5y:.1f}%   |   5-yr EFS: {efs_5y:.1f}%   |   10-yr EFS: {efs_10y:.1f}%\n"
        "Multivariable Cox EFS (n = 102 with Day 19 MRD):\n"
        "• Age ≥ 10 yr: adjHR = 7.57 (95% CI 1.57–36.51), P = 0.0117\n"
        "• Day 19 MRD ≥ 1.0%: adjHR = 10.05 (95% CI 1.14–88.92), P = 0.0380"
    )
    ax_b.text(0.98, 0.34, box_txt, transform=ax_b.transAxes, ha="right", va="bottom", fontsize=8.0,
              bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8F9F9", edgecolor="#AEB6BF", lw=0.8))
    ticks_yr = [0, 2, 4, 6, 8, 10, 12]
    nar_efs = [int((df_s["EFS_Months"] / 12.0 >= t).sum()) for t in ticks_yr]
    ax_b.text(0.0, -0.175, "At risk (EFS):  " + "   ".join([f"{t}y:{n}" for t, n in zip(ticks_yr, nar_efs)]),
              transform=ax_b.transAxes, fontsize=7.8, color=COL_GRAY)

    # Panel C: KM EFS by Verified CD33 Status (N = 61)
    ax_c = fig.add_subplot(gs_top[1, 0])
    sub61 = df_c[df_c["Survival_Evaluable"] == 1].copy()
    g_neg = sub61[sub61["CD33_Pos"] == 0]
    g_pos = sub61[sub61["CD33_Pos"] == 1]
    lr = logrank_test(g_pos["EFS_Months"], g_neg["EFS_Months"], event_observed_A=g_pos["EFS_Event"], event_observed_B=g_neg["EFS_Event"])
    km_neg = KaplanMeierFitter().fit(g_neg["EFS_Months"] / 12.0, g_neg["EFS_Event"], label=f"CD33− (< 20%): n = {len(g_neg)}, 0 events (5-yr EFS 100.0%)")
    km_pos = KaplanMeierFitter().fit(g_pos["EFS_Months"] / 12.0, g_pos["EFS_Event"])
    km_pos = KaplanMeierFitter().fit(g_pos["EFS_Months"] / 12.0, g_pos["EFS_Event"], label=f"CD33+ (≥ 20%): n = {len(g_pos)}, 3 events (5-yr EFS {float(km_pos.predict(5.0))*100:.1f}%)")
    km_neg.plot_survival_function(ax=ax_c, ci_show=True, color=COL_BLUE, lw=2.3, ci_alpha=0.14)
    km_pos.plot_survival_function(ax=ax_c, ci_show=True, color=COL_RED, lw=2.3, ci_alpha=0.16)
    ax_c.set_xlim(0, 8.5)
    ax_c.set_ylim(0.55, 1.04)
    ax_c.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0])
    ax_c.set_yticklabels(["60%", "70%", "80%", "90%", "100%"])
    ax_c.set_xlabel("Time from Diagnosis (Years)")
    ax_c.set_ylabel("Event-Free Survival Probability")
    ax_c.set_title("C   EFS Stratified by Verified Diagnostic CD33 Status (N = 61)", loc="left", pad=8)
    ax_c.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#D5D8DC")
    ax_c.text(0.97, 0.42, f"Log-rank P = {lr.p_value:.4f}\nAll 3 EFS events occurred in CD33+\n(RFS sensitivity: 2/32 vs 0/29, P = 0.1363)",
              transform=ax_c.transAxes, ha="right", va="bottom", fontsize=8.3,
              bbox=dict(boxstyle="round,pad=0.4", facecolor="#FDEDEC", edgecolor=COL_RED, lw=0.8))
    ticks_c = [0, 2, 4, 6, 8]
    nar_neg = [int((g_neg["EFS_Months"] / 12.0 >= t).sum()) for t in ticks_c]
    nar_pos = [int((g_pos["EFS_Months"] / 12.0 >= t).sum()) for t in ticks_c]
    ax_c.text(0.0, -0.165,
              "At risk CD33−: " + "  ".join([f"{t}y:{n}" for t, n in zip(ticks_c, nar_neg)]) +
              "   |   CD33+: " + "  ".join([f"{t}y:{n}" for t, n in zip(ticks_c, nar_pos)]),
              transform=ax_c.transAxes, fontsize=7.7, color=COL_GRAY)

    # Panel D: Modern Tier (N = 42)
    gs_d = gs_top[1, 1].subgridspec(2, 2, hspace=0.46, wspace=0.34)
    rng = np.random.default_rng(42)

    def plot_box_strip(ax, col_name, ylabel, title_txt, p_txt, ylim=None, zero_line=False):
        sub = df_f[["CD33_Pos", col_name]].dropna()
        v0 = sub[sub["CD33_Pos"] == 0][col_name].values
        v1 = sub[sub["CD33_Pos"] == 1][col_name].values
        bp = ax.boxplot([v0, v1], positions=[0, 1], widths=0.45, patch_artist=True, showfliers=False,
                        medianprops=dict(color="black", lw=1.6), whiskerprops=dict(color="#34495E", lw=1.0), capprops=dict(color="#34495E", lw=1.0))
        bp["boxes"][0].set_facecolor("#AED6F1")
        bp["boxes"][1].set_facecolor("#F5B7B1")
        for idx, (vals, col) in enumerate([(v0, COL_BLUE), (v1, COL_RED)]):
            ax.scatter(np.full(len(vals), idx) + rng.normal(0, 0.06, size=len(vals)), vals, s=22, color=col, alpha=0.82, edgecolors="white", linewidths=0.4, zorder=3)
        if zero_line:
            ax.axhline(0, color="#7F8C8D", ls="--", lw=0.8)
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"CD33−\n(n={len(v0)})", f"CD33+\n(n={len(v1)})"], fontsize=8.3)
        ax.set_ylabel(ylabel, fontsize=8.5)
        ax.set_title(title_txt, fontsize=9.2, fontweight="bold", pad=5)
        if ylim:
            ax.set_ylim(*ylim)
        ymax, ymin = ax.get_ylim()[1], ax.get_ylim()[0]
        ybar = ymax - (ymax - ymin) * 0.11
        ax.plot([0, 0, 1, 1], [ybar - (ymax - ymin) * 0.025, ybar, ybar, ybar - (ymax - ymin) * 0.025], color="#2C3E50", lw=0.9)
        ax.text(0.5, ybar + (ymax - ymin) * 0.012, p_txt, ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    sub34 = df_f[["CD33_Pos", "CD34_Pct"]].dropna()
    p34 = mannwhitneyu(sub34[sub34["CD33_Pos"] == 1]["CD34_Pct"], sub34[sub34["CD33_Pos"] == 0]["CD34_Pct"]).pvalue
    plot_box_strip(fig.add_subplot(gs_d[0, 0]), "CD34_Pct", "CD34+ Blasts (%)", "D1   Diagnostic CD34%", f"P = {p34:.4f}", ylim=(-4, 118))

    sub38 = df_f[["CD33_Pos", "CD38_Pct"]].dropna()
    p38 = mannwhitneyu(sub38[sub38["CD33_Pos"] == 1]["CD38_Pct"], sub38[sub38["CD33_Pos"] == 0]["CD38_Pct"]).pvalue
    plot_box_strip(fig.add_subplot(gs_d[0, 1]), "CD38_Pct", "CD38+ Blasts (%)", "D2   Diagnostic CD38%", f"P = {p38:.4f}", ylim=(-4, 118))

    sublsc = df_f[["CD33_Pos", "LSC_Index_CD34_minus_CD38"]].dropna()
    plsc = mannwhitneyu(sublsc[sublsc["CD33_Pos"] == 1]["LSC_Index_CD34_minus_CD38"], sublsc[sublsc["CD33_Pos"] == 0]["LSC_Index_CD34_minus_CD38"]).pvalue
    plot_box_strip(fig.add_subplot(gs_d[1, 0]), "LSC_Index_CD34_minus_CD38", "CD34% − CD38% (%)", "D3   Flow LSC Index", f"P = {plsc:.4f}", ylim=(-105, 115), zero_line=True)

    ax_d4 = fig.add_subplot(gs_d[1, 1])
    pax_neg, n_neg = int(df_f[df_f["CD33_Pos"] == 0]["Alt_PAX5_BTG1"].sum()), int((df_f["CD33_Pos"] == 0).sum())
    pax_pos, n_pos = int(df_f[df_f["CD33_Pos"] == 1]["Alt_PAX5_BTG1"].sum()), int((df_f["CD33_Pos"] == 1).sum())
    _, p_pax = fisher_exact([[pax_pos, n_pos - pax_pos], [pax_neg, n_neg - pax_neg]])
    q_sub = df_f[["CD33_Pos", "CD34hi_CD38lo_Flag"]].dropna()
    q_neg, nq_neg = int(q_sub[q_sub["CD33_Pos"] == 0]["CD34hi_CD38lo_Flag"].sum()), int((q_sub["CD33_Pos"] == 0).sum())
    q_pos, nq_pos = int(q_sub[q_sub["CD33_Pos"] == 1]["CD34hi_CD38lo_Flag"].sum()), int((q_sub["CD33_Pos"] == 1).sum())
    _, p_q = fisher_exact([[q_pos, nq_pos - q_pos], [q_neg, nq_neg - q_neg]])

    x, w = np.array([0, 1]), 0.34
    vals_neg = [100.0 * pax_neg / n_neg, 100.0 * q_neg / nq_neg]
    vals_pos = [100.0 * pax_pos / n_pos, 100.0 * q_pos / nq_pos]
    b1 = ax_d4.bar(x - w / 2, vals_neg, width=w, color=COL_BLUE, edgecolor="#1B2631", lw=0.7, label="CD33−")
    b2 = ax_d4.bar(x + w / 2, vals_pos, width=w, color=COL_RED, edgecolor="#1B2631", lw=0.7, label="CD33+")
    for bar, txt in zip(b1, [f"{vals_neg[0]:.1f}%\n({pax_neg}/{n_neg})", f"{vals_neg[1]:.1f}%\n({q_neg}/{nq_neg})"]):
        ax_d4.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.8, txt, ha="center", va="bottom", fontsize=7.5)
    for bar, txt in zip(b2, [f"{vals_pos[0]:.1f}%\n({pax_pos}/{n_pos})", f"{vals_pos[1]:.1f}%\n({q_pos}/{nq_pos})"]):
        ax_d4.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.8, txt, ha="center", va="bottom", fontsize=7.5)
    ax_d4.set_xticks(x)
    ax_d4.set_xticklabels([f"PAX5/BTG1 Alt.\n(P={p_pax:.4f})", f"CD34≥50/CD38<50\n(P={p_q:.4f})"], fontsize=7.8)
    ax_d4.set_ylim(0, 62)
    ax_d4.set_ylabel("Prevalence (%)", fontsize=8.5)
    ax_d4.set_title("D4   Genetic & Primitive Bifurcation", fontsize=9.2, fontweight="bold", pad=5)
    ax_d4.legend(loc="upper left", frameon=False, fontsize=7.8)

    fig.text(0.555, 0.475, "D   Phenotypic & Genetic Bifurcation in Modern Flow + RNA-seq Tier (N = 42)", fontsize=10.5, fontweight="bold", ha="left")
    fig.savefig(OUT_DIR / "Fig1_Institutional_Cohort_Survival_CD33.pdf", dpi=300)
    fig.savefig(OUT_DIR / "Fig1_Institutional_Cohort_Survival_CD33.png", dpi=300)
    plt.close(fig)
    print("[OK] Saved Figure 1 to results/PhaseA/")


if __name__ == "__main__":
    main()
