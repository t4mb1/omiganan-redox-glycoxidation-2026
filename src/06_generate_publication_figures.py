"""
Stage 06: Reproducible Diagnostic Figure Rendering (300 DPI).

Generates verification summary figures directly from the curated CSV tables
and 3D coordinates into figures/reproduced_check/ without overwriting the
locked thesis figures in figures/main_manuscript/ or figures/supplementary_annex/.
"""

from pathlib import Path
import importlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = REPO_ROOT / "figures" / "reproduced_check"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def plot_rp_hplc() -> Path:
    df = pd.read_csv(REPO_ROOT / "data" / "experimental" / "rp_hplc_chromatogram_ch9_ch10.csv")
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.plot(df["retention_time_min"], df["CH9_intensity"] / 1e6, lw=1.2, color="#1D4ED8", label="CH9 (214/220 nm)")
    ax.plot(df["retention_time_min"], df["CH10_intensity"] / 1e6, lw=1.1, color="#DC2626", label="CH10 (280 nm)")
    ax.set_xlabel("Retention time (min)")
    ax.set_ylabel("Intensity (x 10^6 uAU)")
    ax.set_title("RP-HPLC C18 Purification Profile of Synthetic Omiganan (tR = 37.8 min)")
    ax.legend(frameon=False)
    out = OUT_DIR / "check_rp_hplc_chromatogram.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return out


def plot_pareto_and_dls() -> Path:
    df72 = pd.read_csv(REPO_ROOT / "data" / "computed_tables" / "combinatorial_library_72_dodecapeptides.csv")
    df_dls = pd.read_csv(REPO_ROOT / "data" / "experimental" / "dls_26_validated_measurements.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8))

    # Panel A: DLS 20-sample chronic glycoxidation DCR kinetics
    glyc = df_dls[df_dls["Ensayo_Experimental"].str.contains("Glicoxidación")]
    for ag, col in [("Control", "#64748B"), ("Glucosa", "#2563EB"), ("Metilglioxal", "#D97706"), ("Glioxal", "#DC2626")]:
        sub = glyc[glyc["Agente"] == ag].sort_values("Tiempo_h")
        ax1.plot(sub["Tiempo_h"], sub["DerivedCountRate_kcps"], "o-", color=col, lw=1.8, label=ag)
    ax1.set_xlabel("Incubation time (h)")
    ax1.set_ylabel("Derived Count Rate (kcps)")
    ax1.set_title("A) DLS 20-Sample Glycoxidation Series (20 uM)")
    ax1.legend(frameon=False)

    # Panel B: Combinatorial 72-variant Pareto optimization landscape
    rest = df72[df72["Pareto_Rank"] > 1]
    front = df72[df72["Pareto_Rank"] == 1]
    ax2.scatter(rest["Neg_dG_postHOCl"], rest["Selectivity_IS_postHOCl"], c=rest["Vanguard_Resilience_Score"], cmap="viridis", s=45, alpha=0.75)
    ax2.scatter(front["Neg_dG_postHOCl"], front["Selectivity_IS_postHOCl"], c="#DC2626", s=95, edgecolors="black", zorder=5, label="Pareto Rank 1")
    for cid in ["OMG_001", "OMG_045", "OMG_072"]:
        row = df72[df72["compound_id"] == cid].iloc[0]
        ax2.annotate(cid, (row["Neg_dG_postHOCl"], row["Selectivity_IS_postHOCl"]), xytext=(5, 4), textcoords="offset points", fontsize=8.5, fontweight="bold")
    ax2.set_xlabel(r"$-\Delta G_{\mathrm{bind}}$ post-HOCl 10:1 (kcal/mol)")
    ax2.set_ylabel("Selectivity Index post-HOCl (HC50 / MIC90)")
    ax2.set_title("B) Combinatorial Library (N = 72) Pareto Frontier")
    ax2.legend(frameon=False)

    out = OUT_DIR / "check_dls_and_pareto_landscape.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return out


def main() -> None:
    p1 = plot_rp_hplc()
    p2 = plot_pareto_and_dls()
    print("=== Stage 06: Diagnostic Figure Generation ===")
    print(f"  Rendered: {p1.relative_to(REPO_ROOT)}")
    print(f"  Rendered: {p2.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
