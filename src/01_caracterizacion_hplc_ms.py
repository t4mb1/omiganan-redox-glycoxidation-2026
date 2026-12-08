"""
Caracterización analítica por RP-HPLC y espectrometría de masas ESI-ITMS.

Procesa los cromatogramas de fase reversa en los canales PDA CH9 (240 nm) y CH10 (280 nm)
y genera la Figura 1 a 300 DPI en figures/main/ junto con el panel ESI-ITMS.
"""

from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_EXP = REPO_ROOT / "data" / "experimental"
FIG_MAIN = REPO_ROOT / "figures" / "main"


def format_decimal_comma(val: float, _pos: int) -> str:
    return f"{val:.1f}".replace(".", ",")


def analyze_rp_hplc() -> dict:
    df = pd.read_csv(DATA_EXP / "rp_hplc_chromatogram_ch9_ch10.csv")
    tr_ch9 = float(df.loc[int(df["CH9_intensity"].idxmax()), "retention_time_min"])
    tr_ch10 = float(df.loc[int(df["CH10_intensity"].idxmax()), "retention_time_min"])
    return {
        "n_points": len(df),
        "tR_CH9_min": round(tr_ch9, 2),
        "tR_CH10_min": round(tr_ch10, 2),
        "CH9_max_intensity": round(float(df["CH9_intensity"].max()), 1),
        "CH10_max_intensity": round(float(df["CH10_intensity"].max()), 1),
    }


def plot_figure_01() -> Path:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
    plt.rcParams["axes.edgecolor"] = "#000000"

    df = pd.read_csv(DATA_EXP / "rp_hplc_chromatogram_ch9_ch10.csv")
    ms_panel = Image.open(DATA_EXP / "esi_itms_spectrum_panel.png").convert("RGB")
    ms_w, ms_h = ms_panel.size

    fig_w, fig_h = 16.2, 5.2
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=300, facecolor="#FFFFFF")

    y_axis_fig = 0.145
    ax_height_fig = 0.750
    ax_a = fig.add_axes([0.062, y_axis_fig, 0.395, ax_height_fig])
    ax_a.set_facecolor("#FFFFFF")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.spines["left"].set_linewidth(1.0)
    ax_a.spines["bottom"].set_linewidth(1.0)

    ax_a.plot(
        df["retention_time_min"], df["CH9_intensity"],
        color="#1B3699", lw=1.15, zorder=3, label="omiganan-test2-170426_1 - CH9 (240 nm)",
    )
    ax_a.plot(
        df["retention_time_min"], df["CH10_intensity"],
        color="#C42020", lw=0.95, zorder=4, label="omiganan-test2-170426_1 - CH10 (280 nm)",
    )
    ax_a.set_xlim(0.0, 70.0)
    ax_a.set_ylim(-110_000.0, 2_550_000.0)
    ax_a.xaxis.set_major_locator(FixedLocator([0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 69]))
    ax_a.xaxis.set_major_formatter(FuncFormatter(format_decimal_comma))
    ax_a.xaxis.set_minor_locator(MultipleLocator(1.0))
    ax_a.yaxis.set_major_locator(FixedLocator([0, 1_000_000, 2_000_000, 2_400_000]))
    ax_a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v))}"))
    ax_a.yaxis.set_minor_locator(MultipleLocator(200_000))
    ax_a.tick_params(axis="both", which="major", direction="out", length=4.5, width=0.9, labelsize=8.0)
    ax_a.tick_params(axis="both", which="minor", direction="out", length=2.3, width=0.65)
    ax_a.set_xlabel("Retention Time [min]", fontsize=10.0, labelpad=5)
    ax_a.set_ylabel("Intensity (uAU)", fontsize=10.0, labelpad=6)

    leg = ax_a.legend(
        loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#444444",
        framealpha=1.0, fontsize=7.6, borderpad=0.45, handlelength=1.8, labelspacing=0.32,
    )
    leg.get_frame().set_linewidth(0.75)

    img_top_fig = 0.975
    img_h_fig = (img_top_fig - y_axis_fig) / (877.0 / ms_h)
    img_bottom_fig = img_top_fig - img_h_fig
    img_w_fig = img_h_fig * (fig_h / fig_w) * (ms_w / ms_h)
    ax_b = fig.add_axes([0.492, img_bottom_fig, img_w_fig, img_h_fig])
    ax_b.imshow(ms_panel, interpolation="lanczos")
    ax_b.axis("off")

    fig.text(0.012, 0.960, "(A)", fontsize=13, fontweight="bold", ha="left", va="top")
    fig.text(0.474, 0.960, "(B)", fontsize=13, fontweight="bold", ha="left", va="top")

    FIG_MAIN.mkdir(parents=True, exist_ok=True)
    out = FIG_MAIN / "Figure_01_Analytical_Characterization_RP_HPLC_ESI_ITMS.png"
    fig.savefig(out, dpi=300, facecolor="#FFFFFF")
    plt.close(fig)
    return out


def run(render_figures: bool = True) -> dict:
    hplc = analyze_rp_hplc()
    print(f"[01] RP-HPLC: tR(CH9, 240 nm) = {hplc['tR_CH9_min']} min | tR(CH10, 280 nm) = {hplc['tR_CH10_min']} min")
    if render_figures:
        out = plot_figure_01()
        hplc["figure_01"] = str(out.relative_to(REPO_ROOT))
    return hplc


if __name__ == "__main__":
    run(render_figures=True)
