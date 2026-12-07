"""
Reproducible Stage 01B: Regenerate Figure 1 (RP-HPLC CH9 240 nm & CH10 280 nm + ESI-ITMS)
at 300 DPI directly from repository CSV and clean MS panel asset.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
HPLC_CSV = REPO_ROOT / "data" / "experimental" / "rp_hplc_chromatogram_ch9_ch10.csv"
MS_PANEL = REPO_ROOT / "data" / "experimental" / "esi_itms_clean_panel.png"
FIG_OUT = REPO_ROOT / "figures" / "main_manuscript" / "Figure_01_Analytical_Characterization_RP_HPLC_ESI_ITMS.png"


def format_chile_tick(val: float, pos: int) -> str:
    return f"{val:.1f}".replace(".", ",")


def style_hplc_axis(ax: plt.Axes, df: pd.DataFrame, font_scale: float = 1.0) -> None:
    ax.set_facecolor("#FFFFFF")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)
    ax.spines["left"].set_color("#000000")
    ax.spines["bottom"].set_color("#000000")

    ax.plot(
        df["retention_time_min"],
        df["CH9_intensity"],
        color="#1B3699",
        lw=1.15,
        zorder=3,
        label="omiganan-test2-170426_1 - CH9 (240 nm)",
    )
    ax.plot(
        df["retention_time_min"],
        df["CH10_intensity"],
        color="#C42020",
        lw=0.95,
        zorder=4,
        label="omiganan-test2-170426_1 - CH10 (280 nm)",
    )

    ax.set_xlim(0.0, 70.0)
    ax.set_ylim(-110_000.0, 2_550_000.0)

    x_major = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 69]
    ax.xaxis.set_major_locator(FixedLocator(x_major))
    ax.xaxis.set_major_formatter(FuncFormatter(format_chile_tick))
    ax.xaxis.set_minor_locator(MultipleLocator(1.0))

    y_major = [0, 1_000_000, 2_000_000, 2_400_000]
    ax.yaxis.set_major_locator(FixedLocator(y_major))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v))}"))
    ax.yaxis.set_minor_locator(MultipleLocator(200_000))

    ax.tick_params(
        axis="both",
        which="major",
        direction="out",
        length=4.5,
        width=0.9,
        color="#000000",
        labelcolor="#000000",
        labelsize=8.0 * font_scale,
    )
    ax.tick_params(
        axis="both",
        which="minor",
        direction="out",
        length=2.3,
        width=0.65,
        color="#000000",
    )

    ax.set_xlabel("Retention Time [min]", fontsize=10.0 * font_scale, color="#000000", labelpad=5)
    ax.set_ylabel("Intensity (uAU)", fontsize=10.0 * font_scale, color="#000000", labelpad=6)

    leg = ax.legend(
        loc="upper right",
        frameon=True,
        facecolor="#FFFFFF",
        edgecolor="#444444",
        framealpha=1.0,
        fontsize=7.6 * font_scale,
        borderpad=0.45,
        handlelength=1.8,
        labelspacing=0.32,
    )
    leg.get_frame().set_linewidth(0.75)


def main() -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
    plt.rcParams["axes.edgecolor"] = "#000000"

    df = pd.read_csv(HPLC_CSV)
    ms_clean = Image.open(MS_PANEL).convert("RGB")
    ms_w, ms_h = ms_clean.size

    fig_w, fig_h = 16.2, 5.2
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=300, facecolor="#FFFFFF")

    y_axis_fig = 0.145
    ax_height_fig = 0.750

    ax_a = fig.add_axes([0.062, y_axis_fig, 0.395, ax_height_fig])
    style_hplc_axis(ax_a, df, font_scale=1.0)

    img_top_fig = 0.975
    img_h_fig = (img_top_fig - y_axis_fig) / (877.0 / ms_h)
    img_bottom_fig = img_top_fig - img_h_fig
    img_w_fig = img_h_fig * (fig_h / fig_w) * (ms_w / ms_h)
    img_left_fig = 0.492

    ax_b = fig.add_axes([img_left_fig, img_bottom_fig, img_w_fig, img_h_fig])
    ax_b.imshow(ms_clean, interpolation="lanczos")
    ax_b.axis("off")

    fig.text(0.012, 0.960, "(A)", fontsize=13, fontweight="bold", color="#000000", ha="left", va="top")
    fig.text(0.474, 0.960, "(B)", fontsize=13, fontweight="bold", color="#000000", ha="left", va="top")

    FIG_OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_OUT, dpi=300, facecolor="#FFFFFF")
    plt.close(fig)
    print(f"Regenerated Figure 1 (CH9 240 nm / CH10 280 nm): {FIG_OUT}")


if __name__ == "__main__":
    main()
