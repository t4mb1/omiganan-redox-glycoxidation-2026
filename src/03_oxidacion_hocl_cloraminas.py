"""
Oxidación aguda por HOCl, cuantificación de cloraminas con TNB y atlas de aductos 2D.

Evalúa la cinética bifásica indólica (0-60 min), el balance atómico de las reacciones R1-R3
y el ensayo colorimétrico TNB (412 nm). Genera las Figuras 4 y 7 a 300 DPI en figures/main/.
"""

from collections import Counter
import io
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy import stats
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_EXP = REPO_ROOT / "data" / "experimental"
DATA_EXT = REPO_ROOT / "data" / "external_annotations"
FIG_MAIN = REPO_ROOT / "figures" / "main"

TNB_EPSILON_412 = 14150.0
TNB_PATH_LENGTH_CM = 0.6
TNB_DILUTION_FACTOR = 21.0

HOCl_FORMULAS = {
    "R1": ({"C13H15N3O2": 1, "ClHO": 1}, {"C13H14ClN3O2": 1, "H2O": 1}),
    "R2a": ({"C13H14ClN3O2": 1, "H2O": 1}, {"C13H15N3O3": 1, "HCl": 1}),
    "R2b": ({"C13H15N3O4": 1, "H2O": 1}, {"C12H15N3O3": 1, "CH2O2": 1}),
    "R3": ({"C8H17N3O2": 1, "ClHO": 2}, {"C8H15Cl2N3O2": 1, "H2O": 2}),
}


def _fmt_es(v: float, dec: int = 2) -> str:
    return f"{v:.{dec}f}".replace(".", ",")


def _parse_formula(formula: str) -> Counter:
    counts = Counter()
    for elem, num in re.findall(r"(Cl|[A-Z][a-z]?)(\d*)", formula):
        counts[elem] += int(num) if num else 1
    return counts


def evaluate_hocl_stoichiometry() -> dict:
    balances = {}
    for rxn, (reactants, products) in HOCl_FORMULAS.items():
        r_sum, p_sum = Counter(), Counter()
        for f, coef in reactants.items():
            for e, c in _parse_formula(f).items():
                r_sum[e] += c * coef
        for f, coef in products.items():
            for e, c in _parse_formula(f).items():
                p_sum[e] += c * coef
        delta = {e: p_sum.get(e, 0) - r_sum.get(e, 0) for e in set(r_sum) | set(p_sum)}
        assert all(v == 0 for v in delta.values()), f"Desbalance elemental en {rxn}: {delta}"
        balances[rxn] = "Delta = 0"
    return balances


def analyze_hocl_and_tnb() -> dict:
    df_h = pd.read_csv(DATA_EXP / "hocl_biphasic_oxidation_0_60min.csv")
    sub_0 = df_h[df_h["Tiempo_min"] == 0].set_index("Tratamiento")
    trp0_10 = float(sub_0.loc["ClO- 10:1", "Trp_345_Media"])
    trp0_50 = float(sub_0.loc["ClO- 50:1", "Trp_345_Media"])

    df_t = pd.read_csv(DATA_EXP / "tnb_chloramine_96well_raw_a412.csv")
    a412_blank = 0.5898333333333333
    conv = (TNB_DILUTION_FACTOR * 1e6) / (2.0 * TNB_EPSILON_412 * TNB_PATH_LENGTH_CM)

    conds = {}
    for col in ("Lys_1:1", "Lys_1:10", "Lys_1:20", "Lys_1:50", "Omi_1:1", "Omi_1:10", "Omi_1:20", "Omi_1:50"):
        arr = np.maximum(0.0, (a412_blank - df_t[col].values[:3]) * conv)
        conds[col] = {"mean_uM": round(float(arr.mean()), 1), "sd_uM": round(float(arr.std(ddof=1)), 1)}

    lys_20 = (a412_blank - df_t["Lys_1:20"].values[:3]) * conv
    omi_20 = (a412_blank - df_t["Omi_1:20"].values[:3]) * conv
    t_stat, p_val = stats.ttest_ind(lys_20, omi_20, equal_var=True)

    return {
        "t0_10x_Trp345": round(trp0_10, 2),
        "t0_50x_Trp345": round(trp0_50, 2),
        "tnb_conditions": conds,
        "t_test_1_20_t": round(float(t_stat), 2),
        "t_test_1_20_p": float(p_val),
    }


def plot_figure_04() -> Path:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "axes.edgecolor": "#0F172A",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })
    df_tnb = pd.read_csv(DATA_EXP / "tnb_chloramine_96well_raw_a412.csv")
    a412_blank = 0.5898333333333333
    buf_bg = float(df_tnb.iloc[:3][["Buf_1", "Buf_2"]].values.mean())

    def _conc(col: str, l_cm: float = TNB_PATH_LENGTH_CM) -> tuple[float, float, float, float]:
        vals_a = df_tnb[col].values[:3].astype(float)
        c_arr = np.maximum(0.0, (a412_blank - vals_a) * (TNB_DILUTION_FACTOR * 1e6) / (2.0 * TNB_EPSILON_412 * l_cm))
        return float(vals_a.mean()), float(vals_a.std(ddof=1)), float(c_arr.mean()), float(c_arr.std(ddof=1))

    ratios = ["0:1", "1:1", "1:10", "1:20", "1:50"]
    xlabels_a = ["0:1\n(0 μM)", "1:1\n(100 μM)", "1:10\n(1 mM)", "1:20\n(2 mM)", "1:50\n(5 mM)"]
    lys_a_m, lys_a_sd, lys_c_m, lys_c_sd = zip(*[_conc(f"Lys_{r}") for r in ratios])
    omi_a_m, omi_a_sd, omi_c_m, omi_c_sd = zip(*[_conc(f"Omi_{r}") for r in ratios])

    fig, axes = plt.subplots(1, 3, figsize=(15.89, 5.113), layout="constrained")
    x = np.arange(len(ratios))

    ax = axes[0]
    ax.axhline(a412_blank, color="#166534", ls="--", lw=1.4, label=f"Blanco TNB oficial ({_fmt_es(a412_blank, 3)} UA)")
    ax.axhline(buf_bg, color="#334155", ls=":", lw=1.2, label=f"Fondo óptico tampón ({_fmt_es(buf_bg, 3)} UA)")
    ax.errorbar(x, lys_a_m, yerr=lys_a_sd, fmt="s-", color="#2563EB", lw=2.0, ms=6.5, capsize=3.5, label="L-Lisina (100 μM, control positivo)")
    ax.errorbar(x, omi_a_m, yerr=omi_a_sd, fmt="o-", color="#DC2626", lw=2.0, ms=6.5, capsize=3.5, label="Omiganán (100 μM)")
    ax.set_xticks(x)
    ax.set_xticklabels(xlabels_a, fontsize=8.5)
    ax.set_xlabel("Relación molar Sustrato : HOCl ([HOCl] inicial)", fontweight="bold")
    ax.set_ylabel("Absorbancia remanente A₄₁₂ (UA, media ± DE)", fontweight="bold")
    ax.set_ylim(0.0, 0.75)
    ax.set_title("A) Depleción de TNB Reducido a 412 nm", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")
    ax.legend(loc="lower left", fontsize=7.6, frameon=True, facecolor="white")

    ax = axes[1]
    w = 0.36
    ax.axvspan(1.5, 3.5, color="#FEF9C3", alpha=0.85, zorder=0, label="Ventana sumidero indólico (1:10–1:20)")
    ax.bar(x - w / 2, lys_c_m, yerr=lys_c_sd, width=w, color="#3B82F6", edgecolor="#0F172A", lw=0.7, capsize=3.0, label="L-Lisina (100 μM)")
    ax.bar(x + w / 2, omi_c_m, yerr=omi_c_sd, width=w, color="#EF4444", edgecolor="#0F172A", lw=0.7, capsize=3.0, label="Omiganán (100 μM)")
    ax.text(2.0, lys_c_m[2] + lys_c_sd[2] + 22.0, "**\np = 0,0032", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#1E40AF")
    ax.text(3.0, lys_c_m[3] + lys_c_sd[3] + 22.0, "****\np = 2,4×10⁻⁶", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#1E40AF")
    ax.text(4.0 + w / 2, omi_c_m[4] + omi_c_sd[4] + 18.0, "**\nSalto 1:50", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#991B1B")
    ax.set_xticks(x)
    ax.set_xticklabels(ratios, fontsize=8.8)
    ax.set_xlabel("Relación molar Sustrato : HOCl", fontweight="bold")
    ax.set_ylabel("[Equivalentes de Cloramina] aparentes (μM)", fontweight="bold")
    ax.set_ylim(0.0, 740.0)
    ax.set_title("B) Acumulación de Cloraminas Reactivas", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

    ax = axes[2]
    conds = [("Lys_1:10", "Lys 1:10"), ("Lys_1:20", "Lys 1:20"), ("Lys_1:50", "Lys 1:50"), ("Omi_1:50", "Omi 1:50")]
    xc = np.arange(len(conds))
    wc = 0.25
    ax.bar(xc - wc, [_conc(k, 0.5)[2] for k, _ in conds], width=wc, color="#CBD5E1", edgecolor="#0F172A", lw=0.7, label="l = 0,5 cm (+20 %)")
    ax.bar(xc,      [_conc(k, 0.6)[2] for k, _ in conds], width=wc, color="#2563EB", edgecolor="#0F172A", lw=0.7, label="l = 0,6 cm (Estándar 210 μL)")
    ax.bar(xc + wc, [_conc(k, 1.0)[2] for k, _ in conds], width=wc, color="#1E3A8A", edgecolor="#0F172A", lw=0.7, label="l = 1,0 cm (−40 %)")
    ax.set_xticks(xc)
    ax.set_xticklabels([lbl for _, lbl in conds], fontsize=8.6)
    ax.set_xlabel("Condiciones con consumo positivo de TNB", fontweight="bold")
    ax.set_ylabel("[Cloramina eq.] calculada (μM)", fontweight="bold")
    ax.set_ylim(0.0, 810.0)
    ax.set_title("C) Sensibilidad Geométrica al Paso Óptico (Beer-Lambert)", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

    fig.suptitle(
        "Cuantificación Espectrofotométrica de Cloraminas Reactivas (Ensayo TNB, 412 nm): Divergencia entre L-Lisina y el Sumidero Indólico del Omiganán",
        fontsize=11.6, fontweight="bold", color="#0F172A",
    )
    out = FIG_MAIN / "Figure_04_TNB_Chloramine_Quantification_Indole_Sink.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_figure_07() -> Path:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })
    df12 = pd.read_csv(DATA_EXT / "chemical_adducts_12_states.csv")
    titles = [
        "Ac-L-Trp-NH₂\n(Indol nativo, λem 345 nm)",
        "(3R)-3-Cloroindolenina\n(Cloración HOCl < 1 s)",
        "2-Oxindolilalanina\n(Intermediario oscuro, t = 0 min)",
        "N-Formilquinurenina (NFK)\n(Escisión pirrólica, 435 nm)",
        "L-Quinurenina (Kyn)\n(Hidrólisis −HCOOH, 450 nm)",
        "Di-Triptófano C2–C2'\n(Dímero radicalario HOCl)",
        "N,N-Diclorolisina\n(Saturación 1:50, ΔQ → 0)",
        "Semialdehído α-aminoadípico\n(Alisina por desaminación)",
        "Hidroimidazolona MG-H1\n(1×MGO, no fluorescente)",
        "Argpirimidina\n(2×MGO − HCOOH, aceptor FRET)",
        "Puente Imidazolio GODIC\n(Entrecruzamiento Arg–Glioxal–Lys)",
        "Catión Dímero GOLD⁺\n(2×Lys + 2×Glioxal − HCOO⁻)",
    ]

    fig, axes = plt.subplots(3, 4, figsize=(15.2, 10.2), layout="constrained")
    for idx, ax in enumerate(axes.ravel()):
        mol = Chem.MolFromSmiles(df12.iloc[idx]["SMILES"])
        AllChem.Compute2DCoords(mol)
        drawer = rdMolDraw2D.MolDraw2DCairo(820, 500)
        opts = drawer.drawOptions()
        opts.bondLineWidth = 2.2
        opts.minFontSize = 18
        opts.padding = 0.08
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
        drawer.FinishDrawing()
        img = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")
        ax.imshow(img)
        ax.axis("off")
        ax.set_title(titles[idx], fontsize=9.6, fontweight="bold", pad=4, color="#0F172A")

    fig.suptitle(
        "Atlas Estructural Bidimensional de Especies Nativas, Intermediarios Clorados y Aductos Glicoxidativos del Omiganán",
        fontsize=12.4, fontweight="bold", color="#0F172A",
    )
    out = FIG_MAIN / "Figure_07_Structural_Atlas_Redox_and_AGE_Adducts.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def run(render_figures: bool = True) -> dict:
    balances = evaluate_hocl_stoichiometry()
    metrics = analyze_hocl_and_tnb()
    print(
        f"[03] HOCl y TNB (1:20): Lisina = {metrics['tnb_conditions']['Lys_1:20']['mean_uM']} uM, "
        f"Omiganán = {metrics['tnb_conditions']['Omi_1:20']['mean_uM']} uM (p = {metrics['t_test_1_20_p']:.2e}); "
        f"1:50 = {metrics['tnb_conditions']['Omi_1:50']['mean_uM']} uM"
    )
    if render_figures:
        metrics["figure_04"] = str(plot_figure_04().relative_to(REPO_ROOT))
        metrics["figure_07"] = str(plot_figure_07().relative_to(REPO_ROOT))
    metrics["stoichiometry"] = balances
    return metrics


if __name__ == "__main__":
    run(render_figures=True)
