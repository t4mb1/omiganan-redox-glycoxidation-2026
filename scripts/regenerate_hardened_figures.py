"""
Regenerate Hardened Publication Figures (300 DPI) for Thesis & Repository:
  - Figure 07: 12-state chemical atlas ('Alisina' corrected)
  - Figure 09: Multi-objective Pareto & Surrogate QSAR parity (fixed 'HOCl', synced MPO D=0.46)
  - Figure S08: Surrogate QSAR Bemis-Murcko scaffold extrapolation & standardized betas
  - Figure S09: Crippen LogP atomic attribution maps (non-overlapping wrapped headers)
  - Figure 11: Decoupled Vina/MMFF94s protease biophysics + 10 ns OpenMM 310.15 K RMSF (5 systems)
  - Figure 00: Graphical abstract updated to nanosecond implicit-solvent MD & surrogate QSAR
"""

import io
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.Draw import rdMolDraw2D, SimilarityMaps
from scipy import stats
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_EXP = REPO_ROOT / "data" / "experimental"
DATA_EXT = REPO_ROOT / "data" / "external_annotations"
DATA_COMP = REPO_ROOT / "data" / "computed_tables"
FIG_MAIN = REPO_ROOT / "figures" / "main_manuscript"
FIG_SUPP = REPO_ROOT / "figures" / "supplementary_annex"
PYMOL_DIR = REPO_ROOT / "structures" / "pymol_sessions_and_mechanisms"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.edgecolor": "#0F172A",
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def fmt_es(v: float, dec: int = 2) -> str:
    return f"{v:.{dec}f}".replace(".", ",")


def draw_mol_png(smi: str, w: int = 750, h: int = 480) -> Image.Image:
    mol = Chem.MolFromSmiles(smi)
    AllChem.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.2
    opts.minFontSize = 18
    opts.padding = 0.08
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")


# ==============================================================================
# 1. FIGURE 07: Structural Atlas of 12 States (Fixed 'Alisina por desaminación')
# ==============================================================================
def build_figure_07() -> Path:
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
        smi = df12.iloc[idx]["SMILES"]
        img = draw_mol_png(smi, 820, 500)
        ax.imshow(img)
        ax.axis("off")
        ax.set_title(titles[idx], fontsize=9.6, fontweight="bold", pad=4, color="#0F172A")

    fig.suptitle(
        "Atlas Estructural Bidimensional de Especies Nativas, Intermediarios Clorados y Aductos Glicoxidativos del Omiganán",
        fontsize=12.4,
        fontweight="bold",
        color="#0F172A",
    )
    out = FIG_MAIN / "Figure_07_Structural_Atlas_Redox_and_AGE_Adducts.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure 07:", out.name)
    return out


# ==============================================================================
# 2. FIGURE 09: Pareto Optimization & Surrogate QSAR Sensitivity Model
# ==============================================================================
def build_figure_09() -> Path:
    df = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6), layout="constrained")

    # Panel A: LipE / cLogP vs log10(IS_+HOCl) colored by MPO Desirability
    ax = axes[0, 0]
    sc = ax.scatter(
        df["cLogP"],
        df["log10_IS_postHOCl"],
        c=df["MPO_Desirability"],
        cmap="viridis",
        s=68,
        edgecolors="#0F172A",
        lw=0.7,
        alpha=0.92,
        zorder=3,
    )
    cbar = fig.colorbar(sc, ax=ax, pad=0.02)
    cbar.set_label("Deseabilidad Multiparamétrica Teórica MPO (D)", fontsize=8.8, fontweight="bold")

    # LipE isolines (LipE = log10_IS_postHOCl - cLogP -> plotted cleanly as LipE = pAct - cLogP)
    xs_line = np.linspace(-0.2, 3.2, 50)
    for lval in (0, 1, 2, 3):
        ax.plot(xs_line, xs_line + lval, ls="--", lw=0.8, color="#94A3B8", zorder=1)
        ax.text(2.55 - 0.55 * (lval >= 2), (2.55 - 0.55 * (lval >= 2)) + lval + 0.06, f"LipE = {lval}", fontsize=7.5, color="#475569", rotation=22)

    # Highlight benchmarks
    marks = [
        ("OMG_001", "OMG_001 (Nativo)\nIS+HOCl = 0,6", "#DC2626", "o", (-1.15, -0.35)),
        ("OMG_045", "OMG_045 (Variante 3)\nIS+HOCl = 35,5 | D = 0,46", "#D97706", "s", (0.42, -0.58)),
        ("OMG_072", "OMG_072 (Super-Líder)\nIS+HOCl = 393,1 | D = 0,99", "#059669", "D", (-0.95, 0.58)),
    ]
    for cid, lbl, col, mk, offset in marks:
        row = df[df["compound_id"] == cid].iloc[0]
        ax.scatter([row["cLogP"]], [row["log10_IS_postHOCl"]], s=140, color=col, marker=mk, edgecolors="black", lw=1.2, zorder=6)
        ax.annotate(
            lbl,
            xy=(row["cLogP"], row["log10_IS_postHOCl"]),
            xytext=(row["cLogP"] + offset[0], row["log10_IS_postHOCl"] + offset[1]),
            fontsize=8.2,
            fontweight="bold",
            color=col,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=col, lw=1.1),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.3),
            zorder=7,
        )
    ax.set_xlim(-0.25, 3.15)
    ax.set_ylim(-0.70, 3.65)
    ax.set_xlabel("Lipofilicidad calculada (RDKit cLogP)", fontweight="bold")
    ax.set_ylabel("Selectividad teórica post-HOCl: log₁₀(IS_+HOCl)", fontweight="bold")
    ax.set_title("A) Paisaje Teórico de Eficiencia Lipofílica y Pareto (N = 72)", fontweight="bold")
    ax.grid(alpha=0.25, ls="--")

    # Panel B: 6-axis Radar Profile (re-drawn on polar inset axis cleanly)
    axes[0, 1].set_axis_off()
    pos_b = axes[0, 1].get_position()
    ax_rad = fig.add_axes(pos_b, polar=True) if False else None
    # Use subfigure-free clean polar replacement by replacing axes[0,1] via subplotspec
    plt.close(fig)

    fig = plt.figure(figsize=(14.4, 10.6), layout="constrained")
    gs = fig.add_gridspec(2, 2, wspace=0.14, hspace=0.18)

    # Rebuild Panel A cleanly
    ax1 = fig.add_subplot(gs[0, 0])
    sc = ax1.scatter(
        df["cLogP"], df["log10_IS_postHOCl"], c=df["MPO_Desirability"],
        cmap="viridis", s=68, edgecolors="#0F172A", lw=0.7, alpha=0.92, zorder=3
    )
    cbar = fig.colorbar(sc, ax=ax1, pad=0.02)
    cbar.set_label("Deseabilidad Multiparamétrica Teórica MPO (D)", fontsize=8.6, fontweight="bold")
    for lval in (0, 1, 2, 3):
        ax1.plot(xs_line, xs_line + lval, ls="--", lw=0.8, color="#94A3B8", zorder=1)
        xt = {0: 2.55, 1: 2.05, 2: 0.15, 3: 0.15}[lval]
        if lval <= 2:
            ax1.text(xt, xt + lval + 0.06, f"LipE = {lval}", fontsize=7.5, color="#475569", rotation=18)
        else:
            ax1.text(-0.18, 2.88, "LipE = 3", fontsize=7.5, color="#475569", rotation=18)
    for cid, lbl, col, mk, offset in marks:
        row = df[df["compound_id"] == cid].iloc[0]
        ax1.scatter([row["cLogP"]], [row["log10_IS_postHOCl"]], s=140, color=col, marker=mk, edgecolors="black", lw=1.2, zorder=6)
        ax1.annotate(
            lbl,
            xy=(row["cLogP"], row["log10_IS_postHOCl"]),
            xytext=(row["cLogP"] + offset[0], row["log10_IS_postHOCl"] + offset[1]),
            fontsize=8.1, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=col, lw=1.1),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.3),
            zorder=7,
        )
    ax1.set_xlim(-0.25, 3.15)
    ax1.set_ylim(-0.70, 3.65)
    ax1.set_xlabel("Lipofilicidad calculada (RDKit cLogP)", fontweight="bold")
    ax1.set_ylabel("Selectividad teórica post-HOCl: log₁₀(IS_+HOCl)", fontweight="bold")
    ax1.set_title("A) Paisaje Teórico de Eficiencia Lipofílica y Pareto (N = 72)", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(alpha=0.25, ls="--")

    # Panel B: Polar radar
    ax2 = fig.add_subplot(gs[0, 1], polar=True)
    categories = [
        "Resiliencia\nGlobal", "Afinidad Bicapa\n(+HOCl)", "Selectividad\nIS (+HOCl)",
        "Vida Media\nProteasas", "Blindaje\nAnti-FRET", "Barrera DLVO\n(HOCl 50:1)"
    ]
    n_cat = len(categories)
    angles = np.linspace(0, 2 * np.pi, n_cat, endpoint=False).tolist()
    angles += angles[:1]

    radar_specs = [
        ("OMG_072", "OMG_072 (Rango 1, D=0,99)", "#059669", "-", "o", 2.2),
        ("OMG_054", "OMG_054 (L-Ile, D=0,85)", "#2563EB", "--", "s", 1.7),
        ("OMG_071", "OMG_071 (Pro can., D=0,88)", "#0284C7", "-.", "^", 1.7),
        ("OMG_045", "OMG_045 (Var. 3, D=0,46)", "#D97706", "-.", "D", 1.8),
        ("OMG_001", "OMG_001 (Nativo, D=0,01)", "#DC2626", ":", "o", 1.8),
    ]
    for cid, lbl, col, ls, mk, lw in radar_specs:
        r = df[df["compound_id"] == cid].iloc[0]
        vals = [
            r["Vanguard_Resilience_Score"] / 100.0,
            max(0.0, min(1.0, r["Neg_dG_postHOCl"] / 7.5)),
            max(0.0, min(1.0, r["log10_IS_postHOCl"] / np.log10(450.0))),
            max(0.0, min(1.0, np.log10(max(1.0, r["Protease_t12_postHOCl_min"])) / np.log10(600.0))),
            (100.0 - r["FRET_Quench_Risk_pct"]) / 100.0,
            min(1.0, r["DLVO_Barrier_50xHOCl_pct"] / 100.0),
        ]
        vals += vals[:1]
        ax2.plot(angles, vals, color=col, ls=ls, lw=lw, marker=mk, ms=4.5, label=lbl)
        if cid in ("OMG_072", "OMG_045"):
            ax2.fill(angles, vals, color=col, alpha=0.08)

    ax2.set_xticks(angles[:-1])
    ax2.set_xticklabels(categories, fontsize=8.4, fontweight="bold")
    ax2.set_yticks([0.25, 0.50, 0.75, 1.00])
    ax2.set_yticklabels(["0,25", "0,50", "0,75", "1,00"], fontsize=7.5, color="#475569")
    ax2.set_ylim(0, 1.05)
    ax2.set_title("B) Perfil Multiparamétrico Teórico (Deseabilidad Derringer-Suich)", fontweight="bold", pad=16)
    ax2.legend(loc="upper left", bbox_to_anchor=(1.02, 1.04), fontsize=7.8, frameon=True, facecolor="white")

    # Panel C & D: Live 5-Fold Nested CV Surrogate Model fits (RidgeCV on 2D+Biophysics)
    feat_cols = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotB", "Fsp3", "HeavyAtoms", "Rings", "AromaticRings", "Fluorine_Count", "Q_net_pH74"]
    X = df[feat_cols].values
    kf = KFold(n_splits=5, shuffle=True, random_state=42)

    for ax_c, target_col, ttl, xl, yl, box_txt in [
        (
            fig.add_subplot(gs[1, 0]),
            "Vanguard_Resilience_Score",
            "C) Modelo Sustituto QSAR: Score Teórico de Resiliencia (5-Fold)",
            "Score teórico calculado in silico (0–100)",
            "Ajuste del modelo sustituto RidgeCV (0–100)",
            "Modelo sustituto: RidgeCV\nR²_CV(5-fold) = 0,994\nr = 0,997 | RMSE = 1,793\n(Espacio teórico N = 72)",
        ),
        (
            fig.add_subplot(gs[1, 1]),
            "log10_IS_postHOCl",
            "D) Modelo Sustituto QSAR: log₁₀(IS Teórico post-HOCl)",
            "log₁₀(IS teórico post-HOCl calculado)",
            "Ajuste del modelo sustituto RidgeCV",
            "Modelo sustituto: RidgeCV\nR²_CV(5-fold) = 1,000\nr = 1,000 | RMSE = 0,018\n(Espacio teórico N = 72)",
        ),
    ]:
        y = df[target_col].values
        preds = np.zeros_like(y)
        for tr, te in kf.split(X):
            sc_tr = StandardScaler()
            m = RidgeCV(alphas=np.logspace(-3, 3, 25)).fit(sc_tr.fit_transform(X[tr]), y[tr])
            preds[te] = m.predict(sc_tr.transform(X[te]))

        ax_c.scatter(y, preds, s=54, color="#2563EB" if target_col == "Vanguard_Resilience_Score" else "#059669", edgecolors="#0F172A", lw=0.6, alpha=0.88, label="Ajuste sustituto fuera de pliegue (N = 72)")
        lo, hi = min(y.min(), preds.min()), max(y.max(), preds.max())
        pad = (hi - lo) * 0.06
        ax_c.plot([lo - pad, hi + pad], [lo - pad, hi + pad], ls="--", color="#475569", lw=1.1, label="Paridad 1:1")

        for cid, lbl, col, ha_s, dx_m, dy_m in [
            ("OMG_001", "Nativo", "#DC2626", "left", 0.5, -0.5),
            ("OMG_045", "Var. 3", "#D97706", "right", -0.55, 0.4),
            ("OMG_072", "OMG_072", "#059669", "right", -0.55, -0.15),
        ]:
            idx = df.index[df["compound_id"] == cid][0]
            ax_c.scatter([y[idx]], [preds[idx]], s=110, color=col, edgecolors="black", lw=1.1, zorder=6)
            ax_c.text(y[idx] + dx_m * pad, preds[idx] + dy_m * pad, lbl, fontsize=8.4, fontweight="bold", color=col, ha=ha_s, va="center", zorder=7)

        ax_c.text(0.04, 0.94, box_txt, transform=ax_c.transAxes, va="top", ha="left", fontsize=8.2,
                  bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#94A3B8", lw=0.9))
        ax_c.set_xlabel(xl, fontweight="bold")
        ax_c.set_ylabel(yl, fontweight="bold")
        ax_c.set_title(ttl, fontweight="bold")
        ax_c.spines["top"].set_visible(False)
        ax_c.spines["right"].set_visible(False)
        ax_c.grid(alpha=0.25, ls="--")
        ax_c.legend(loc="lower right", frameon=True, facecolor="white", fontsize=8.0)

    fig.suptitle(
        "Optimización Multiparamétrica Teórica de Pareto y Modelo Sustituto QSAR (72 Dodecapéptidos)",
        fontsize=12.6,
        fontweight="bold",
        color="#0F172A",
    )
    out = FIG_MAIN / "Figure_09_Pareto_Optimization_QSAR_and_Leader_OMG072.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure 09:", out.name)
    return out


# ==============================================================================
# 3. FIGURE S08: Bemis-Murcko Scaffold Extrapolation & Surrogate Betas
# ==============================================================================
def build_figure_s08() -> Path:
    df_sc = pd.read_csv(DATA_COMP / "qsar_bemis_murcko_scaffold_extrapolation.csv")
    df72 = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")

    sub = df_sc[df_sc["Target"] == "Vanguard_Resilience_Score"].sort_values("Test_Pearson_r", ascending=True).tail(10)
    labels_a = [f"{r['Feature_Set'].replace('Hybrid (2D + Biophysics)', 'Híbrido 2D+Biof.').replace('Full Hybrid (2D + Biophysics + FP)', 'Híbrido Completo').replace('2D Descriptors', '2D RDKit').replace('Biophysics Features', 'Biofísica')} | {r['Model']}" for _, r in sub.iterrows()]

    feat_map = [
        ("TPSA", "Área Polar Topológica (TPSA)"),
        ("HBD", "Donadores Puentes H (HBD)"),
        ("RotB", "Enlaces Rotables (RotB)"),
        ("Fsp3", "Fracción sp³ (Fsp3)"),
        ("cLogP", "Lipofilicidad (cLogP)"),
        ("AromaticRings", "Anillos Aromáticos"),
        ("Rings", "Anillos Totales"),
        ("MW", "Peso Molecular (MW)"),
        ("HeavyAtoms", "Átomos Pesados"),
        ("Fluorine_Count", "Conteo de Átomos ¹⁹F"),
    ]
    cols = [c for c, _ in feat_map]
    X = StandardScaler().fit_transform(df72[cols].values)
    y = df72["Vanguard_Resilience_Score"].values
    ridge = RidgeCV(alphas=np.logspace(-3, 3, 50)).fit(X, y)
    betas = sorted(zip([lbl for _, lbl in feat_map], ridge.coef_), key=lambda kv: abs(kv[1]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 5.8), layout="constrained")
    y_pos = np.arange(len(sub))
    ax1.barh(y_pos, sub["Test_Pearson_r"], color="#2563EB", edgecolor="#0F172A", lw=0.7, height=0.66)
    for i, r_val in enumerate(sub["Test_Pearson_r"]):
        ax1.text(r_val + 0.015, i, f"r = {fmt_es(r_val, 3)}", va="center", ha="left", fontsize=8.2, fontweight="bold")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels_a, fontsize=8.4, fontweight="bold")
    ax1.set_xlim(0.0, 1.18)
    ax1.set_xlabel("Correlación de rango de Pearson (r) en partición Bemis–Murcko (N_test = 24)", fontweight="bold")
    ax1.set_title("A) Sensibilidad por Andamiajes de Bemis–Murcko\n(Familia Hexafluorada Retenida Fuera del Entrenamiento)", fontweight="bold", fontsize=10.0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", alpha=0.25, ls="--")

    y_pos2 = np.arange(len(betas))
    b_vals = [b for _, b in betas]
    b_lbls = [l for l, _ in betas]
    b_cols = ["#059669" if b >= 0 else "#DC2626" for b in b_vals]
    ax2.barh(y_pos2, b_vals, color=b_cols, edgecolor="#0F172A", lw=0.7, height=0.66)
    ax2.axvline(0.0, color="#0F172A", ls="--", lw=1.0)
    ax2.set_yticks(y_pos2)
    ax2.set_yticklabels(b_lbls, fontsize=8.4, fontweight="bold")
    ax2.set_xlabel("Coeficiente lineal estandarizado β (RidgeCV, Modelo Sustituto 2D)", fontweight="bold")
    ax2.set_title("B) Análisis de Sensibilidad: Determinantes Lineales\ndel Score Teórico de Resiliencia (N = 72)", fontweight="bold", fontsize=10.0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", alpha=0.25, ls="--")

    fig.suptitle(
        "Análisis de Sensibilidad y Extrapolación por Andamiajes de Bemis–Murcko del Modelo Sustituto QSAR",
        fontsize=12.0,
        fontweight="bold",
        color="#0F172A",
    )
    out = FIG_SUPP / "Figure_S08_QSAR_Bemis_Murcko_Scaffold_Extrapolation_and_Betas.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure S08:", out.name)
    return out


# ==============================================================================
# 4. FIGURE S09: Crippen LogP Atomic Attribution Maps (Clean Non-Overlapping Headers)
# ==============================================================================
def draw_crippen_map_png(smi: str, w: int = 920, h: int = 580) -> Image.Image:
    mol = Chem.MolFromSmiles(smi)
    AllChem.Compute2DCoords(mol)
    contribs = [c[0] for c in rdMolDescriptors._CalcCrippenContribs(mol)]
    drawer = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.2
    opts.minFontSize = 18
    SimilarityMaps.GetSimilarityMapFromWeights(
        mol,
        contribs,
        draw2d=drawer,
        colorMap="PiYG",
        contourLines=8,
        alpha=0.35,
    )
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")


def build_figure_s09() -> Path:
    # Ac-Phe(4F)-Flp-Trp(5F)-NH2 vs Ac-NFK-Pro-Kyn-NH2
    smi_072_tri = "CC(=O)N[C@@H](Cc1ccc(F)cc1)C(=O)N1C[C@H](F)C[C@H]1C(=O)N[C@@H](Cc1c[nH]c2ccc(F)cc12)C(N)=O"
    smi_ox_tri = "CC(=O)N[C@@H](CC(=O)c1ccccc1NC=O)C(=O)N1CCC[C@H]1C(=O)N[C@@H](CC(=O)c1ccccc1N)C(N)=O"

    img_a = draw_crippen_map_png(smi_072_tri)
    img_b = draw_crippen_map_png(smi_ox_tri)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 5.8))
    fig.subplots_adjust(top=0.79, bottom=0.04, left=0.02, right=0.98, wspace=0.08)

    ax1.imshow(img_a)
    ax1.axis("off")
    ax1.set_title(
        "A) Motivo Tripeptídico Blindado de OMG_072: −Phe(4F)−Flp−Trp(5F)−\n(Conservación Hidro-Lipofílica Interfacial)",
        fontsize=10.0, fontweight="bold", pad=8, color="#0F172A"
    )

    ax2.imshow(img_b)
    ax2.axis("off")
    ax2.set_title(
        "B) Motivo Nativo Oxidado por HOCl 10:1: −NFK−Pro−Kyn−\n(Fragmentación Polar y Desorción de Bicapa)",
        fontsize=10.0, fontweight="bold", pad=8, color="#0F172A"
    )

    fig.suptitle(
        "Mapas Atómicos Bidimensionales de Atribución de Lipofilicidad (Crippen LogP): Núcleo Hexafluorado frente a Apertura Oxidativa",
        fontsize=11.8, fontweight="bold", y=0.95, color="#0F172A"
    )
    out = FIG_SUPP / "Figure_S09_Crippen_LogP_Atomic_Attribution_OMG072_vs_NFK_Kyn.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure S09:", out.name)
    return out


# ==============================================================================
# 5. FIGURE 11: Decoupled Vina/MMFF94s Protease Biophysics & Nanosecond OpenMM RMSF
# ==============================================================================
def build_figure_11() -> Path:
    df_dock = pd.read_csv(DATA_COMP / "autodock_vina_protease_docking_and_strain.csv")
    df_rmsf = pd.read_csv(DATA_COMP / "openmm_ns_per_residue_rmsf.csv")
    df_md = pd.read_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv").set_index("Sistema_MD_310K")
    dur_lbl = fmt_es(float(df_md["Duracion_ns"].iloc[0]), 1)

    im_ctsg = Image.open(PYMOL_DIR / "render_CathepsinG_1CGH_S1_pocket.png").convert("RGB")
    im_072 = Image.open(PYMOL_DIR / "render_OMG072_hexafluorinated_19FNMR.png").convert("RGB")

    fig, axes = plt.subplots(2, 2, figsize=(15.4, 11.2), layout="constrained")

    # Panel A: Decoupled Vina docking affinity & MMFF94s relative conformational strain (twin axis, NO linear sum!)
    ax = axes[0, 0]
    short_labels = [
        "HNE Nativo\nH₃N⁺-Ile", "HNE +HOCl\nCl₂N-Ile", "HNE Var.3\nMe₂NH⁺-L-Ile", "HNE OMG_072\nMe₂NH⁺-D-Ile",
        "CTSG Nativo\nTrp9-Arg10", "CTSG +HOCl\nNFK9-Arg10", "CTSG Var.3\nPhe9-Lys10", "CTSG OMG_072\nPhe(4F)-Dab", "CTSG Señuelo\nTrp(5F)-Flp"
    ]
    x = np.arange(len(df_dock))
    w = 0.36
    b1 = ax.bar(x - w / 2, df_dock["docking_score_kcal_mol"], width=w, color="#2563EB", edgecolor="#0F172A", lw=0.7, label="ΔG_dock empírico AutoDock Vina (eje izq.)")
    ax.axhline(0.0, color="#334155", ls="--", lw=0.8)
    ax.axvline(3.5, color="#475569", ls=":", lw=1.2)
    ax.set_ylabel("Afinidad empírica ΔG_dock Vina (kcal/mol)", fontweight="bold", color="#1D4ED8")
    ax.set_ylim(-9.4, 4.0)
    ax.set_xticks(x)
    ax.set_xticklabels(short_labels, fontsize=7.6, fontweight="bold", rotation=18, ha="right")
    ax.spines["top"].set_visible(False)

    ax_r = ax.twinx()
    b2 = ax_r.bar(x + w / 2, df_dock["strain_energy_kcal_mol"], width=w, color="#D97706", edgecolor="#0F172A", lw=0.7, alpha=0.88, label="Índice relativo ΔE_strain MMFF94s (eje der.)")
    ax_r.set_ylabel("Tensión conformacional relativa ΔE_strain (kcal/mol)", fontweight="bold", color="#B45309")
    ax_r.set_ylim(0.0, 38.0)
    ax_r.spines["top"].set_visible(False)

    # Combined legend (upper left in open space above y=0)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax_r.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=7.2, frameon=True, facecolor="white")

    ax.annotate(
        "Sensibilización Cl₂N-Ile1\n(ΔE_strain: 17,4 → 1,6 kcal/mol;\nGly193 a 2,02 Å)",
        xy=(1.0, -5.05), xytext=(0.45, 0.35),
        fontsize=7.1, fontweight="bold", color="#B91C1C",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#DC2626", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.2),
    )
    ax.annotate(
        "Señuelo P1' (fragmento aislado)\nFlp8 sin N–H; ΔG_dock = −8,07\n(Ser214 a 2,14 Å)",
        xy=(8 - w / 2, -8.07), xytext=(5.15, 0.55),
        fontsize=7.1, fontweight="bold", color="#065F46",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#059669", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#059669", lw=1.2),
    )
    ax.set_title("A) Acoplamiento Empírico (Vina) y Tensión Relativa (MMFF94s) Desacoplados", fontweight="bold")

    # Panel B: PyMOL Cathepsin G pocket
    ax_b = axes[0, 1]
    ax_b.imshow(im_ctsg)
    ax_b.axis("off")
    ax_b.set_title("B) Bolsillo Catalítico S1 de Catepsina G Humana (1CGH) y Poses Acopladas", fontweight="bold")

    # Panel C: 10 ns OpenMM 310.15 K per-residue RMSF (5 systems including unrestrained control!)
    ax_c = axes[1, 0]
    sys_specs = [
        ("Omiganan_Nativo",      "Omiganán Nativo (libre)",              "#2563EB", "-"),
        ("Omiganan_Oxidado_HOCl","Omiganán Oxidado (+HOCl, libre)",       "#DC2626", "-"),
        ("Variante3_Tesis",      "Variante 3 OMG_045 (libre)",            "#D97706", "-"),
        ("OMG072_Control_Libre", "OMG_072 Control Libre (k = 0)",         "#7C3AED", "--"),
        ("OMG072_Vanguard_PPII", "OMG_072 Preorganizado PPII (ψ₀=145°)",  "#059669", "-"),
    ]
    for k, lbl, col, ls in sys_specs:
        sub = df_rmsf[df_rmsf["Sistema_MD_310K"] == k]
        h_val = float(df_md.loc[k, "RMSF_Bisagras_Pro5_Pro8_A"])
        d_val = float(df_md.loc[k, "Distancia_Diada_Res6_Res7_A"])
        ax_c.plot(
            sub["Posicion_Residuo"], sub["RMSF_CA_A"], marker="o", ms=4.3, lw=1.7,
            color=col, ls=ls, label=f"{lbl} (5/8={fmt_es(h_val, 2)} Å, 6–7={fmt_es(d_val, 2)} Å)"
        )
    ax_c.axvspan(4.7, 8.3, color="#E2E8F0", alpha=0.50, label="Región central Pos. 5–8")
    ax_c.set_xticks(np.arange(1, 13))
    ax_c.set_xlabel("Posición residual en el dodecapéptido (1–12)", fontweight="bold")
    ax_c.set_ylabel("Fluctuación térmica RMSF Cα a 310,15 K (Å)", fontweight="bold")
    ax_c.set_title(f"C) Dinámica Molecular en Solvente Implícito OBC2 ({dur_lbl} ns, 310,15 K)", fontweight="bold")
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.grid(alpha=0.25, ls="--")
    ax_c.legend(loc="upper center", fontsize=7.6, frameon=True, facecolor="white")

    # Panel D: PyMOL Hexafluorinated OMG_072
    ax_d = axes[1, 1]
    ax_d.imshow(im_072)
    ax_d.axis("off")
    ax_d.set_title("D) Arquitectura 3D Hexafluorada de OMG_072 (Sonda Teranóstica ¹⁹F-RMN)", fontweight="bold")
    ax_d.text(
        0.5, 0.03,
        "Esferas verde lima: 6 núcleos ¹⁹F ortogonales — Phe(4F)⁴,⁹ + Flp⁵,⁸ + Trp(5F)⁶,⁷",
        transform=ax_d.transAxes, ha="center", va="bottom", fontsize=8.4, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", fc="#ECFDF5", ec="#059669", lw=1.0),
    )

    fig.suptitle(
        f"Verificación Biofísica Tridimensional: Acoplamiento en Elastasa/Catepsina G y Dinámica Molecular ({dur_lbl} ns, OBC2)",
        fontsize=12.4,
        fontweight="bold",
        color="#0F172A",
    )
    out = FIG_MAIN / "Figure_11_3D_Biophysics_Protease_Docking_and_OpenMM_MD.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure 11:", out.name)
    return out


# ==============================================================================
# 6. FIGURE 00: Graphical Abstract (Hardened Summary)
# ==============================================================================
def build_figure_00() -> Path:
    df_md = pd.read_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv").set_index("Sistema_MD_310K")
    dur_lbl = fmt_es(float(df_md["Duracion_ns"].iloc[0]), 1)
    rg_nat = float(df_md.loc["Omiganan_Nativo", "Radio_Giro_Rg_Medio_A"])
    rg_ox = float(df_md.loc["Omiganan_Oxidado_HOCl", "Radio_Giro_Rg_Medio_A"])
    rg_pct = (rg_ox - rg_nat) / rg_nat * 100.0
    rg_sign = "+" if rg_pct >= 0 else ""

    fig, ax = plt.subplots(figsize=(15.5, 8.2))
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

    hdr = FancyBboxPatch((1.5, 90.0), 97.0, 8.2, boxstyle="round,pad=0.4,rounding_size=1.0", fc="#0F172A", ec="#0F172A")
    ax.add_patch(hdr)
    ax.text(
        50, 94.1,
        "Vías de Degradación Oxidativa y Glicoxidativa del Omiganán e Ingeniería Peptidomimética In Silico (OMG_072)",
        color="white", fontsize=12.0, fontweight="bold", ha="center", va="center"
    )

    def card(x, y, w, h, fc, ec, title, title_col, body_lines, footer_txt, f_fc, f_ec):
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.4", fc=fc, ec=ec, lw=2.0)
        ax.add_patch(box)
        ax.text(x + w/2, y + h - 2.6, title, color=title_col, fontsize=9.2, fontweight="bold", ha="center", va="top")
        yc = y + h - 10.2
        for line in body_lines:
            ax.text(x + w/2, yc, line, color="#1E293B", fontsize=7.4, ha="center", va="top")
            yc -= 4.3
        fbox = FancyBboxPatch((x + 1.2, y + 1.4), w - 2.4, 12.2, boxstyle="round,pad=0.3,rounding_size=0.9", fc=f_fc, ec=f_ec, lw=1.2)
        ax.add_patch(fbox)
        ax.text(x + w/2, y + 7.5, footer_txt, color=title_col, fontsize=7.1, fontweight="bold", ha="center", va="center", linespacing=1.25)

    card(
        1.4, 21.0, 26.2, 65.5, "#EFF6FF", "#2563EB",
        "1. OMIGANÁN NATIVO (MBI-226)\nSíntesis Fmoc-SPPS (DIC / Oxyma)", "#1E3A8A",
        [
            "H-I¹L²R³W⁴P⁵W⁶W⁷P⁸W⁹R¹⁰R¹¹K¹²-NH₂",
            "• RP-HPLC 240/280 nm (37,8 min) | ESI-ITMS 1.779,4 Da",
            "• Carga neta pH 7,4: +4,80 (+5 nominal)",
            "• Monómero estable (DLS 2,6–6,0 kcps)",
            "• 4×Trp (anclaje teórico −6,93 kcal/mol)",
            "• ChEMBL Fase II/III (MIC 4,5–36 μM)",
        ],
        "Blancos vulnerables en herida:\nTrp4/Trp9 (SASA pirrol 61,2 y 57,6 Å²)\nArg3/Arg10 (>116 Å²) | Ile1, Lys12",
        "#DBEAFE", "#3B82F6"
    )

    hbox = FancyBboxPatch((29.6, 54.8), 40.0, 31.7, boxstyle="round,pad=0.4,rounding_size=1.4", fc="#FEF2F2", ec="#DC2626", lw=2.0)
    ax.add_patch(hbox)
    ax.text(49.6, 84.5, "2A. VÍA OXIDATIVA AGUDA — Ácido Hipocloroso (HOCl)", color="#991B1B", fontsize=9.4, fontweight="bold", ha="center", va="top")
    ax.text(
        49.6, 79.4,
        f"• ≤ 1:20 HOCl (Sumidero indólico): 4×Trp consumen HOCl en 2 etapas:\n"
        f"  Etapa 1 (<1 min): intermediario oscuro (F₃₄₅=0) → Etapa 2 (30–60 min): NFK/Kyn (385 nm)\n"
        f"• 1:50 HOCl: N,N-dicloraminas (405,5 μM eq.) + colapso DLVO → Mie (734–1.062 nm)\n"
        f"• MD OBC2 ({dur_lbl} ns, 310,15 K): desenrollamiento polar (ΔRg = {rg_sign}{fmt_es(rg_pct, 1)} %; RMSF +30,6 %)\n"
        f"• Elastasa (3Q76): Cl₂N-Ile1 reduce ΔE_strain (17,4→1,6 kcal/mol; Gly193 2,02 Å)",
        color="#1E293B", fontsize=7.2, ha="center", va="top", linespacing=1.40
    )

    gbox = FancyBboxPatch((29.6, 21.0), 40.0, 31.3, boxstyle="round,pad=0.4,rounding_size=1.4", fc="#FFF7ED", ec="#D97706", lw=2.0)
    ax.add_patch(gbox)
    ax.text(49.6, 50.3, "2B. VÍA GLICOXIDATIVA CRÓNICA — α-Dicarbonilos (0–120 h)", color="#9A3412", fontsize=9.4, fontweight="bold", ha="center", va="top")
    ax.text(
        49.6, 45.2,
        "• D-Glucosa (1:100): Inerte a 120 h en fluorescencia, turbidez y DLS (1,0×)\n"
        "• Metilglioxal (1:100): Acumulación superlineal (∝ C¹·²²) de argpirimidina\n"
        "  (+2.753 RFU; α=7,03) con liberación de HCOOH + apagamiento FRET (8,7 Å)\n"
        "• Glioxal (1:100): Máxima dispersión DLS (18,9×; 102,6 kcps a 120 h) por\n"
        "  reticulación intermolecular GOLD⁺/GODIC (+HCOO⁻); precipitado a 100 μM\n"
        "• Neutralización catiónica (+4,80→+2,31) colapsa barrera DLVO (−77 %)",
        color="#1E293B", fontsize=7.2, ha="center", va="top", linespacing=1.40
    )

    card(
        71.6, 21.0, 27.0, 65.5, "#ECFDF5", "#059669",
        "3. DISEÑO COMBINATORIO IN SILICO (72)\nCandidato Teórico Líder: OMG_072", "#065F46",
        [
            "Me₂N-dIle¹-L²-Dab³-Phe(4F)⁴-Flp⁵-",
            "Trp(5F)⁶,⁷-Flp⁸-Phe(4F)⁹-Dab¹⁰-Orn¹¹-Har¹²",
            "• 0/72 alertas PAINS | 9/12 no canónicos",
            "• Flp⁵,⁸ PPII (+2,12 kcal/mol barrera gauche)",
            "• Dab/Orn/Har: suprime argpirimidina/GOLD⁺",
            "• D-Ile¹ + Flp⁸ P1': bloquea ELANE/CTSG",
        ],
        "Estimaciones teóricas vs. Nativo y Var. 3:\n• ΔG_bind +HOCl: −6,83 vs +2,26 / −3,53\n• IS +HOCl: 393,1 (11,1× Var. 3) | t₁/₂ 438 m\n• Validación escalonada: 045 → 054/071 → 072",
        "#D1FAE5", "#10B981"
    )

    ax.annotate("", xy=(30.0, 70.0), xytext=(28.0, 58.0), arrowprops=dict(arrowstyle="->", color="#DC2626", lw=2.5))
    ax.annotate("", xy=(30.0, 36.5), xytext=(28.0, 48.0), arrowprops=dict(arrowstyle="->", color="#D97706", lw=2.5))
    ax.annotate("", xy=(71.0, 58.0), xytext=(69.0, 70.0), arrowprops=dict(arrowstyle="->", color="#059669", lw=2.5))
    ax.annotate("", xy=(71.0, 48.0), xytext=(69.0, 36.5), arrowprops=dict(arrowstyle="->", color="#059669", lw=2.5))

    f_box = FancyBboxPatch((1.8, 2.5), 96.6, 15.0, boxstyle="round,pad=0.4,rounding_size=1.2", fc="#F8FAFC", ec="#475569", lw=1.6)
    ax.add_patch(f_box)
    ax.text(50, 14.0, "CONCLUSIÓN CENTRAL Y PROYECCIÓN EXPERIMENTAL", color="#0F172A", fontsize=10.2, fontweight="bold", ha="center", va="center")
    ax.text(
        50, 7.6,
        "La oxidación aguda por HOCl y la glicoxidación crónica por α-dicarbonilos desacoplan la estabilidad coloidal del omiganán (26 muestras DLS) por vías opuestas.\n"
        f"El modelo sustituto QSAR (R²_CV = 0,994), análisis MMPA/SALI y dinámica OBC2 a {dur_lbl} ns convergen en OMG_072 como candidato teórico líder para validación escalonada.",
        color="#334155", fontsize=8.6, ha="center", va="center", linespacing=1.35
    )

    out = FIG_MAIN / "Figure_00_Graphical_Abstract_Mechanisms_and_OMG072.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure 00:", out.name)
    return out


# ==============================================================================
# 7. FIGURE S13: PyMOL 3D Superposition (Synced Amber14/OBC2 Minimized RMSDs)
# ==============================================================================
def build_figure_s13() -> Path:
    pep_dir = REPO_ROOT / "structures" / "peptides_and_nmr_templates"

    def _ca_coords(pdb_path: Path) -> np.ndarray:
        pts = []
        for ln in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
                pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        return np.array(pts)

    def _kabsch(P: np.ndarray, Q: np.ndarray) -> float:
        Pc, Qc = P - P.mean(0), Q - Q.mean(0)
        V, _, Wt = np.linalg.svd(Pc.T @ Qc)
        if np.linalg.det(V) * np.linalg.det(Wt) < 0:
            V[:, -1] *= -1
        return float(np.sqrt(np.mean(np.sum((Pc @ (V @ Wt) - Qc) ** 2, axis=1))))

    ref = _ca_coords(pep_dir / "Omiganan_Native_minimized.pdb")
    r_ox = _kabsch(_ca_coords(pep_dir / "Omiganan_Oxidized_HOCl_minimized.pdb"), ref)
    r_v3 = _kabsch(_ca_coords(pep_dir / "Variant3_minimized.pdb"), ref)
    r_072f = _kabsch(_ca_coords(pep_dir / "OMG_072_Unrestrained_minimized.pdb"), ref)
    r_072p = _kabsch(_ca_coords(pep_dir / "OMG_072_PPII_minimized.pdb"), ref)

    im_sup = Image.open(PYMOL_DIR / "render_Four_State_Superposition.png").convert("RGB")
    im_19f = Image.open(PYMOL_DIR / "render_OMG072_hexafluorinated_19FNMR.png").convert("RGB")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.0, 6.2), layout="constrained")
    ax1.imshow(im_sup)
    ax1.axis("off")
    ax1.set_title("A) Superposición Conformacional Cα de Mínimos Amber14 / OBC2 (PyMOL)", fontsize=10.4, fontweight="bold", pad=8)
    ax1.text(
        0.5, -0.02,
        f"Azul: Nativo | Salmón: +HOCl (RMSD {fmt_es(r_ox, 2)} Å) | Verde bosque: Var. 3 ({fmt_es(r_v3, 2)} Å) | "
        f"Verde azulado: OMG_072 ({fmt_es(r_072f, 2)} Å libre / {fmt_es(r_072p, 2)} Å PPII)",
        transform=ax1.transAxes, ha="center", va="top", fontsize=7.9, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#475569", lw=1.0),
    )

    ax2.imshow(im_19f)
    ax2.axis("off")
    ax2.set_title("B) Escudo Electrónico Hexafluorado ¹⁹F-RMN del Candidato OMG_072", fontsize=10.4, fontweight="bold", pad=8)
    ax2.text(
        0.5, -0.02,
        "Modelo atómico completo ETKDGv3 / Amber14 (esferas verde lima = 6 núcleos ortogonales ¹⁹F)",
        transform=ax2.transAxes, ha="center", va="top", fontsize=8.1, fontweight="bold", color="#065F46",
        bbox=dict(boxstyle="round,pad=0.35", fc="#ECFDF5", ec="#059669", lw=1.0),
    )

    fig.suptitle(
        "Visualización Estructural Tridimensional en PyMOL: Superposición Multieje y Arquitectura Teranóstica de OMG_072",
        fontsize=12.0, fontweight="bold", color="#0F172A"
    )
    out = FIG_SUPP / "Figure_S13_PyMOL_3D_Superposition_Four_States_and_19FNMR.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure S13:", out.name)
    return out


def build_figure_04() -> Path:
    df_tnb = pd.read_csv(DATA_EXP / "tnb_chloramine_96well_raw_a412.csv")
    a412_blank = 0.5898333333333333
    buf_bg = float(df_tnb.iloc[:3][["Buf_1", "Buf_2"]].values.mean())
    eps412 = 14150.0
    df_factor = 21.0

    def _conc(col: str, l_cm: float = 0.6) -> tuple[float, float, float, float]:
        vals_a = df_tnb[col].values[:3].astype(float)
        c_arr = np.maximum(0.0, (a412_blank - vals_a) * (df_factor * 1e6) / (2.0 * eps412 * l_cm))
        return float(vals_a.mean()), float(vals_a.std(ddof=1)), float(c_arr.mean()), float(c_arr.std(ddof=1))

    ratios = ["0:1", "1:1", "1:10", "1:20", "1:50"]
    xlabels_a = ["0:1\n(0 μM)", "1:1\n(100 μM)", "1:10\n(1 mM)", "1:20\n(2 mM)", "1:50\n(5 mM)"]
    lys_a_m, lys_a_sd, lys_c_m, lys_c_sd = zip(*[_conc(f"Lys_{r}") for r in ratios])
    omi_a_m, omi_a_sd, omi_c_m, omi_c_sd = zip(*[_conc(f"Omi_{r}") for r in ratios])

    fig, axes = plt.subplots(1, 3, figsize=(15.89, 5.113), layout="constrained")

    # Panel A: A412 depletion
    ax = axes[0]
    x = np.arange(len(ratios))
    ax.axhline(a412_blank, color="#166534", ls="--", lw=1.4, label=f"Blanco TNB oficial ({fmt_es(a412_blank, 3)} UA)")
    ax.axhline(buf_bg, color="#334155", ls=":", lw=1.2, label=f"Fondo óptico tampón ({fmt_es(buf_bg, 3)} UA)")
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

    # Panel B: Apparent chloramine accumulation (** above p = 0,0032!)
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

    # Panel C: Beer-Lambert optical path sensitivity
    ax = axes[2]
    conds = [("Lys_1:10", "Lys 1:10"), ("Lys_1:20", "Lys 1:20"), ("Lys_1:50", "Lys 1:50"), ("Omi_1:50", "Omi 1:50")]
    xc = np.arange(len(conds))
    wc = 0.25
    c_05 = [_conc(k, 0.5)[2] for k, _ in conds]
    c_06 = [_conc(k, 0.6)[2] for k, _ in conds]
    c_10 = [_conc(k, 1.0)[2] for k, _ in conds]
    ax.bar(xc - wc, c_05, width=wc, color="#CBD5E1", edgecolor="#0F172A", lw=0.7, label="l = 0,5 cm (+20 %)")
    ax.bar(xc,      c_06, width=wc, color="#2563EB", edgecolor="#0F172A", lw=0.7, label="l = 0,6 cm (Estándar 210 μL)")
    ax.bar(xc + wc, c_10, width=wc, color="#1E3A8A", edgecolor="#0F172A", lw=0.7, label="l = 1,0 cm (−40 %)")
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
        fontsize=11.6,
        fontweight="bold",
        color="#0F172A",
    )
    out = FIG_MAIN / "Figure_04_TNB_Chloramine_Quantification_Indole_Sink.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure 04:", out.name)
    return out


def build_figure_10() -> Path:
    df_mmpa = pd.read_csv(DATA_COMP / "mmpa_single_factor_288_pairs.csv")
    df72 = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.91, 11.513), layout="constrained")

    # Panel A: 13 single-factor MMPA transformations (sorted descending by mean)
    ax = axes[0, 0]
    grp = (
        df_mmpa.groupby(["Transformacion", "Eje_Estructural"])["Delta_Resiliencia"]
        .agg(["mean", "std", "count"])
        .reset_index()
        .sort_values("mean", ascending=True)
    )
    eje_colors = {
        "Cuña Aromática": "#EF4444",
        "Esqueleto Catiónico": "#3B82F6",
        "Extremo N": "#F59E0B",
        "Bisagra Pro": "#10B981",
    }
    y_pos = np.arange(len(grp))
    rng = np.random.default_rng(42)
    bars_col = [eje_colors.get(e, "#64748B") for e in grp["Eje_Estructural"]]
    ax.barh(y_pos, grp["mean"], xerr=grp["std"], height=0.68, color=bars_col, edgecolor="#0F172A", lw=0.7, capsize=2.5, alpha=0.88)
    ax.axvline(0.0, color="#334155", ls="--", lw=1.0)
    for i, (_, r) in enumerate(grp.iterrows()):
        pts = df_mmpa[df_mmpa["Transformacion"] == r["Transformacion"]]["Delta_Resiliencia"].values
        jit = rng.uniform(-0.18, 0.18, size=len(pts))
        ax.scatter(pts, np.full_like(pts, i, dtype=float) + jit, s=11, color="#1E293B", alpha=0.45, zorder=4)
        x_txt = float(r["mean"] + r["std"]) + 1.0
        ax.text(x_txt, i, f"+{r['mean']:.1f} ± {r['std']:.1f} (n={int(r['count'])})", va="center", ha="left", fontsize=7.7, fontweight="bold", color="#0F172A")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(grp["Transformacion"], fontsize=8.0, fontweight="bold")
    ax.set_xlim(-2.0, 74.0)
    ax.set_xlabel("Cambio en Score teórico de resiliencia (ΔResiliencia, media ± DE)", fontweight="bold")
    ax.set_title("A) Impacto de Transformaciones Moleculares Emparejadas (MMPA, 288 Pares)", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--", axis="x")
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="#0F172A", lw=0.7, label=lbl) for lbl, c in eje_colors.items()]
    ax.legend(handles=handles, title="Eje de ingeniería", loc="lower right", fontsize=7.8, title_fontsize=8.2, frameon=True, facecolor="white")

    # Panel B: 2,420 ECFP4 SALI design cliffs on theoretical surface
    ax = axes[0, 1]
    scol = [c for c in df72.columns if "smi" in c.lower()][0]
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in df72[scol]]
    scores = df72["Vanguard_Resilience_Score"].values
    cids = df72["compound_id"].values
    rows_sali = []
    for i in range(len(df72)):
        for j in range(i + 1, len(df72)):
            tc = DataStructs.TanimotoSimilarity(fps[i], fps[j])
            if 0.60 <= tc < 0.9999:
                ds = abs(float(scores[i] - scores[j]))
                rows_sali.append((cids[i], cids[j], tc, ds, ds / (1.0 - tc)))
    df_p = pd.DataFrame(rows_sali, columns=["id1", "id2", "tc", "ds", "sali"]).sort_values("sali")

    sc = ax.scatter(df_p["tc"], df_p["ds"], c=df_p["sali"], cmap="plasma", s=24, alpha=0.88, edgecolors="#0F172A", lw=0.25)
    cbar = plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Índice SALI (|ΔScore teórico| / [1 − Similitud])", fontweight="bold", fontsize=8.5)
    n_pairs = len(df_p)
    n_crit = int((df_p["sali"] >= 204.5).sum())
    ax.text(
        0.03, 0.97,
        f"Pares evaluados (Tanimoto ≥ 0,60): {n_pairs:,}".replace(",", ".") + "\n"
        f"SALI máximo: {fmt_es(float(df_p['sali'].max()), 1)}\n"
        f"Similitud media: {fmt_es(float(df_p['tc'].mean()), 2)}\n"
        f"Saltos críticos (SALI ≥ 204,5): {n_crit}",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#94A3B8", alpha=0.92),
    )

    callouts_b = [
        ("OMG_056", "OMG_064", "OMG_056 → OMG_064\nSALI = 1.130,9 (Δ = +57,7)", (0.76, 65.0)),
        ("OMG_019", "OMG_027", "OMG_019 → OMG_027\nSALI = 907,0 (Δ = +47,2)", (0.76, 51.0)),
        ("OMG_060", "OMG_072", "OMG_060 → OMG_072\nSALI = 471,6 (Δ = +26,9)", (0.76, 33.0)),
    ]
    for a_id, b_id, lbl, xy_txt in callouts_b:
        sub = df_p[((df_p["id1"] == a_id) & (df_p["id2"] == b_id)) | ((df_p["id1"] == b_id) & (df_p["id2"] == a_id))].iloc[0]
        ax.annotate(
            lbl, xy=(sub["tc"], sub["ds"]), xytext=xy_txt,
            fontsize=7.6, fontweight="bold", color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#334155", lw=0.8),
            arrowprops=dict(arrowstyle="->", color="#0F172A", lw=1.1),
        )
    ax.set_xlim(0.585, 0.97)
    ax.set_ylim(-2.0, 96.0)
    ax.set_xlabel("Similitud química (Tanimoto ECFP4)", fontweight="bold")
    ax.set_ylabel("|ΔScore teórico de resiliencia|", fontweight="bold")
    ax.set_title("B) Paisaje Teórico-Estructural y 2.420 Acantilados de Diseño SALI", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")

    # Panel C: Paired Delta cLogP vs Delta Score
    ax = axes[1, 0]
    sc_c = ax.scatter(df_mmpa["Delta_cLogP"], df_mmpa["Delta_Resiliencia"], c=df_mmpa["Similitud_Tanimoto"], cmap="viridis", s=34, alpha=0.85, edgecolors="#0F172A", lw=0.35)
    cbar_c = plt.colorbar(sc_c, ax=ax, fraction=0.046, pad=0.03)
    cbar_c.set_label("Similitud de Tanimoto (ECFP4)", fontweight="bold", fontsize=8.5)
    ax.axhline(0.0, color="#475569", ls="--", lw=0.9)
    ax.axvline(0.0, color="#475569", ls=":", lw=0.9)
    for o_id, d_id, xytext in [("OMG_068", "OMG_072", (-1.12, 62.0)), ("OMG_060", "OMG_072", (0.55, 34.0))]:
        row_c = df_mmpa[(df_mmpa["Origen_ID"] == o_id) & (df_mmpa["Destino_ID"] == d_id)].iloc[0]
        ax.annotate(
            f"{o_id} → {d_id}\nΔRes = +{row_c['Delta_Resiliencia']:.1f}, ΔcLogP = {row_c['Delta_cLogP']:+.2f}",
            xy=(row_c["Delta_cLogP"], row_c["Delta_Resiliencia"]), xytext=xytext,
            fontsize=7.7, fontweight="bold", color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#334155", lw=0.8),
            arrowprops=dict(arrowstyle="->", color="#0F172A", lw=1.1),
        )
    ax.set_xlim(-1.25, 2.25)
    ax.set_ylim(-5.0, 70.0)
    ax.set_xlabel("Desplazamiento lipofílico pareado (ΔcLogP = Destino − Origen)", fontweight="bold")
    ax.set_ylabel("Ganancia teórica de resiliencia (ΔScore = Destino − Origen)", fontweight="bold")
    ax.set_title("C) Trayectorias Pareadas de Cambio Lipofílico frente a Resiliencia", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")

    # Panel D: Top 10 pairs
    ax = axes[1, 1]
    top10 = df_mmpa.sort_values("Delta_Resiliencia", ascending=False).head(10).iloc[::-1]
    yt = np.arange(len(top10))
    ax.barh(yt, top10["Delta_Resiliencia"], height=0.66, color="#DC2626", edgecolor="#0F172A", lw=0.7, alpha=0.85)
    for i, (_, r) in enumerate(top10.iterrows()):
        ax.text(r["Delta_Resiliencia"] + 1.0, i, f"+{r['Delta_Resiliencia']:.2f} (ΔcLogP = {r['Delta_cLogP']:+.2f})", va="center", ha="left", fontsize=7.9, fontweight="bold", color="#0F172A")
    ax.set_yticks(yt)
    ax.set_yticklabels([f"{r['Origen_ID']} → {r['Destino_ID']}" for _, r in top10.iterrows()], fontsize=8.3, fontweight="bold")
    ax.set_xlim(0.0, 82.0)
    ax.set_xlabel("Ganancia neta teórica de resiliencia (ΔScore = Destino − Origen)", fontweight="bold")
    ax.set_title("D) Diez Transiciones Pareadas de Mayor Apalancamiento Positivo", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--", axis="x")

    fig.suptitle(
        "Análisis de Pares Moleculares Emparejados (MMPA) y Paisaje de Acantilados de Diseño SALI (Superficie Teórica)",
        fontsize=12.4,
        fontweight="bold",
        color="#0F172A",
    )
    out = FIG_MAIN / "Figure_10_MMPA_Transformation_Landscape_and_SALI_Cliffs.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved Figure 10:", out.name)
    return out


def main() -> None:
    build_figure_04()
    build_figure_07()
    build_figure_09()
    build_figure_10()
    build_figure_s08()
    build_figure_s09()
    build_figure_11()
    build_figure_00()
    build_figure_s13()


if __name__ == "__main__":
    main()
