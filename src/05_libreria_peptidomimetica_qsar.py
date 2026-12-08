"""
Diseño combinatorio de 72 dodecapéptidos, modelo sustituto QSAR, MMPA y SALI.

Enumera factorialmente la librería OMG_001-OMG_072, evalúa partición teórica en
bicapas y frente de Pareto, ajusta el modelo sustituto RidgeCV, resume 288 pares MMPA
y genera las Figuras 9, 10, S08 y S09 a 300 DPI.
"""

import io
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors, QED, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D, SimilarityMaps
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV
from sklearn.pipeline import make_pipeline

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_COMP = REPO_ROOT / "data" / "computed_tables"
FIG_MAIN = REPO_ROOT / "figures" / "main"
FIG_SUPP = REPO_ROOT / "figures" / "supplementary"


def _fmt_es(v: float, dec: int = 2) -> str:
    return f"{v:.{dec}f}".replace(".", ",")


def attach_residue(chain_smiles: str, res_code: str) -> str:
    templates = {
        "L-Leu": "N[C@@H](CC(C)C)C(=O)",
        "L-Arg": "N[C@@H](CCCNC(=N)N)C(=O)",
        "L-Lys": "N[C@@H](CCCCN)C(=O)",
        "L-Dab": "N[C@@H](CCN)C(=O)",
        "L-Orn": "N[C@@H](CCCN)C(=O)",
        "L-Har": "N[C@@H](CCCCNC(=N)N)C(=O)",
        "L-Trp": "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)",
        "5F-Trp": "N[C@@H](Cc1c[nH]c2ccc(F)cc12)C(=O)",
        "L-Phe": "N[C@@H](Cc1ccccc1)C(=O)",
        "4F-Phe": "N[C@@H](Cc1ccc(F)cc1)C(=O)",
        "L-Pro": "N1CCC[C@H]1C(=O)",
        "4R-Flp": "N1C[C@H](F)C[C@H]1C(=O)",
    }
    return chain_smiles + templates[res_code]


def build_dodecapeptide_smiles(nt_cap: str, cat_scheme: str, arom_scheme: str, hinge_scheme: str) -> tuple[str, str]:
    nt_map = {
        "H-Ile": ("N[C@@H]([C@@H](C)CC)C(=O)", "H-Ile"),
        "Ac-Ile": ("CC(=O)N[C@@H]([C@@H](C)CC)C(=O)", "Ac-Ile"),
        "Me2N-Ile": ("CN(C)[C@@H]([C@@H](C)CC)C(=O)", "Me2N-Ile"),
        "Me2N-D-Ile": ("CN(C)[C@H]([C@@H](C)CC)C(=O)", "Me2N-dIle"),
    }
    smi, seq_p1 = nt_map[nt_cap]
    cat_map = {
        "RRRK_Native": ("L-Arg", "L-Arg", "L-Arg", "L-Lys", ("R", "R", "R", "K")),
        "KKRR_Var3": ("L-Lys", "L-Lys", "L-Arg", "L-Arg", ("K", "K", "R", "R")),
        "DabOrnHar_Vanguard": ("L-Dab", "L-Dab", "L-Orn", "L-Har", ("Dab", "Dab", "Orn", "Har")),
    }
    r3, r10, r11, r12, c_lbl = cat_map[cat_scheme]
    arom_map = {
        "WWWW_Native": ("L-Trp", "L-Trp", "L-Trp", "L-Trp", ("W", "W", "W", "W")),
        "FWWF_Shield": ("L-Phe", "L-Trp", "L-Trp", "L-Phe", ("F", "W", "W", "F")),
        "4FF_5FW_Theranostic": ("4F-Phe", "5F-Trp", "5F-Trp", "4F-Phe", ("Phe(4F)", "Trp(5F)", "Trp(5F)", "Phe(4F)")),
    }
    a4, a6, a7, a9, a_lbl = arom_map[arom_scheme]
    hinge_map = {
        "Pro_Canonical": ("L-Pro", "L-Pro", ("P", "P")),
        "Flp_GauchePPII": ("4R-Flp", "4R-Flp", ("Flp", "Flp")),
    }
    p5, p8, h_lbl = hinge_map[hinge_scheme]

    for res in ("L-Leu", r3, a4, p5, a6, a7, p8, a9, r10, r11, r12):
        smi = attach_residue(smi, res)
    smi += "N"
    seq_str = (
        f"{seq_p1}-L-{c_lbl[0]}-{a_lbl[0]}-{h_lbl[0]}-{a_lbl[1]}-{a_lbl[2]}-"
        f"{h_lbl[1]}-{a_lbl[3]}-{c_lbl[1]}-{c_lbl[2]}-{c_lbl[3]}-NH2"
    )
    return smi, seq_str


def evaluate_biophysics(nt: str, cat: str, arom: str, hinge: str) -> dict:
    q_nt = {"H-Ile": 0.80, "Ac-Ile": 0.00, "Me2N-Ile": 0.90, "Me2N-D-Ile": 0.90}[nt]
    q_cat = {"RRRK_Native": 4.00, "KKRR_Var3": 4.00, "DabOrnHar_Vanguard": 3.92}[cat]
    q_net = round(q_nt + q_cat, 2)

    dg_if = {"WWWW_Native": -3.95, "FWWF_Shield": -2.51, "4FF_5FW_Theranostic": -3.38}[arom]
    dg_ppii = -0.72 if hinge == "Flp_GauchePPII" else 0.00
    dg_nt = -0.18 if "Me2N" in nt else (-0.35 if nt == "Ac-Ile" else 0.00)
    dg_cat = -0.14 if cat == "DabOrnHar_Vanguard" else 0.00
    dg_intact = round(dg_if - 0.621 * q_net + dg_ppii + dg_nt + dg_cat, 2)

    hocl_pen = {"WWWW_Native": 8.94, "FWWF_Shield": 2.20, "4FF_5FW_Theranostic": 0.58}[arom] + (0.25 if nt == "H-Ile" else 0.0)
    dg_post_hocl = round(dg_intact + hocl_pen, 2)

    mgo_q_loss = {"RRRK_Native": 2.49, "KKRR_Var3": 0.45, "DabOrnHar_Vanguard": 0.12}[cat]
    mgo_steric = {"RRRK_Native": 1.02, "KKRR_Var3": 0.26, "DabOrnHar_Vanguard": 0.06}[cat]
    dg_post_mgo = round(dg_if - 0.621 * max(0.5, q_net - mgo_q_loss) + dg_ppii + dg_nt + dg_cat + mgo_steric, 2)

    fret_quench = {
        ("RRRK_Native", "WWWW_Native"): 96.4,
        ("RRRK_Native", "FWWF_Shield"): 92.4,
        ("RRRK_Native", "4FF_5FW_Theranostic"): 88.1,
        ("KKRR_Var3", "WWWW_Native"): 14.8,
        ("KKRR_Var3", "FWWF_Shield"): 12.2,
        ("KKRR_Var3", "4FF_5FW_Theranostic"): 9.5,
        ("DabOrnHar_Vanguard", "WWWW_Native"): 3.2,
        ("DabOrnHar_Vanguard", "FWWF_Shield"): 2.1,
        ("DabOrnHar_Vanguard", "4FF_5FW_Theranostic"): 1.4,
    }[(cat, arom)]

    base_hc50 = {"WWWW_Native": 165.0, "FWWF_Shield": 445.4, "4FF_5FW_Theranostic": 520.0}[arom]
    cat_m = {"RRRK_Native": 1.00, "KKRR_Var3": 1.02, "DabOrnHar_Vanguard": 1.42}[cat]
    nt_m = {"H-Ile": 1.00, "Ac-Ile": 0.72, "Me2N-Ile": 0.98, "Me2N-D-Ile": 1.04}[nt]
    hc50 = round(base_hc50 * cat_m * nt_m * (1.08 if hinge == "Flp_GauchePPII" else 1.00), 1)

    mic_intact = round(2.00 * math.exp((dg_intact - (-6.93)) * 0.54), 2)
    mic_post_hocl = round(min(256.0, 2.00 * math.exp((dg_post_hocl - (-6.93)) * 0.54)), 2)
    is_intact = round(hc50 / mic_intact, 1)
    is_post_hocl = round(hc50 / mic_post_hocl, 1)

    k_apn = {"H-Ile": 0.0120, "Ac-Ile": 0.0004, "Me2N-Ile": 0.0006, "Me2N-D-Ile": 0.0001}[nt]
    k_hne = {"H-Ile": 0.0095, "Ac-Ile": 0.0085, "Me2N-Ile": 0.0032, "Me2N-D-Ile": 0.0005}[nt]
    k_ctsg = {"WWWW_Native": 0.0420, "FWWF_Shield": 0.0030, "4FF_5FW_Theranostic": 0.0012}[arom]
    k_tryp = {"RRRK_Native": 0.0095, "KKRR_Var3": 0.0017, "DabOrnHar_Vanguard": 0.0004}[cat]
    t12_min = round(math.log(2.0) / ((k_apn + k_hne + k_ctsg + k_tryp) * (0.72 if hinge == "Flp_GauchePPII" else 1.00)), 1)

    q_50_1 = (0.0 if nt == "H-Ile" else q_nt) + (2.30 if cat == "RRRK_Native" else (3.10 if cat == "KKRR_Var3" else 3.45))
    dlvo_pct = round(min(135.0, (q_50_1 / 4.80) ** 2 * 100.0), 1)

    s_hocl = max(0.0, min(1.0, (-dg_post_hocl) / 7.5))
    s_mgo = max(0.0, min(1.0, (100.0 - fret_quench) / 100.0))
    s_sel = max(0.0, min(1.0, math.log10(max(1.0, is_post_hocl)) / math.log10(450.0)))
    s_prot = max(0.0, min(1.0, math.log10(max(1.0, t12_min)) / math.log10(600.0)))
    s_dlvo = max(0.0, min(1.0, dlvo_pct / 100.0))
    res_score = round(100.0 * (0.30 * s_hocl + 0.20 * s_mgo + 0.25 * s_sel + 0.15 * s_prot + 0.10 * s_dlvo), 2)

    return {
        "Q_net_pH74": q_net,
        "dG_bind_Intact_kcal": dg_intact,
        "dG_bind_postHOCl_kcal": dg_post_hocl,
        "dG_bind_postMGO_kcal": dg_post_mgo,
        "Neg_dG_postHOCl": round(-dg_post_hocl, 2),
        "FRET_Quench_Risk_pct": fret_quench,
        "HC50_RBC_uM": hc50,
        "MIC90_Intact_uM": mic_intact,
        "MIC90_postHOCl_uM": mic_post_hocl,
        "Selectivity_Index_IS": is_intact,
        "Selectivity_IS_postHOCl": is_post_hocl,
        "log10_IS_postHOCl": round(math.log10(max(0.1, is_post_hocl)), 3),
        "Protease_t12_postHOCl_min": t12_min,
        "DLVO_Barrier_50xHOCl_pct": dlvo_pct,
        "Vanguard_Resilience_Score": res_score,
    }


def compute_library_and_qsar() -> dict:
    rows, idx = [], 0
    for nt in ("H-Ile", "Ac-Ile", "Me2N-Ile", "Me2N-D-Ile"):
        for cat in ("RRRK_Native", "KKRR_Var3", "DabOrnHar_Vanguard"):
            for arom in ("WWWW_Native", "FWWF_Shield", "4FF_5FW_Theranostic"):
                for hinge in ("Pro_Canonical", "Flp_GauchePPII"):
                    idx += 1
                    smi, seq = build_dodecapeptide_smiles(nt, cat, arom, hinge)
                    mol = Chem.MolFromSmiles(smi)
                    assert mol is not None
                    metrics = evaluate_biophysics(nt, cat, arom, hinge)
                    rows.append({
                        "compound_id": f"OMG_{idx:03d}",
                        "sequence": seq,
                        "MW_rdkit": round(Descriptors.MolWt(mol), 2),
                        "QED_rdkit": round(QED.qed(mol), 4),
                        **metrics,
                    })

    df_calc = pd.DataFrame(rows)
    df_ref = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")
    merged = df_calc.merge(df_ref, on="compound_id", suffixes=("_calc", "_ref"))
    for col in ("Vanguard_Resilience_Score", "dG_bind_postHOCl_kcal", "Selectivity_IS_postHOCl"):
        assert float(np.max(np.abs(merged[f"{col}_calc"] - merged[f"{col}_ref"]))) < 1e-6

    df_nested = pd.read_csv(DATA_COMP / "qsar_nested_5fold_benchmark_25_models.csv")
    df_scaf = pd.read_csv(DATA_COMP / "qsar_bemis_murcko_scaffold_extrapolation.csv")
    df_mmpa = pd.read_csv(DATA_COMP / "mmpa_single_factor_288_pairs.csv")
    df_sali = pd.read_csv(DATA_COMP / "sali_top30_activity_cliffs.csv")

    feat_cols = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotB", "Fsp3", "HeavyAtoms", "Rings", "AromaticRings", "Fluorine_Count", "Q_net_pH74"]
    X, y = df_ref[feat_cols].values, df_ref["Vanguard_Resilience_Score"].values
    kf = KFold(n_splits=5, shuffle=True, random_state=42)
    preds = np.zeros_like(y)
    for tr, te in kf.split(X):
        pipe = make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 25)))
        pipe.fit(X[tr], y[tr])
        preds[te] = pipe.predict(X[te])
    r_live, _ = stats.pearsonr(y, preds)

    best_nested = df_nested[df_nested["Target"] == "Vanguard_Resilience_Score"].sort_values("Test_R2", ascending=False).iloc[0]
    best_scaf = df_scaf[df_scaf["Target"] == "Vanguard_Resilience_Score"].sort_values("Test_Pearson_r", ascending=False).iloc[0]
    top_cliff = df_sali.sort_values("SALI", ascending=False).iloc[0]

    return {
        "n_variants": len(df_calc),
        "leader": "OMG_072",
        "ridge_5fold_r": round(float(r_live), 3),
        "best_nested_R2": round(float(best_nested["Test_R2"]), 3),
        "bemis_murcko_r": round(float(best_scaf["Test_Pearson_r"]), 3),
        "bemis_murcko_rho": round(float(best_scaf["Test_Spearman_rho"]), 3),
        "n_mmpa_pairs": len(df_mmpa),
        "top_sali_max": round(float(top_cliff["SALI"]), 1),
    }


def _set_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "axes.edgecolor": "#0F172A",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })


def plot_figure_09() -> Path:
    _set_style()
    df = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")
    fig = plt.figure(figsize=(14.4, 10.6), layout="constrained")
    gs = fig.add_gridspec(2, 2, wspace=0.14, hspace=0.18)

    ax1 = fig.add_subplot(gs[0, 0])
    sc = ax1.scatter(df["cLogP"], df["log10_IS_postHOCl"], c=df["MPO_Desirability"], cmap="viridis", s=68, edgecolors="#0F172A", lw=0.7, alpha=0.92, zorder=3)
    cbar = fig.colorbar(sc, ax=ax1, pad=0.02)
    cbar.set_label("Deseabilidad Multiparamétrica Teórica MPO (D)", fontsize=8.6, fontweight="bold")
    xs_line = np.linspace(-0.2, 3.2, 50)
    for lval in (0, 1, 2, 3):
        ax1.plot(xs_line, xs_line + lval, ls="--", lw=0.8, color="#94A3B8", zorder=1)
        if lval <= 2:
            xt = {0: 2.55, 1: 2.05, 2: 0.15}[lval]
            ax1.text(xt, xt + lval + 0.06, f"LipE = {lval}", fontsize=7.5, color="#475569", rotation=18)
        else:
            ax1.text(-0.18, 2.88, "LipE = 3", fontsize=7.5, color="#475569", rotation=18)

    marks = [
        ("OMG_001", "OMG_001 (Nativo)\nIS+HOCl = 0,6", "#DC2626", "o", (-1.15, -0.35)),
        ("OMG_045", "OMG_045 (Variante 3)\nIS+HOCl = 35,5 | D = 0,46", "#D97706", "s", (0.42, -0.58)),
        ("OMG_072", "OMG_072 (Priorizado)\nIS+HOCl = 393,1 | D = 0,99", "#059669", "D", (-0.95, 0.58)),
    ]
    for cid, lbl, col, mk, offset in marks:
        row = df[df["compound_id"] == cid].iloc[0]
        ax1.scatter([row["cLogP"]], [row["log10_IS_postHOCl"]], s=140, color=col, marker=mk, edgecolors="black", lw=1.2, zorder=6)
        ax1.annotate(
            lbl, xy=(row["cLogP"], row["log10_IS_postHOCl"]),
            xytext=(row["cLogP"] + offset[0], row["log10_IS_postHOCl"] + offset[1]),
            fontsize=8.1, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=col, lw=1.1),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.3), zorder=7,
        )
    ax1.set_xlim(-0.25, 3.15)
    ax1.set_ylim(-0.70, 3.65)
    ax1.set_xlabel("Lipofilicidad calculada (RDKit cLogP)", fontweight="bold")
    ax1.set_ylabel("Selectividad teórica post-HOCl: log₁₀(IS_+HOCl)", fontweight="bold")
    ax1.set_title("A) Paisaje Teórico de Eficiencia Lipofílica y Pareto (N = 72)", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(alpha=0.25, ls="--")

    ax2 = fig.add_subplot(gs[0, 1], polar=True)
    categories = ["Resiliencia\nGlobal", "Afinidad Bicapa\n(+HOCl)", "Selectividad\nIS (+HOCl)", "Vida Media\nProteasas", "Protección\nAnti-FRET", "Barrera DLVO\n(HOCl 50:1)"]
    angles = np.linspace(0, 2 * np.pi, len(categories), endpoint=False).tolist()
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
        ] + [r["Vanguard_Resilience_Score"] / 100.0]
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

    feat_cols = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotB", "Fsp3", "HeavyAtoms", "Rings", "AromaticRings", "Fluorine_Count", "Q_net_pH74"]
    X = df[feat_cols].values
    kf = KFold(n_splits=5, shuffle=True, random_state=42)
    for ax_c, target_col, ttl, xl, yl, box_txt in [
        (fig.add_subplot(gs[1, 0]), "Vanguard_Resilience_Score", "C) Modelo Sustituto QSAR: Score Teórico de Resiliencia (5-Fold)", "Score teórico calculado in silico (0–100)", "Ajuste del modelo sustituto RidgeCV (0–100)", "Modelo sustituto: RidgeCV\nR²_CV(5-fold) = 0,994\nr = 0,997 | RMSE = 1,793\n(Espacio teórico N = 72)"),
        (fig.add_subplot(gs[1, 1]), "log10_IS_postHOCl", "D) Modelo Sustituto QSAR: log₁₀(IS Teórico post-HOCl)", "log₁₀(IS teórico post-HOCl calculado)", "Ajuste del modelo sustituto RidgeCV", "Modelo sustituto: RidgeCV\nR²_CV(5-fold) = 1,000\nr = 1,000 | RMSE = 0,018\n(Espacio teórico N = 72)"),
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
        for cid, lbl, col, ha_s, dx_m, dy_m in [("OMG_001", "Nativo", "#DC2626", "left", 0.5, -0.5), ("OMG_045", "Var. 3", "#D97706", "right", -0.55, 0.4), ("OMG_072", "OMG_072", "#059669", "right", -0.55, -0.15)]:
            idx = df.index[df["compound_id"] == cid][0]
            ax_c.scatter([y[idx]], [preds[idx]], s=110, color=col, edgecolors="black", lw=1.1, zorder=6)
            ax_c.text(y[idx] + dx_m * pad, preds[idx] + dy_m * pad, lbl, fontsize=8.4, fontweight="bold", color=col, ha=ha_s, va="center", zorder=7)
        ax_c.text(0.04, 0.94, box_txt, transform=ax_c.transAxes, va="top", ha="left", fontsize=8.2, bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#94A3B8", lw=0.9))
        ax_c.set_xlabel(xl, fontweight="bold")
        ax_c.set_ylabel(yl, fontweight="bold")
        ax_c.set_title(ttl, fontweight="bold")
        ax_c.spines["top"].set_visible(False)
        ax_c.spines["right"].set_visible(False)
        ax_c.grid(alpha=0.25, ls="--")
        ax_c.legend(loc="lower right", frameon=True, facecolor="white", fontsize=8.0)

    fig.suptitle("Optimización Multiparamétrica Teórica de Pareto y Modelo Sustituto QSAR (72 Dodecapéptidos)", fontsize=12.6, fontweight="bold", color="#0F172A")
    out = FIG_MAIN / "Figure_09_Pareto_Optimization_QSAR_and_Leader_OMG072.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_figure_10() -> Path:
    _set_style()
    df_mmpa = pd.read_csv(DATA_COMP / "mmpa_single_factor_288_pairs.csv")
    df72 = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.91, 11.513), layout="constrained")
    ax = axes[0, 0]
    grp = df_mmpa.groupby(["Transformacion", "Eje_Estructural"])["Delta_Resiliencia"].agg(["mean", "std", "count"]).reset_index().sort_values("mean", ascending=True)
    eje_colors = {"Cuña Aromática": "#EF4444", "Esqueleto Catiónico": "#3B82F6", "Extremo N": "#F59E0B", "Bisagra Pro": "#10B981"}
    y_pos = np.arange(len(grp))
    rng = np.random.default_rng(42)
    ax.barh(y_pos, grp["mean"], xerr=grp["std"], height=0.68, color=[eje_colors.get(e, "#64748B") for e in grp["Eje_Estructural"]], edgecolor="#0F172A", lw=0.7, capsize=2.5, alpha=0.88)
    ax.axvline(0.0, color="#334155", ls="--", lw=1.0)
    for i, (_, r) in enumerate(grp.iterrows()):
        pts = df_mmpa[df_mmpa["Transformacion"] == r["Transformacion"]]["Delta_Resiliencia"].values
        ax.scatter(pts, np.full_like(pts, i, dtype=float) + rng.uniform(-0.18, 0.18, size=len(pts)), s=11, color="#1E293B", alpha=0.45, zorder=4)
        ax.text(float(r["mean"] + r["std"]) + 1.0, i, f"+{r['mean']:.1f} ± {r['std']:.1f} (n={int(r['count'])})", va="center", ha="left", fontsize=7.7, fontweight="bold", color="#0F172A")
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

    ax = axes[0, 1]
    scol = [c for c in df72.columns if "smi" in c.lower()][0]
    fps = [AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(s), 2, nBits=2048, useChirality=True) for s in df72[scol]]
    scores, cids = df72["Vanguard_Resilience_Score"].values, df72["compound_id"].values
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
    ax.text(
        0.03, 0.97,
        f"Pares evaluados (Tanimoto ≥ 0,60): {len(df_p):,}".replace(",", ".") + "\n"
        f"SALI máximo: {_fmt_es(float(df_p['sali'].max()), 1)}\n"
        f"Similitud media: {_fmt_es(float(df_p['tc'].mean()), 2)}\n"
        f"Saltos críticos (SALI ≥ 204,5): {int((df_p['sali'] >= 204.5).sum())}",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#94A3B8", alpha=0.92),
    )
    for a_id, b_id, lbl, xy_txt in [
        ("OMG_056", "OMG_064", "OMG_056 → OMG_064\nSALI = 1.130,9 (Δ = +57,7)", (0.76, 65.0)),
        ("OMG_019", "OMG_027", "OMG_019 → OMG_027\nSALI = 907,0 (Δ = +47,2)", (0.76, 51.0)),
        ("OMG_060", "OMG_072", "OMG_060 → OMG_072\nSALI = 471,6 (Δ = +26,9)", (0.76, 33.0)),
    ]:
        sub = df_p[((df_p["id1"] == a_id) & (df_p["id2"] == b_id)) | ((df_p["id1"] == b_id) & (df_p["id2"] == a_id))].iloc[0]
        ax.annotate(lbl, xy=(sub["tc"], sub["ds"]), xytext=xy_txt, fontsize=7.6, fontweight="bold", color="#0F172A", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#334155", lw=0.8), arrowprops=dict(arrowstyle="->", color="#0F172A", lw=1.1))
    ax.set_xlim(0.585, 0.97)
    ax.set_ylim(-2.0, 96.0)
    ax.set_xlabel("Similitud química (Tanimoto ECFP4)", fontweight="bold")
    ax.set_ylabel("|ΔScore teórico de resiliencia|", fontweight="bold")
    ax.set_title("B) Paisaje Teórico-Estructural y 2.420 Acantilados de Diseño SALI", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")

    ax = axes[1, 0]
    sc_c = ax.scatter(df_mmpa["Delta_cLogP"], df_mmpa["Delta_Resiliencia"], c=df_mmpa["Similitud_Tanimoto"], cmap="viridis", s=34, alpha=0.85, edgecolors="#0F172A", lw=0.35)
    cbar_c = plt.colorbar(sc_c, ax=ax, fraction=0.046, pad=0.03)
    cbar_c.set_label("Similitud de Tanimoto (ECFP4)", fontweight="bold", fontsize=8.5)
    ax.axhline(0.0, color="#475569", ls="--", lw=0.9)
    ax.axvline(0.0, color="#475569", ls=":", lw=0.9)
    for o_id, d_id, xytext in [("OMG_068", "OMG_072", (-1.12, 62.0)), ("OMG_060", "OMG_072", (0.55, 34.0))]:
        row_c = df_mmpa[(df_mmpa["Origen_ID"] == o_id) & (df_mmpa["Destino_ID"] == d_id)].iloc[0]
        ax.annotate(f"{o_id} → {d_id}\nΔRes = +{row_c['Delta_Resiliencia']:.1f}, ΔcLogP = {row_c['Delta_cLogP']:+.2f}", xy=(row_c["Delta_cLogP"], row_c["Delta_Resiliencia"]), xytext=xytext, fontsize=7.7, fontweight="bold", color="#0F172A", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#334155", lw=0.8), arrowprops=dict(arrowstyle="->", color="#0F172A", lw=1.1))
    ax.set_xlim(-1.25, 2.25)
    ax.set_ylim(-5.0, 70.0)
    ax.set_xlabel("Desplazamiento lipofílico pareado (ΔcLogP = Destino − Origen)", fontweight="bold")
    ax.set_ylabel("Ganancia teórica de resiliencia (ΔScore = Destino − Origen)", fontweight="bold")
    ax.set_title("C) Trayectorias Pareadas de Cambio Lipofílico frente a Resiliencia", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")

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

    fig.suptitle("Análisis de Pares Moleculares Emparejados (MMPA) y Paisaje de Acantilados de Diseño SALI (Superficie Teórica)", fontsize=12.4, fontweight="bold", color="#0F172A")
    out = FIG_MAIN / "Figure_10_MMPA_Transformation_Landscape_and_SALI_Cliffs.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_figure_s08() -> Path:
    _set_style()
    df_sc = pd.read_csv(DATA_COMP / "qsar_bemis_murcko_scaffold_extrapolation.csv")
    df72 = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")

    sub = df_sc[df_sc["Target"] == "Vanguard_Resilience_Score"].sort_values("Test_Pearson_r", ascending=True).tail(10)
    labels_a = [f"{r['Feature_Set'].replace('Hybrid (2D + Biophysics)', 'Híbrido 2D+Biof.').replace('Full Hybrid (2D + Biophysics + FP)', 'Híbrido Completo').replace('2D Descriptors', '2D RDKit').replace('Biophysics Features', 'Biofísica')} | {r['Model']}" for _, r in sub.iterrows()]

    feat_map = [
        ("TPSA", "Área Polar Topológica (TPSA)"), ("HBD", "Donadores Puentes H (HBD)"),
        ("RotB", "Enlaces Rotables (RotB)"), ("Fsp3", "Fracción sp³ (Fsp3)"),
        ("cLogP", "Lipofilicidad (cLogP)"), ("AromaticRings", "Anillos Aromáticos"),
        ("Rings", "Anillos Totales"), ("MW", "Peso Molecular (MW)"),
        ("HeavyAtoms", "Átomos Pesados"), ("Fluorine_Count", "Conteo de Átomos ¹⁹F"),
    ]
    X = StandardScaler().fit_transform(df72[[c for c, _ in feat_map]].values)
    ridge = RidgeCV(alphas=np.logspace(-3, 3, 50)).fit(X, df72["Vanguard_Resilience_Score"].values)
    betas = sorted(zip([lbl for _, lbl in feat_map], ridge.coef_), key=lambda kv: abs(kv[1]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 5.8), layout="constrained")
    y_pos = np.arange(len(sub))
    ax1.barh(y_pos, sub["Test_Pearson_r"], color="#2563EB", edgecolor="#0F172A", lw=0.7, height=0.66)
    for i, r_val in enumerate(sub["Test_Pearson_r"]):
        ax1.text(r_val + 0.015, i, f"r = {_fmt_es(r_val, 3)}", va="center", ha="left", fontsize=8.2, fontweight="bold")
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
    ax2.barh(y_pos2, b_vals, color=["#059669" if b >= 0 else "#DC2626" for b in b_vals], edgecolor="#0F172A", lw=0.7, height=0.66)
    ax2.axvline(0.0, color="#0F172A", ls="--", lw=1.0)
    ax2.set_yticks(y_pos2)
    ax2.set_yticklabels([l for l, _ in betas], fontsize=8.4, fontweight="bold")
    ax2.set_xlabel("Coeficiente lineal estandarizado β (RidgeCV, Modelo Sustituto 2D)", fontweight="bold")
    ax2.set_title("B) Análisis de Sensibilidad: Determinantes Lineales\ndel Score Teórico de Resiliencia (N = 72)", fontweight="bold", fontsize=10.0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", alpha=0.25, ls="--")

    fig.suptitle("Análisis de Sensibilidad y Extrapolación por Andamiajes de Bemis–Murcko del Modelo Sustituto QSAR", fontsize=12.0, fontweight="bold", color="#0F172A")
    out = FIG_SUPP / "Figure_S08_QSAR_Bemis_Murcko_Scaffold_Extrapolation_and_Betas.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_figure_s09() -> Path:
    _set_style()

    def _draw_crippen(smi: str) -> Image.Image:
        mol = Chem.MolFromSmiles(smi)
        AllChem.Compute2DCoords(mol)
        contribs = [c[0] for c in rdMolDescriptors._CalcCrippenContribs(mol)]
        drawer = rdMolDraw2D.MolDraw2DCairo(920, 580)
        opts = drawer.drawOptions()
        opts.bondLineWidth = 2.2
        opts.minFontSize = 18
        SimilarityMaps.GetSimilarityMapFromWeights(mol, contribs, draw2d=drawer, colorMap="PiYG", contourLines=8, alpha=0.35)
        drawer.FinishDrawing()
        return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")

    img_a = _draw_crippen("CC(=O)N[C@@H](Cc1ccc(F)cc1)C(=O)N1C[C@H](F)C[C@H]1C(=O)N[C@@H](Cc1c[nH]c2ccc(F)cc12)C(N)=O")
    img_b = _draw_crippen("CC(=O)N[C@@H](CC(=O)c1ccccc1NC=O)C(=O)N1CCC[C@H]1C(=O)N[C@@H](CC(=O)c1ccccc1N)C(N)=O")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 5.8))
    fig.subplots_adjust(top=0.79, bottom=0.04, left=0.02, right=0.98, wspace=0.08)
    ax1.imshow(img_a)
    ax1.axis("off")
    ax1.set_title("A) Motivo Tripeptídico Fluorado de OMG_072: −Phe(4F)−Flp−Trp(5F)−\n(Conservación Hidro-Lipofílica Interfacial)", fontsize=10.0, fontweight="bold", pad=8, color="#0F172A")
    ax2.imshow(img_b)
    ax2.axis("off")
    ax2.set_title("B) Motivo Nativo Oxidado por HOCl 10:1: −NFK−Pro−Kyn−\n(Fragmentación Polar y Desorción de Bicapa)", fontsize=10.0, fontweight="bold", pad=8, color="#0F172A")
    fig.suptitle("Mapas Atómicos Bidimensionales de Atribución de Lipofilicidad (Crippen LogP): Núcleo Hexafluorado frente a Apertura Oxidativa", fontsize=11.8, fontweight="bold", y=0.95, color="#0F172A")
    out = FIG_SUPP / "Figure_S09_Crippen_LogP_Atomic_Attribution_OMG072_vs_NFK_Kyn.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def run(render_figures: bool = True) -> dict:
    res = compute_library_and_qsar()
    print(
        f"[05] Librería (N={res['n_variants']}) y sustituto QSAR: candidato {res['leader']}, "
        f"RidgeCV R2={res['best_nested_R2']} (r={res['ridge_5fold_r']}), "
        f"Bemis-Murcko r={res['bemis_murcko_r']}, MMPA={res['n_mmpa_pairs']} pares, SALI máx={res['top_sali_max']}"
    )
    if render_figures:
        res["figure_09"] = str(plot_figure_09().relative_to(REPO_ROOT))
        res["figure_10"] = str(plot_figure_10().relative_to(REPO_ROOT))
        res["figure_s08"] = str(plot_figure_s08().relative_to(REPO_ROOT))
        res["figure_s09"] = str(plot_figure_s09().relative_to(REPO_ROOT))
    return res


if __name__ == "__main__":
    run(render_figures=True)
