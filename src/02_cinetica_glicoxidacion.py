"""
Cinética de glicoxidación (0-120 h), estequiometría de glicación y geometría FRET.

Calcula las tasas lineales OLS, ANOVA y Tukey HSD para formación de argpirimidina a 120 h,
evalúa el balance atómico de las reacciones R4-R6 y calcula eficiencias FRET Arg -> Trp en 1QXQ.
"""

from collections import Counter
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_EXP = REPO_ROOT / "data" / "experimental"
DATA_EXT = REPO_ROOT / "data" / "external_annotations"
STRUCT_PEP = REPO_ROOT / "structures" / "peptides_and_nmr_templates"

R0_ARGPIR_A = 16.0
GLYCOX_FORMULAS = {
    "R4": ({"C8H17N5O2": 1, "C3H4O2": 1}, {"C11H19N5O3": 1, "H2O": 1}),
    "R5": ({"C8H17N5O2": 1, "C3H4O2": 2}, {"C13H21N5O3": 1, "CH2O2": 1, "H2O": 1}),
    "R6": ({"C8H17N3O2": 2, "C2H2O2": 2}, {"C19H33N6O4": 1, "CHO2": 1, "H2O": 2}),
}


def parse_formula(formula: str) -> Counter:
    counts = Counter()
    for elem, num in re.findall(r"(Cl|[A-Z][a-z]?)(\d*)", formula):
        counts[elem] += int(num) if num else 1
    return counts


def evaluate_glycation_stoichiometry() -> dict:
    df_csv = pd.read_csv(DATA_EXT / "reaction_stoichiometry_prochirality_R1_R6.csv")
    balances = {}
    for rxn, (reactants, products) in GLYCOX_FORMULAS.items():
        r_sum, p_sum = Counter(), Counter()
        for f, coef in reactants.items():
            for e, c in parse_formula(f).items():
                r_sum[e] += c * coef
        for f, coef in products.items():
            for e, c in parse_formula(f).items():
                p_sum[e] += c * coef
        delta = {e: p_sum.get(e, 0) - r_sum.get(e, 0) for e in set(r_sum) | set(p_sum)}
        assert all(v == 0 for v in delta.values()), f"Desbalance elemental en {rxn}: {delta}"
        balances[rxn] = "Delta = 0"
    return {"n_reactions_csv": len(df_csv), "glycation_balances": balances}


def analyze_glycoxidation_kinetics() -> dict:
    df = pd.read_csv(DATA_EXP / "glycoxidation_kinetics_0_120h.csv")
    ols_rates = {}
    for tr, sub in df.groupby("Tratamiento"):
        slope, _, r_val, _, _ = stats.linregress(sub["Tiempo_h"], sub["Argpir_320_385_Media"])
        t120 = sub[sub["Tiempo_h"] == 120.0].iloc[0]
        ols_rates[tr] = {
            "argpir_120h_RFU": round(float(t120["Argpir_320_385_Media"]), 1),
            "slope_RFU_per_h": round(float(slope), 2),
            "R2": round(float(r_val ** 2), 3),
        }

    blank_120 = 1205.3333333333333
    rep_120 = {
        "Control": np.array([2092.0, 2078.0, 2183.0]) - blank_120,
        "Glucosa": np.array([1834.0, 2152.0, 2750.0]) - blank_120,
        "Glioxal": np.array([2912.0, 2661.0, 2627.0]) - blank_120,
        "MGO": np.array([5577.0, 4824.0, 4662.0]) - blank_120,
    }
    f_stat, p_anova = stats.f_oneway(*rep_120.values())
    tukey = stats.tukey_hsd(*rep_120.values())
    return {
        "ols_rates": ols_rates,
        "ANOVA_argpir_120h_F": round(float(f_stat), 2),
        "ANOVA_argpir_120h_p": float(p_anova),
        "Tukey_MGO_vs_Control_p": float(tukey.pvalue[0, 3]),
    }


def _parse_pdb_models(pdb_path: Path) -> list[list]:
    models, current = [], []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL"):
            current = []
        elif line.startswith(("ATOM  ", "HETATM")):
            resname = line[17:20].strip()
            resseq = int(line[22:26].strip())
            atomname = line[12:16].strip()
            elem = line[76:78].strip() or atomname[0]
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            current.append((resseq, resname, atomname, elem, xyz))
        elif line.startswith("ENDMDL") and current:
            models.append(current)
            current = []
    if current:
        models.append(current)
    return models


def compute_fret_network() -> dict:
    models_1qxq = _parse_pdb_models(STRUCT_PEP / "1QXQ_NMR_reference_CP11.pdb")
    native_atoms = _parse_pdb_models(STRUCT_PEP / "Omiganan_Native_minimized.pdb")[0]
    bb = {"N", "CA", "C", "O", "H", "HA", "HN", "H1", "H2", "H3"}

    def sidechain_heavy(atoms, resnum):
        return np.array([a[4] for a in atoms if a[0] == resnum and a[3] != "H" and a[2] not in bb])

    arg_fret = {}
    for ap in (3, 10, 11):
        ac = sidechain_heavy(native_atoms, ap)
        min_d = min(
            float(np.linalg.norm(ac[:, None, :] - sidechain_heavy(native_atoms, wp)[None, :, :], axis=2).min())
            for wp in (4, 6, 7, 9)
        )
        arg_fret[f"Arg{ap}"] = {
            "min_heavy_dist_A": round(min_d, 2),
            "E_FRET_pct": round(100.0 / (1.0 + (min_d / R0_ARGPIR_A) ** 6), 1),
        }
    return {"n_models_1qxq": len(models_1qxq), "native_arg_trp_fret": arg_fret}


def run(render_figures: bool = True) -> dict:
    del render_figures
    stoich = evaluate_glycation_stoichiometry()
    kinetics = analyze_glycoxidation_kinetics()
    fret = compute_fret_network()
    print(
        f"[02] Glicoxidación 120 h: ANOVA Argpir F = {kinetics['ANOVA_argpir_120h_F']}, "
        f"p = {kinetics['ANOVA_argpir_120h_p']:.2e}; R4-R6 Delta átomos = 0"
    )
    return {"stoichiometry": stoich, "kinetics": kinetics, "fret": fret}


if __name__ == "__main__":
    run()
