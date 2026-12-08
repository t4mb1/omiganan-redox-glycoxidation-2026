"""
Turbidimetría espectral de Ångström y dispersión dinámica de luz (DLS).

Calcula los exponentes de dispersión óptica (350, 405, 500 nm) tras 60 min con HOCl
y procesa el conjunto validado de 26 mediciones de DLS a 20 uM (glicoxidación y HOCl).
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_EXP = REPO_ROOT / "data" / "experimental"


def compute_angstrom_exponents() -> dict:
    df = pd.read_csv(DATA_EXP / "hocl_biphasic_oxidation_0_60min.csv")
    ln_lam = np.log(np.array([350.0, 405.0, 500.0]))
    slopes_60 = {}
    for _, row in df[df["Tiempo_min"] == 60].iterrows():
        ods = np.array([row["OD350_Neto"], row["OD405_Neto"], row["OD500_Neto"]], dtype=float)
        if np.all(ods > 0.002):
            slope, _, r_val, _, _ = stats.linregress(ln_lam, np.log(ods))
            slopes_60[row["Tratamiento"]] = {
                "angstrom_alpha": round(float(-slope), 2),
                "R2_loglog": round(float(r_val ** 2), 3),
            }
    return slopes_60


def analyze_dls_series() -> dict:
    df = pd.read_csv(DATA_EXP / "dls_26_validated_measurements.csv")
    assert len(df) == 26, f"Se esperaban 26 mediciones de DLS; se encontraron {len(df)}"
    glyc = df[df["Ensayo_Experimental"].str.contains("Glicoxidación")]
    hocl = df[df["Ensayo_Experimental"].str.contains("HOCl")]

    g120 = glyc[glyc["Tiempo_h"] == 120].set_index("Agente")["DerivedCountRate_kcps"]
    glx_fold = float(g120["Glioxal"] / g120["Control"])
    h50 = hocl[hocl["Relacion_Molar"] == "1:50"].sort_values("Tiempo_h")

    return {
        "n_total": len(df),
        "n_glycoxidation": len(glyc),
        "n_hocl": len(hocl),
        "glyoxal_dcr_fold_120h_vs_ctrl": round(glx_fold, 1),
        "hocl_1_50_z_avg_nm": [round(float(x), 1) for x in h50["Z_Avg_nm"].tolist()],
        "hocl_1_50_pdi": [round(float(x), 3) for x in h50["PDI"].tolist()],
    }


def run(render_figures: bool = True) -> dict:
    del render_figures
    angstrom = compute_angstrom_exponents()
    dls = analyze_dls_series()
    print(
        f"[04] Turbidimetría y DLS ({dls['n_total']} mediciones): "
        f"Glioxal 120 h = {dls['glyoxal_dcr_fold_120h_vs_ctrl']}x vs Control; "
        f"HOCl 1:50 Z-Avg = {dls['hocl_1_50_z_avg_nm']} nm (PDI = {dls['hocl_1_50_pdi']})"
    )
    return {"angstrom_60min": angstrom, "dls": dls}


if __name__ == "__main__":
    run()
