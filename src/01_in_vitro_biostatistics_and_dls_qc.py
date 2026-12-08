"""
Etapa 01: Bioestadística in vitro y control de calidad DLS (26 muestras).

Verifica las métricas experimentales de los capítulos 3 y 4 de la tesis:
  1. RP-HPLC (JASCO Serie 4000, canales CH9 240 nm y CH10 280 nm): t_R ~ 37,8 min.
  2. Glicoxidación crónica (20 uM, 1:100, 0-120 h, n = 3): tasas OLS, ANOVA y Tukey HSD.
  3. Oxidación aguda por HOCl (0-60 min, n = 3): pérdida de Trp345, aparición de NFK/Kyn y CSM.
  4. Ensayo colorimétrico de cloraminas con TNB (412 nm, l = 0,6 cm, FD = 21, eps = 14.150 M^-1 cm^-1).
  5. Exponente espectral de Ångström por turbidimetría multi-longitud de onda.
  6. Auditoría estricta de las 26 muestras validadas de DLS (20 de glicoxidación + 6 de HOCl).
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_EXP = REPO_ROOT / "data" / "experimental"

# Experimental constants (Chapter 3, Sections 3.3–3.5)
TNB_EPSILON_412 = 14150.0  # M^-1 cm^-1
TNB_PATH_LENGTH_CM = 0.6   # Calibrated path length for 210 uL in 96-well plate
TNB_DILUTION_FACTOR = 21.0


def verify_rp_hplc() -> dict:
    df = pd.read_csv(DATA_EXP / "rp_hplc_chromatogram_ch9_ch10.csv")
    idx_max_ch9 = int(df["CH9_intensity"].idxmax())
    idx_max_ch10 = int(df["CH10_intensity"].idxmax())
    tr_ch9 = float(df.loc[idx_max_ch9, "retention_time_min"])
    tr_ch10 = float(df.loc[idx_max_ch10, "retention_time_min"])
    assert 37.0 <= tr_ch9 <= 38.5, f"Unexpected CH9 main peak tR: {tr_ch9}"
    return {
        "n_points": len(df),
        "tR_CH9_min": round(tr_ch9, 2),
        "tR_CH10_min": round(tr_ch10, 2),
        "CH9_max_intensity": round(float(df["CH9_intensity"].max()), 1),
    }


def analyze_glycoxidation_120h() -> dict:
    df = pd.read_csv(DATA_EXP / "glycoxidation_kinetics_0_120h.csv")
    ols_rates = {}
    for tr, sub in df.groupby("Tratamiento"):
        slope, intercept, r_val, p_val, std_err = stats.linregress(
            sub["Tiempo_h"], sub["Argpir_320_385_Media"]
        )
        t120 = sub[sub["Tiempo_h"] == 120.0].iloc[0]
        ols_rates[tr] = {
            "argpir_120h_mean_RFU": round(float(t120["Argpir_320_385_Media"]), 1),
            "argpir_120h_sd_RFU": round(float(t120["Argpir_320_385_DE"]), 1),
            "slope_RFU_per_h": round(float(slope), 2),
            "R2": round(float(r_val**2), 3),
        }

    # Exact 120 h argpyrimidine replicate measurements (20 uM peptide, n = 3, blank = 1205.3333 RFU)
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
        "Tukey_MGO_vs_Glucosa_p": float(tukey.pvalue[1, 3]),
        "Tukey_MGO_vs_Glioxal_p": float(tukey.pvalue[2, 3]),
    }


def analyze_hocl_and_angstrom() -> dict:
    df = pd.read_csv(DATA_EXP / "hocl_biphasic_oxidation_0_60min.csv")
    # Compute Angstrom turbidity / spectral slope on 60 min data across 350, 405, 500 nm
    lambdas = np.array([350.0, 405.0, 500.0])
    ln_lam = np.log(lambdas)

    slopes_60 = {}
    sub_60 = df[df["Tiempo_min"] == 60]
    for _, row in sub_60.iterrows():
        ods = np.array([row["OD350_Neto"], row["OD405_Neto"], row["OD500_Neto"]], dtype=float)
        if np.all(ods > 0.002):
            slope, _, r_val, _, _ = stats.linregress(ln_lam, np.log(ods))
            alpha = -slope
            slopes_60[row["Tratamiento"]] = {
                "angstrom_alpha": round(float(alpha), 2),
                "R2_loglog": round(float(r_val**2), 3),
                "CSM_nm": round(float(row["CSM_nm"]), 2),
                "Trp345_RFU": round(float(row["Trp_345_Media"]), 1),
            }

    # Check biphasic dark intermediate at t = 0 min, 10:1 and 50:1
    sub_0 = df[df["Tiempo_min"] == 0].set_index("Tratamiento")
    trp_0_10x = float(sub_0.loc["ClO- 10:1", "Trp_345_Media"])
    trp_0_50x = float(sub_0.loc["ClO- 50:1", "Trp_345_Media"])
    assert trp_0_10x <= 1.0 and trp_0_50x <= 1.0, "Expected immediate Trp quenching at t=0 min for 10:1 and 50:1"

    return {
        "60min_angstrom_summary": slopes_60,
        "t0_10x_Trp345": round(trp_0_10x, 2),
        "t0_50x_Trp345": round(trp_0_50x, 2),
    }


def analyze_tnb_chloramines() -> dict:
    df = pd.read_csv(DATA_EXP / "tnb_chloramine_96well_raw_a412.csv")
    # Official TNB control baseline from Row D (measured mean = 0.5898 +/- 0.0063 AU, CV = 1.07%)
    a412_blank = 0.5898333333333333
    conv_factor = (TNB_DILUTION_FACTOR * 1e6) / (2.0 * TNB_EPSILON_412 * TNB_PATH_LENGTH_CM)

    results = {}
    for col in ["Lys_1:1", "Lys_1:10", "Lys_1:20", "Lys_1:50", "Omi_1:1", "Omi_1:10", "Omi_1:20", "Omi_1:50"]:
        conc = np.maximum(0.0, (a412_blank - df[col].values[:3]) * conv_factor)
        results[col] = {
            "mean_uM": round(float(conc.mean()), 1),
            "sd_uM": round(float(conc.std(ddof=1)), 1),
            "raw_conc_uM": conc,
        }

    # Direct comparison L-Lysine vs Omiganan at 1:20 (raw difference preserves statistical test scale)
    lys_20 = (a412_blank - df["Lys_1:20"].values[:3]) * conv_factor
    omi_20 = (a412_blank - df["Omi_1:20"].values[:3]) * conv_factor
    t_stat, p_val = stats.ttest_ind(lys_20, omi_20, equal_var=True)

    return {
        "blank_A412": round(a412_blank, 4),
        "conditions": {k: {"mean_uM": v["mean_uM"], "sd_uM": v["sd_uM"]} for k, v in results.items()},
        "t_test_1_to_20_t": round(float(t_stat), 2),
        "t_test_1_to_20_p": float(p_val),
    }


def audit_dls_26_samples() -> dict:
    df = pd.read_csv(DATA_EXP / "dls_26_validated_measurements.csv")
    if len(df) != 26:
        raise RuntimeError(f"DLS integrity check failed: expected 26 samples, got {len(df)}")

    glyc = df[df["Ensayo_Experimental"].str.contains("Glicoxidación")]
    hocl = df[df["Ensayo_Experimental"].str.contains("HOCl")]
    assert len(glyc) == 20 and len(hocl) == 6, (
        f"Expected 20 glycoxidation + 6 HOCl samples, got {len(glyc)} + {len(hocl)}"
    )

    # Glycoxidation DCR fold-change at 120 h relative to Control 120 h
    g120 = glyc[glyc["Tiempo_h"] == 120].set_index("Agente")["DerivedCountRate_kcps"]
    glx_fold = float(g120["Glioxal"] / g120["Control"])

    # HOCl 1:50 intensity-weighted Z-average and PDI across 0, 2, 24 h
    h50 = hocl[hocl["Relacion_Molar"] == "1:50"].sort_values("Tiempo_h")

    return {
        "total_dls_samples": len(df),
        "glycoxidation_n": len(glyc),
        "hocl_n": len(hocl),
        "glycoxidation_120h_DCR_kcps": {k: round(float(v), 2) for k, v in g120.items()},
        "glyoxal_fold_vs_control_120h": round(glx_fold, 1),
        "hocl_1_50_z_avg_nm": [round(float(x), 1) for x in h50["Z_Avg_nm"].tolist()],
        "hocl_1_50_pdi": [round(float(x), 3) for x in h50["PDI"].tolist()],
    }


def main() -> dict:
    hplc = verify_rp_hplc()
    glyc = analyze_glycoxidation_120h()
    hocl = analyze_hocl_and_angstrom()
    tnb = analyze_tnb_chloramines()
    dls = audit_dls_26_samples()

    print("=== Etapa 01: Bioestadística in vitro y control de calidad DLS (26 muestras) ===")
    print(f"  RP-HPLC pico principal: CH9 (240 nm) = {hplc['tR_CH9_min']} min, CH10 (280 nm) = {hplc['tR_CH10_min']} min")
    print(f"  Glicoxidación ANOVA (120 h argpirimidina): F = {glyc['ANOVA_argpir_120h_F']}, p = {glyc['ANOVA_argpir_120h_p']:.2e}")
    print(f"  Tukey HSD MGO vs Control: p = {glyc['Tukey_MGO_vs_Control_p']:.4f}")
    print(f"  Cloraminas TNB (1:20 Lisina vs Omiganán): Lisina = {tnb['conditions']['Lys_1:20']['mean_uM']} uM, "
          f"Omiganán = {tnb['conditions']['Omi_1:20']['mean_uM']} uM, t = {tnb['t_test_1_to_20_t']}, p = {tnb['t_test_1_to_20_p']:.2e}")
    print(f"  Cloraminas TNB (1:50 Omiganán): {tnb['conditions']['Omi_1:50']['mean_uM']} +/- {tnb['conditions']['Omi_1:50']['sd_uM']} uM eq.")
    print(f"  Auditoría DLS: {dls['total_dls_samples']} muestras ({dls['glycoxidation_n']} glicoxidación, {dls['hocl_n']} HOCl)")
    print(f"  Razón DCR glioxal a 120 h vs Control: {dls['glyoxal_fold_vs_control_120h']}x")
    print(f"  Agregados Mie HOCl 1:50: Z-Avg = {dls['hocl_1_50_z_avg_nm']} nm, PDI = {dls['hocl_1_50_pdi']}")
    return {"hplc": hplc, "glycoxidation": glyc, "hocl": hocl, "tnb": tnb, "dls": dls}


if __name__ == "__main__":
    main()
