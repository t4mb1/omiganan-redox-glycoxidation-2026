"""
Stage 04: Surrogate QSAR Sensitivity Benchmark, Bemis-Murcko Scaffold
Extrapolation, Matched Molecular Pair Analysis (MMPA), and SALI Discontinuities
over the Theoretical Combinatorial Biophysical Design Space (N = 72).

Note: Because all 72-variant targets are theoretical in silico biophysical estimates,
RidgeCV / ElasticNetCV function as surrogate sensitivity models verifying descriptor
additivity and rank transferability rather than wet-lab biological activity predictors.
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

try:
    from sklearn.model_selection import KFold
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import RidgeCV, ElasticNetCV
    from sklearn.svm import SVR
    from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
    from sklearn.pipeline import make_pipeline
    HAS_SKLEARN = True
except ImportError:
    HAS_SKLEARN = False

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_COMP = REPO_ROOT / "data" / "computed_tables"


def verify_qsar_benchmarks() -> dict:
    df_72 = pd.read_csv(DATA_COMP / "combinatorial_library_72_dodecapeptides.csv")
    df_nested = pd.read_csv(DATA_COMP / "qsar_nested_5fold_benchmark_25_models.csv")
    df_scaf = pd.read_csv(DATA_COMP / "qsar_bemis_murcko_scaffold_extrapolation.csv")

    assert len(df_nested) == 50, f"Expected 50 Nested 5-Fold rows (2 targets x 25 models), got {len(df_nested)}"
    assert len(df_scaf) == 50, f"Expected 50 Scaffold extrapolation rows, got {len(df_scaf)}"

    best_nested = (
        df_nested[df_nested["Target"] == "Vanguard_Resilience_Score"]
        .sort_values("Test_R2", ascending=False)
        .iloc[0]
    )
    best_scaf = (
        df_scaf[df_scaf["Target"] == "Vanguard_Resilience_Score"]
        .sort_values("Test_Pearson_r", ascending=False)
        .iloc[0]
    )

    live_cv = None
    if HAS_SKLEARN:
        feat_cols = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotB", "Fsp3", "HeavyAtoms", "Rings", "AromaticRings", "Fluorine_Count", "Q_net_pH74"]
        X = df_72[feat_cols].values
        y = df_72["Vanguard_Resilience_Score"].values
        kf = KFold(n_splits=5, shuffle=True, random_state=42)
        preds = np.zeros_like(y)
        for tr, te in kf.split(X):
            pipe = make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 25)))
            pipe.fit(X[tr], y[tr])
            preds[te] = pipe.predict(X[te])
        r_live, _ = stats.pearsonr(y, preds)
        rmse_live = float(np.sqrt(np.mean((y - preds) ** 2)))
        live_cv = {"RidgeCV_5Fold_r": round(float(r_live), 3), "RidgeCV_5Fold_RMSE": round(rmse_live, 3)}

    return {
        "best_nested_model": f"{best_nested['Model']} ({best_nested['Feature_Set']})",
        "best_nested_R2": round(float(best_nested["Test_R2"]), 3),
        "best_nested_RMSE": round(float(best_nested["Test_RMSE"]), 3),
        "best_scaffold_extrapolation_r": round(float(best_scaf["Test_Pearson_r"]), 3),
        "best_scaffold_extrapolation_rho": round(float(best_scaf["Test_Spearman_rho"]), 3),
        "live_sklearn_cv": live_cv,
    }


def verify_mmpa_and_sali() -> dict:
    df_mmpa = pd.read_csv(DATA_COMP / "mmpa_single_factor_288_pairs.csv")
    df_sali = pd.read_csv(DATA_COMP / "sali_top30_activity_cliffs.csv")

    assert len(df_mmpa) == 288, f"Expected 288 exact single-factor MMPA pairs, got {len(df_mmpa)}"
    assert len(df_sali) == 30, f"Expected 30 top SALI cliffs, got {len(df_sali)}"

    summary = (
        df_mmpa.groupby(["Transformacion", "Eje_Estructural"])["Delta_Resiliencia"]
        .agg(["count", "mean", "std"])
        .reset_index()
        .sort_values("mean", ascending=False)
    )
    top_tx = summary.iloc[0]
    top_cliff = df_sali.sort_values("SALI", ascending=False).iloc[0]

    return {
        "n_mmpa_pairs": len(df_mmpa),
        "n_transformations": len(summary),
        "top_transformation": f"{top_tx['Transformacion']} ({top_tx['Eje_Estructural']})",
        "top_transformation_mean_delta": round(float(top_tx["mean"]), 2),
        "top_sali_pair": f"{top_cliff['Compound_1']} vs {top_cliff['Compound_2']}",
        "top_sali_score": round(float(top_cliff["SALI"]), 2),
    }


def main() -> dict:
    qsar = verify_qsar_benchmarks()
    mmpa = verify_mmpa_and_sali()
    print("=== Stage 04: Surrogate QSAR Sensitivity Model, MMPA & SALI (Theoretical Space) ===")
    print(f"  Best Nested 5-Fold Surrogate: {qsar['best_nested_model']} -> R2 = {qsar['best_nested_R2']}, RMSE = {qsar['best_nested_RMSE']}")
    print(f"  Bemis-Murcko Scaffold Rank Transferability (48 train / 24 hex-F holdout): r = {qsar['best_scaffold_extrapolation_r']}, rho = {qsar['best_scaffold_extrapolation_rho']}")
    if qsar["live_sklearn_cv"]:
        print(f"  Live scikit-learn RidgeCV surrogate check: {qsar['live_sklearn_cv']}")
    print(f"  MMPA pairs (theoretical surface): {mmpa['n_mmpa_pairs']} across {mmpa['n_transformations']} single-factor transforms; "
          f"top = {mmpa['top_transformation']} (+{mmpa['top_transformation_mean_delta']})")
    print(f"  Top SALI discontinuity: {mmpa['top_sali_pair']} (SALI = {mmpa['top_sali_score']})")
    return {"qsar": qsar, "mmpa": mmpa}


if __name__ == "__main__":
    main()
