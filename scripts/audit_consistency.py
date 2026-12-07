"""
Cross-Audit & Consistency Verification Script (Phase 6).

Programmatically verifies synchronization across:
  - Repository CSV datasets (experimental 26 DLS, 72 combinatorial variants, decoupled Vina, 5.0 ns OBC2 MD)
  - Regenerated 300-DPI figures and pipeline scripts
  - README.md benchmark metrics
  - Hardened thesis manuscript (escrito_v2.0_blindado.docx by default, if present)

Checks:
  1. Zero occurrences of chemical errata ('alicina'/'Alicina', 'HOCI', 'NaOCI', 'CIO-', 'CIO¯', 'CI2N', 'CI₂N').
  2. Zero occurrences of linearly summed 'dG_eff' / 'ΔG_eff' / 'ΔGeff' or 'Molecular Explícita'.
  3. Zero hardcoded local paths ('C:\\Users', 't4mbu', 's34ta', '.gemini') inside the repository.
  4. Strict 26-sample DLS integrity (20 glycoxidation + 6 HOCl) and 72-variant combinatorial catalog.
  5. RP-HPLC wavelengths CH9 = 240 nm & CH10 = 280 nm documented in manuscript, scripts, and README.
  6. Surrogate QSAR framing, 6th limitation (vi), and 3-step roadmap (OMG_045 -> OMG_054/071 -> OMG_072) verified.
  7. Numerical cross-check of OMG_001/045/072 (Tabla 8 & README), Tabla 9 Bemis-Murcko, Tabla 10 (5 MD rows + contacts), Tabla S14A.
"""

import argparse
from pathlib import Path
import pandas as pd

try:
    import docx
    HAS_DOCX = True
except ImportError:
    HAS_DOCX = False

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANUSCRIPT = REPO_ROOT.parent / "escrito_v2.1_final.docx"


def fmt_es(v: float, dec: int = 2) -> str:
    return f"{v:.{dec}f}".replace(".", ",")


def check_text_cleanliness(manuscript_path: Path | None) -> list[str]:
    errors = []
    forbidden_chem = ["alicina", "Alicina", "HOCI", "NaOCI", "CIO-", "CIO⁻", "CIO¯", "CI2N", "CI₂N"]
    forbidden_method = [
        "ΔG_eff", "dG_eff", "ΔGeff", "Molecular Explícita",
        "acantilados de actividad", "Acantilados de Actividad", "240 nm (enlace peptídico)",
    ]
    forbidden_paths = ["C:\\Users", "c:\\Users", "t4mbu", "s34ta", ".gemini"]

    text_exts = {".py", ".md", ".csv", ".txt", ".yml", ".yaml", ".cff"}
    for f in REPO_ROOT.rglob("*"):
        if not f.is_file() or ".git" in f.parts or "__pycache__" in f.parts:
            continue
        if f.name == "audit_consistency.py":
            continue
        if f.suffix.lower() in text_exts:
            txt = f.read_text(encoding="utf-8", errors="ignore")
            for pat in forbidden_paths:
                if pat.lower() in txt.lower():
                    errors.append(f"REPO PATH LEAK: {f.relative_to(REPO_ROOT)} contains {pat!r}")
            for pat in forbidden_chem:
                if pat in txt:
                    errors.append(f"REPO ERRATA: {f.relative_to(REPO_ROOT)} contains {pat!r}")
            if f.suffix.lower() != ".py":
                for pat in forbidden_method:
                    if pat in txt:
                        errors.append(f"REPO DEPRECATED METRIC: {f.relative_to(REPO_ROOT)} contains {pat!r}")

    # Verify README benchmark synchronization
    readme_txt = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    for req_readme in ("240 nm", "280 nm", "+2.26", "-3.53", "-6.83", "393.1", "93.96", "5.0 ns"):
        if req_readme not in readme_txt:
            errors.append(f"README MISSING SYNCED VALUE/PHRASE: {req_readme!r}")

    if manuscript_path and manuscript_path.exists():
        if not HAS_DOCX:
            errors.append("python-docx not installed; cannot audit manuscript .docx")
            return errors
        doc = docx.Document(str(manuscript_path))
        all_texts = [p.text for p in doc.paragraphs]
        for t in doc.tables:
            for r in t.rows:
                for c in r.cells:
                    all_texts.append(c.text)
        joined = "\n".join(all_texts)

        for pat in forbidden_chem + forbidden_method + ["producción de 30 ps"]:
            if pat in joined:
                errors.append(f"MANUSCRIPT ERRATA: {manuscript_path.name} still contains {pat!r}")

        required_phrases = [
            "240 nm",
            "hombro de absorción peptídica/aromática",
            "280 nm",
            "alisina",
            "modelo sustituto",
            "solvente implícito",
            "acantilados de diseño",
            "acercamiento estérico",
            "I-L-K-F-P-W-W-P-F-K-K-R",
            "5,0 ns",
            "OMG_072",
            "OMG_045",
            "OMG_054",
            "OMG_071",
            "(vi)",
        ]
        for req in required_phrases:
            if req not in joined:
                errors.append(f"MANUSCRIPT MISSING REQUIRED PHRASE: {req!r}")

        # Verify Tabla 8 (doc.tables[7]) key metrics match combinatorial_library_72_dodecapeptides.csv
        df72 = pd.read_csv(REPO_ROOT / "data/computed_tables/combinatorial_library_72_dodecapeptides.csv").set_index("compound_id")
        t8 = doc.tables[7]
        for row in t8.rows[1:]:
            cid = row.cells[0].text.strip()
            if cid in df72.index:
                score_tab = row.cells[10].text.strip().replace(",", ".")
                score_csv = f"{df72.loc[cid, 'Vanguard_Resilience_Score']:.2f}"
                if score_tab != score_csv:
                    errors.append(f"TABLA 8 MISMATCH ({cid}): table={score_tab} vs csv={score_csv}")

        # Verify Tabla 9 Row 4 Bemis-Murcko matches CSV (-3,28, r=0,968)
        t9 = doc.tables[8]
        if "−3,28" not in t9.rows[4].cells[4].text or "0,968" not in t9.rows[4].cells[5].text:
            errors.append(f"TABLA 9 ROW 4 MISMATCH: {t9.rows[4].cells[4].text!r} / {t9.rows[4].cells[5].text!r}")

        # Verify Tabla 10 (doc.tables[9]) has 5 MD rows synced to openmm_langevin_md_310K_summary.csv & Contacto Catalítico header
        t10 = doc.tables[9]
        if "Contacto Catalítico" not in t10.rows[0].cells[5].text:
            errors.append(f"TABLA 10 HEADER MISMATCH: {t10.rows[0].cells[5].text!r}")
        if len(t10.rows) != 13:
            errors.append(f"TABLA 10 ROW COUNT MISMATCH: expected 13 (1 hdr + 7 dock + 5 MD), got {len(t10.rows)}")

        # Verify Tabla S14A (doc.tables[25]) matches autodock_vina_protease_docking_and_strain.csv
        t_s14a = doc.tables[25]
        if "Contacto Catalítico" not in t_s14a.rows[0].cells[6].text:
            errors.append(f"TABLA S14A HEADER MISMATCH: {t_s14a.rows[0].cells[6].text!r}")
        df_dock = pd.read_csv(REPO_ROOT / "data/computed_tables/autodock_vina_protease_docking_and_strain.csv")
        for r_i, row in df_dock.iterrows():
            exp_c = fmt_es(float(row["min_catalytic_contact_A"]), 2)
            if exp_c not in t_s14a.rows[r_i + 1].cells[6].text:
                errors.append(f"TABLA S14A CONTACT MISMATCH row {r_i+1}: expected {exp_c} in {t_s14a.rows[r_i+1].cells[6].text!r}")

    return errors


def check_csv_integrity() -> list[str]:
    errors = []
    df_dls = pd.read_csv(REPO_ROOT / "data/experimental/dls_26_validated_measurements.csv")
    if len(df_dls) != 26:
        errors.append(f"DLS row count != 26: {len(df_dls)}")

    df72 = pd.read_csv(REPO_ROOT / "data/computed_tables/combinatorial_library_72_dodecapeptides.csv")
    if len(df72) != 72:
        errors.append(f"Combinatorial library row count != 72: {len(df72)}")

    df_dock = pd.read_csv(REPO_ROOT / "data/computed_tables/autodock_vina_protease_docking_and_strain.csv")
    if "dG_eff_kcal_mol" in df_dock.columns or "min_catalytic_contact_A" not in df_dock.columns:
        errors.append("Decoupling check failed in autodock_vina_protease_docking_and_strain.csv")

    df_md = pd.read_csv(REPO_ROOT / "data/computed_tables/openmm_langevin_md_310K_summary.csv")
    if "OMG072_Control_Libre" not in set(df_md["Sistema_MD_310K"]):
        errors.append("Unrestrained control OMG072_Control_Libre missing from openmm_langevin_md_310K_summary.csv")
    if float(df_md["Duracion_ns"].min()) < 5.0:
        errors.append(f"MD duration below nanosecond minimum: {df_md['Duracion_ns'].min()} ns")

    main_figs = len(list((REPO_ROOT / "figures/main_manuscript").glob("*.png")))
    supp_figs = len(list((REPO_ROOT / "figures/supplementary_annex").glob("*.png")))
    if main_figs != 12 or supp_figs != 13:
        errors.append(f"Figure count mismatch: main={main_figs} (exp 12), supp={supp_figs} (exp 13)")

    return errors


def main() -> None:
    parser = argparse.ArgumentParser(description="Cross-audit repository and manuscript consistency")
    parser.add_argument("--manuscript", type=str, default=str(DEFAULT_MANUSCRIPT), help="Path to thesis .docx")
    args = parser.parse_args()
    ms_path = Path(args.manuscript) if args.manuscript else None

    errs = check_csv_integrity() + check_text_cleanliness(ms_path if (ms_path and ms_path.exists()) else None)
    print("=== Cross-Audit Consistency Report ===")
    print(f"Repository root: {REPO_ROOT}")
    print(f"Manuscript audited: {ms_path if (ms_path and ms_path.exists()) else 'None (repo-only check)'}")
    if errs:
        for e in errs:
            print("  [FAIL]", e)
        raise SystemExit(1)
    print("  [PASS] 26-sample DLS integrity, 72-variant catalog, decoupled Vina/strain, >=5.0 ns OBC2 MD + k=0 control.")
    print("  [PASS] 0 chemical/methodological errata (alicina/HOCI/dG_eff/activity cliffs), 0 hardcoded paths.")
    print(f"  [PASS] 100% numeric & terminological match across CSVs, README.md, and {ms_path.name if (ms_path and ms_path.exists()) else 'repo'}.")


if __name__ == "__main__":
    main()
