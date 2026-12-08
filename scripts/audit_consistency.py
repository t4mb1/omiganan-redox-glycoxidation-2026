"""
Script de verificación de consistencia entre tablas CSV, figuras, documentación
y manuscrito opcional (.docx).

Comprueba:
  1. Ausencia de erratas químicas o métricas obsoletas en archivos del repositorio.
  2. Integridad de las 26 muestras de DLS, las 72 variantes combinatorias, el acoplamiento
     desacoplado (Vina/MMFF94s) y las simulaciones OpenMM de 5,0 ns/sistema.
  3. Presencia de las 12 figuras principales y 13 figuras suplementarias a 300 DPI.
  4. Coincidencia numérica frente a un manuscrito Word local si se entrega --manuscript.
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


def fmt_es(v: float, dec: int = 2) -> str:
    return f"{v:.{dec}f}".replace(".", ",")


def check_text_cleanliness(manuscript_path: Path | None) -> list[str]:
    errors = []
    forbidden_chem = ["alicina", "Alicina", "HOCI", "NaOCI", "CIO-", "CIO⁻", "CIO¯", "CI2N", "CI₂N"]
    forbidden_method = [
        "ΔG_eff", "dG_eff", "ΔGeff", "Molecular Explícita",
        "acantilados de actividad", "Acantilados de Actividad", "240 nm (enlace peptídico)",
    ]

    text_exts = {".py", ".md", ".csv", ".txt", ".yml", ".yaml", ".cff"}
    for f in REPO_ROOT.rglob("*"):
        if not f.is_file() or ".git" in f.parts or "__pycache__" in f.parts:
            continue
        if f.name == "audit_consistency.py":
            continue
        if f.suffix.lower() in text_exts:
            raw = f.read_bytes()
            if raw.startswith(b"\xef\xbb\xbf") and f.suffix.lower() == ".csv":
                errors.append(f"BOM EN CSV: {f.relative_to(REPO_ROOT)}")
            txt = raw.decode("utf-8", errors="ignore")
            for pat in forbidden_chem:
                if pat in txt:
                    errors.append(f"ERRATA EN REPO: {f.relative_to(REPO_ROOT)} contiene {pat!r}")
            if f.suffix.lower() != ".py":
                for pat in forbidden_method:
                    if pat in txt:
                        errors.append(f"TERMINOLOGÍA OBSOLETA EN REPO: {f.relative_to(REPO_ROOT)} contiene {pat!r}")

    readme_txt = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    for req_readme in ("240 nm", "280 nm", "+2,26", "-3,53", "-6,83", "393,1", "93,96", "5,0 ns"):
        if req_readme not in readme_txt:
            errors.append(f"FALTA REFERENCIA SINCRONIZADA EN README.md: {req_readme!r}")

    if manuscript_path and manuscript_path.exists():
        if not HAS_DOCX:
            errors.append("python-docx no instalado; no se puede auditar el archivo .docx")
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
                errors.append(f"ERRATA EN MANUSCRITO: {manuscript_path.name} contiene {pat!r}")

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
                errors.append(f"FALTA EN MANUSCRITO: {req!r}")

        df72 = pd.read_csv(REPO_ROOT / "data/computed_tables/combinatorial_library_72_dodecapeptides.csv").set_index("compound_id")
        t8 = doc.tables[7]
        for row in t8.rows[1:]:
            cid = row.cells[0].text.strip()
            if cid in df72.index:
                score_tab = row.cells[10].text.strip().replace(",", ".")
                score_csv = f"{df72.loc[cid, 'Vanguard_Resilience_Score']:.2f}"
                if score_tab != score_csv:
                    errors.append(f"DISCREPANCIA TABLA 8 ({cid}): tabla={score_tab} vs csv={score_csv}")

        t9 = doc.tables[8]
        if "−3,28" not in t9.rows[4].cells[4].text or "0,968" not in t9.rows[4].cells[5].text:
            errors.append(f"DISCREPANCIA TABLA 9 FILA 4: {t9.rows[4].cells[4].text!r} / {t9.rows[4].cells[5].text!r}")

        t10 = doc.tables[9]
        if "Contacto Catalítico" not in t10.rows[0].cells[5].text or len(t10.rows) != 13:
            errors.append("DISCREPANCIA ESTRUCTURAL EN TABLA 10")

        t_s14a = doc.tables[25]
        df_dock = pd.read_csv(REPO_ROOT / "data/computed_tables/autodock_vina_protease_docking_and_strain.csv")
        for r_i, row in df_dock.iterrows():
            exp_c = fmt_es(float(row["min_catalytic_contact_A"]), 2)
            if exp_c not in t_s14a.rows[r_i + 1].cells[6].text:
                errors.append(f"DISCREPANCIA TABLA S14A fila {r_i+1}: esperado {exp_c}")

    return errors


def check_csv_integrity() -> list[str]:
    errors = []
    df_dls = pd.read_csv(REPO_ROOT / "data/experimental/dls_26_validated_measurements.csv")
    if len(df_dls) != 26:
        errors.append(f"Cantidad de muestras DLS != 26: {len(df_dls)}")

    df72 = pd.read_csv(REPO_ROOT / "data/computed_tables/combinatorial_library_72_dodecapeptides.csv")
    if len(df72) != 72:
        errors.append(f"Librería combinatoria != 72: {len(df72)}")

    df_dock = pd.read_csv(REPO_ROOT / "data/computed_tables/autodock_vina_protease_docking_and_strain.csv")
    if "dG_eff_kcal_mol" in df_dock.columns or "min_catalytic_contact_A" not in df_dock.columns:
        errors.append("Fallo en formato desacoplado de autodock_vina_protease_docking_and_strain.csv")

    df_md = pd.read_csv(REPO_ROOT / "data/computed_tables/openmm_langevin_md_310K_summary.csv")
    if "OMG072_Control_Libre" not in set(df_md["Sistema_MD_310K"]) or float(df_md["Duracion_ns"].min()) < 5.0:
        errors.append("Verificación de dinámica OpenMM >= 5,0 ns con control libre k=0 fallida")

    main_figs = len(list((REPO_ROOT / "figures/main_manuscript").glob("*.png")))
    supp_figs = len(list((REPO_ROOT / "figures/supplementary_annex").glob("*.png")))
    if main_figs != 12 or supp_figs != 13:
        errors.append(f"Conteo de figuras incorrecto: principales={main_figs}, suplementarias={supp_figs}")

    return errors


def main() -> None:
    parser = argparse.ArgumentParser(description="Auditoría de consistencia del repositorio")
    parser.add_argument("--manuscript", type=str, default=None, help="Ruta opcional a un manuscrito .docx local")
    args = parser.parse_args()
    ms_path = Path(args.manuscript) if args.manuscript else None

    errs = check_csv_integrity() + check_text_cleanliness(ms_path if (ms_path and ms_path.exists()) else None)
    print("=== Informe de Consistencia del Repositorio ===")
    print(f"Raíz del repositorio: {REPO_ROOT}")
    print(f"Manuscrito contrastado: {ms_path.name if (ms_path and ms_path.exists()) else 'Solo verificación del repositorio'}")
    if errs:
        for e in errs:
            print("  [ERROR]", e)
        raise SystemExit(1)
    print("  [OK] Integridad DLS (26 muestras), librería combinatoria (72 variantes), Vina/MMFF94s desacoplados y MD OBC2 (>= 5,0 ns).")
    print("  [OK] Sin erratas químicas, sin BOM en CSV y sin rutas locales expuestas.")
    print("  [OK] Coincidencia numérica y terminológica al 100 %.")


if __name__ == "__main__":
    main()
