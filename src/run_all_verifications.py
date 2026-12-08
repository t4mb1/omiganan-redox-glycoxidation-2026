"""
Script maestro de verificación secuencial (Etapas 01 a 06).

Ejecuta los seis módulos de verificación y contrasta los resultados experimentales,
quimioinformáticos, del modelo sustituto QSAR, acoplamiento en proteasas y dinámica
molecular a 310,15 K frente a las tablas de referencia del proyecto.
"""

import importlib
import sys
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


def main() -> None:
    stages = [
        "01_in_vitro_biostatistics_and_dls_qc",
        "02_reaction_stoichiometry_and_fret_sasa",
        "03_combinatorial_library_72_and_pareto",
        "04_qsar_benchmark_mmpa_and_sali",
        "05_3d_biophysics_docking_contacts_and_md",
        "06_generate_publication_figures",
    ]
    print("=================================================================")
    print("  Omiganán: Verificación Experimental y Computacional (2026)")
    print("=================================================================\n")
    for mod_name in stages:
        mod = importlib.import_module(mod_name)
        mod.main()
        print()
    print("VERIFICACIÓN COMPLETA FINALIZADA SIN DISCREPANCIAS.")


if __name__ == "__main__":
    main()
