"""
Master One-Command Replication & Verification Runner.

Executes Stages 01 through 06 sequentially and validates all experimental,
chemoinformatics, QSAR/MMPA/SALI, protease docking, and 310.15 K OpenMM MD outputs
against the published thesis benchmarks.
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
    print("  Omiganan Redox & Glycoxidation Bioinformatics Pipeline (2026)")
    print("=================================================================\n")
    for mod_name in stages:
        mod = importlib.import_module(mod_name)
        mod.main()
        print()
    print("ALL VERIFICATION STAGES COMPLETED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
