"""
Orquestador reproducible del flujo analítico y computacional sobre omiganán.

Permite ejecutar todos los análisis experimentales y modelos biofísicos en modo
rápido (--only-fast, por defecto) o integrando las simulaciones de dinámica molecular (--include-md).
"""

import argparse
import importlib
from pathlib import Path
import sys

SRC_DIR = Path(__file__).resolve().parent / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


def main() -> None:
    parser = argparse.ArgumentParser(description="Flujo científico Omiganán (2026)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--only-fast", action="store_true", help="Ejecuta análisis y figuras usando trayectorias MD precalculadas (por defecto)")
    mode.add_argument("--include-md", action="store_true", help="Ejecuta la simulación completa de dinámica molecular OpenMM además del análisis")
    parser.add_argument("--md-ns", type=float, default=5.0, help="Duración por sistema en ns cuando se usa --include-md")
    parser.add_argument("--md-platform", type=str, default="auto", help="Plataforma OpenMM (auto, CUDA, OpenCL, CPU)")
    parser.add_argument("--no-figures", action="store_true", help="Omite el renderizado de figuras PNG")
    args = parser.parse_args()

    render = not args.no_figures
    modules = [
        "01_caracterizacion_hplc_ms",
        "02_cinetica_glicoxidacion",
        "03_oxidacion_hocl_cloraminas",
        "04_turbidimetria_dls",
        "05_libreria_peptidomimetica_qsar",
        "06_acoplamiento_proteasas",
    ]
    print("Flujo analítico y computacional: Remodelamiento oxidativo y glicoxidativo del omiganán")
    for mod_name in modules:
        mod = importlib.import_module(mod_name)
        mod.run(render_figures=render)

    md_mod = importlib.import_module("07_dinamica_molecular")
    md_mod.run(
        render_figures=render,
        simulate_md=args.include_md,
        prod_ns=args.md_ns,
        platform_name=args.md_platform,
    )
    print("Ejecución completada.")


if __name__ == "__main__":
    main()
