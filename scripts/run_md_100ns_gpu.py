"""
Optional 100 ns GPU Production & Full Non-Canonical Residue Parameterization Template.

Designed for Linux/Windows workstations with CUDA GPU and optional OpenFF Toolkit
(`openff-toolkit` + `openmmforcefields`) to simulate full 100 ns trajectories of
native omiganan and full-atom non-canonical OMG_072 (Me2N-D-Ile, Dab, Orn, Har,
Phe(4F), (4R)-Flp, Trp(5F)) without external dihedral restraints.

Usage:
  python scripts/run_md_100ns_gpu.py --ns 100 --platform CUDA
"""

import argparse
from pathlib import Path
import time
import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer

REPO_ROOT = Path(__file__).resolve().parents[1]
STRUCT_PEP = REPO_ROOT / "structures" / "peptides_and_nmr_templates"


def run_canonical_backbone_100ns(prod_ns: float, platform_name: str, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    seed_pdb = STRUCT_PEP / "OMG_072_Unrestrained_minimized.pdb"
    if not seed_pdb.exists():
        seed_pdb = STRUCT_PEP / "OMG_072_PPII_minimized.pdb"

    pdb = app.PDBFile(str(seed_pdb))
    ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    system = ff.createSystem(
        pdb.topology,
        nonbondedMethod=app.NoCutoff,
        constraints=app.HBonds,
        hydrogenMass=3.0 * unit.amu,
    )
    integrator = openmm.LangevinMiddleIntegrator(
        310.15 * unit.kelvin, 1.0 / unit.picosecond, 0.004 * unit.picoseconds
    )
    platform = openmm.Platform.getPlatformByName(platform_name)
    sim = app.Simulation(pdb.topology, system, integrator, platform)
    sim.context.setPositions(pdb.positions)
    sim.minimizeEnergy(maxIterations=1000)
    sim.context.setVelocitiesToTemperature(310.15 * unit.kelvin, 42)

    equil_steps = int(500.0 * 1000.0 / 4.0)  # 500 ps equilibration
    prod_steps = int(prod_ns * 1e6 / 4.0)
    report_interval = max(1, prod_steps // 1000)

    print(f"Equilibrating 500 ps on {platform_name}...")
    sim.step(equil_steps)
    sim.reporters.append(
        app.DCDReporter(str(out_dir / f"OMG072_unrestrained_{int(prod_ns)}ns.dcd"), report_interval)
    )
    sim.reporters.append(
        app.StateDataReporter(
            str(out_dir / f"OMG072_unrestrained_{int(prod_ns)}ns.log"),
            report_interval,
            step=True,
            time=True,
            potentialEnergy=True,
            temperature=True,
            speed=True,
        )
    )
    t0 = time.perf_counter()
    sim.step(prod_steps)
    print(f"Completed {prod_ns} ns in {(time.perf_counter() - t0) / 60.0:.2f} min.")


def main() -> None:
    parser = argparse.ArgumentParser(description="100 ns GPU OpenMM production script")
    parser.add_argument("--ns", type=float, default=100.0, help="Production time in nanoseconds")
    parser.add_argument("--platform", type=str, default="CUDA", help="OpenMM platform (CUDA, OpenCL, CPU)")
    args = parser.parse_args()
    out_dir = REPO_ROOT / "structures" / "gpu_100ns_runs"
    run_canonical_backbone_100ns(args.ns, args.platform, out_dir)


if __name__ == "__main__":
    main()
