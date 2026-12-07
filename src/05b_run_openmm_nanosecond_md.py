"""
Stage 05B: Nanosecond-Scale Langevin Molecular Dynamics in Implicit Solvent (OpenMM Amber14 / OBC2, 310.15 K).

Executes 5.0 ns production MD per system (25.0 ns aggregate across 5 peptide models; dt = 4.0 fs
with Hydrogen Mass Repartitioning m_H = 1.5 amu, constraints = HBonds) after CPU-based 1,000-step
energy minimization and 100 ps OpenCL equilibration at 310.15 K. To maximize GPU occupancy on
OpenCL while guaranteeing mathematically zero inter-chain coupling, the 5 minimized peptides are
evaluated simultaneously separated by 200.0 nm (2,000 A) along X under CutoffNonPeriodic (r_cut = 6.0 nm,
exceeding the < 4.2 nm maximum span of any 12-mer) with flat-bottom localization restraints (r > 30 nm, F=0 inside).

Five evaluated systems eliminate circularity on Flp5/Flp8:
  1. Omiganan_Nativo           (I-L-R-W-P-W-W-P-W-R-R-K, unrestrained)
  2. Omiganan_Oxidado_HOCl     (I-L-R-Q-P-E-Q-P-E-R-R-N polar ring-opened NFK/Kyn surrogate, unrestrained)
  3. Variante3_Tesis           (I-L-K-F-P-W-W-P-F-K-R-R, unrestrained)
  4. OMG072_Control_Libre      (I-L-K-F-P-W-W-P-F-K-K-R, 100% unrestrained k = 0 control)
  5. OMG072_Vanguard_PPII      (same backbone + Flp5/Flp8 PPII model k = 35 kJ/mol/rad^2 at psi0 = 145 deg)

Also regenerates Figure S12 ("Trayectorias de Dinámica Molecular de Langevin en Solvente Implícito (Amber14 / OBC2) a 310,15 K")
and updates structures/, openmm_langevin_md_310K_summary.csv, and time-series/RMSF CSVs.
"""

from pathlib import Path
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import openmm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer

REPO_ROOT = Path(__file__).resolve().parents[1]
STRUCT_PEP = REPO_ROOT / "structures" / "peptides_and_nmr_templates"
STRUCT_MD = REPO_ROOT / "structures" / "openmm_trajectories_310K"
DATA_COMP = REPO_ROOT / "data" / "computed_tables"
FIG_SUPP = REPO_ROOT / "figures" / "supplementary_annex"

SRC_1QXQ = STRUCT_PEP / "1QXQ_NMR_reference_CP11.pdb"

DT_FS = 4.0
HMR_MASS_AMU = 1.5
EQUIL_PS = 100.0
PROD_NS = 5.0
N_FRAMES = 100  # 1 frame every 0.05 ns (50 ps)
CHAIN_SPACING_NM = 200.0


def fmt_es(v: float, dec: int = 1) -> str:
    return f"{v:.{dec}f}".replace(".", ",")


def select_production_platform() -> tuple[openmm.Platform, dict]:
    names = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    if "CUDA" in names:
        return openmm.Platform.getPlatformByName("CUDA"), {"Precision": "single"}
    if "OpenCL" in names:
        return openmm.Platform.getPlatformByName("OpenCL"), {"Precision": "single"}
    if "CPU" in names:
        return openmm.Platform.getPlatformByName("CPU"), {}
    return openmm.Platform.getPlatform(0), {}


def extract_12mer_seed(out_pdb: Path) -> None:
    lines = []
    in_m1 = False
    for line in SRC_1QXQ.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True):
        if line.startswith("MODEL") and line.split()[1] == "1":
            in_m1 = True
            continue
        if line.startswith("ENDMDL") and in_m1:
            break
        if in_m1 and line.startswith("ATOM"):
            resseq = int(line[22:26].strip())
            if 1 <= resseq <= 12:
                lines.append(line)
    lines.append("END\n")
    out_pdb.write_text("".join(lines), encoding="utf-8")


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> tuple[float, np.ndarray]:
    P_c = P - P.mean(axis=0)
    Q_c = Q - Q.mean(axis=0)
    C = P_c.T @ Q_c
    V, _, Wt = np.linalg.svd(C)
    if (np.linalg.det(V) * np.linalg.det(Wt)) < 0.0:
        V[:, -1] = -V[:, -1]
    U = V @ Wt
    P_rot = P_c @ U
    rmsd = float(np.sqrt(np.mean(np.sum((P_rot - Q_c) ** 2, axis=1))))
    return rmsd, P_rot


def add_ppii_torsion_force(system: openmm.System, topology: app.Topology, chain_index: int | None = None) -> None:
    torsion_force = openmm.CustomTorsionForce(
        "0.5 * k_flp * min(dtheta, 6.28318530718 - dtheta)^2; dtheta = abs(theta - theta0)"
    )
    torsion_force.addGlobalParameter("k_flp", 35.0)
    torsion_force.addPerTorsionParameter("theta0")

    chains = list(topology.chains())
    target_chain = chains[0] if chain_index is None else chains[chain_index]
    residues = list(target_chain.residues())
    atoms_by_res = {}
    for res_pos, res in enumerate(residues, start=1):
        for a in res.atoms():
            atoms_by_res[(res_pos, a.name)] = a.index

    for r_pro in (5, 8):
        if all((k in atoms_by_res) for k in [(r_pro, "N"), (r_pro, "CA"), (r_pro, "C"), (r_pro + 1, "N")]):
            torsion_force.addTorsion(
                atoms_by_res[(r_pro, "N")],
                atoms_by_res[(r_pro, "CA")],
                atoms_by_res[(r_pro, "C")],
                atoms_by_res[(r_pro + 1, "N")],
                [2.5307274],  # +145 deg PPII
            )
    system.addForce(torsion_force)


def run_simulations(prod_ns: float = PROD_NS) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    seed_pdb = STRUCT_MD / "_seed_12mer_1qxq_model1.pdb"
    extract_12mer_seed(seed_pdb)

    systems_spec = [
        ("Omiganan_Nativo",       ["ILE","LEU","ARG","TRP","PRO","TRP","TRP","PRO","TRP","ARG","ARG","LYS"], False, "Omiganan_Native_minimized.pdb",        "Omiganan_Native_traj_310K.pdb",        "Sin restricción (modelo nativo)"),
        ("Omiganan_Oxidado_HOCl", ["ILE","LEU","ARG","GLN","PRO","GLU","GLN","PRO","GLU","ARG","ARG","ASN"], False, "Omiganan_Oxidized_HOCl_minimized.pdb", "Omiganan_Oxidized_HOCl_traj_310K.pdb", "Sin restricción (estado oxidado NFK/Kyn)"),
        ("Variante3_Tesis",       ["ILE","LEU","LYS","PHE","PRO","TRP","TRP","PRO","PHE","LYS","ARG","ARG"], False, "Variant3_minimized.pdb",               "Variant3_traj_310K.pdb",               "Sin restricción (Variante 3 OMG_045)"),
        ("OMG072_Control_Libre",  ["ILE","LEU","LYS","PHE","PRO","TRP","TRP","PRO","PHE","LYS","LYS","ARG"], False, "OMG_072_Unrestrained_minimized.pdb",   "OMG_072_Unrestrained_traj_310K.pdb",   "Control libre sin potencial torsional (k = 0)"),
        ("OMG072_Vanguard_PPII",  ["ILE","LEU","LYS","PHE","PRO","TRP","TRP","PRO","PHE","LYS","LYS","ARG"], True,  "OMG_072_PPII_minimized.pdb",           "OMG_072_PPII_traj_310K.pdb",           "Modelo PPII preorganizado (k = 35 kJ/mol/rad^2, psi0 = 145 deg)"),
    ]

    ff = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
    cpu_platform = openmm.Platform.getPlatformByName("CPU")
    prod_platform, prod_props = select_production_platform()
    dt_q = (DT_FS / 1000.0) * unit.picoseconds

    print(
        f"OpenMM {openmm.__version__}: CPU minimization -> {prod_platform.getName()} packed production "
        f"({prod_ns:.1f} ns/system, {prod_ns * len(systems_spec):.1f} ns total, dt={DT_FS} fs, HMR={HMR_MASS_AMU} amu)",
        flush=True,
    )

    per_chain_info = []
    modeller = None
    offset = 0

    for k, (sys_name, target_seq, has_flp, min_name, traj_name, restraint_desc) in enumerate(systems_spec):
        fixer = PDBFixer(filename=str(seed_pdb))
        muts = []
        actual_res = [(r.id.strip(), r.name) for r in fixer.topology.residues()]
        for (res_id_str, old_r), new_r in zip(actual_res, target_seq):
            if old_r != new_r:
                muts.append(f"{old_r}-{res_id_str}-{new_r}")
        if muts:
            fixer.applyMutations(muts, list(fixer.topology.chains())[0].id)
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.4)

        single_sys = ff.createSystem(
            fixer.topology,
            nonbondedMethod=app.NoCutoff,
            constraints=app.HBonds,
            hydrogenMass=HMR_MASS_AMU * unit.amu,
        )
        if has_flp:
            add_ppii_torsion_force(single_sys, fixer.topology, chain_index=0)

        single_int = openmm.LangevinMiddleIntegrator(310.15 * unit.kelvin, 1.0 / unit.picosecond, dt_q)
        single_sim = app.Simulation(fixer.topology, single_sys, single_int, cpu_platform)
        single_sim.context.setPositions(fixer.positions)
        single_sim.minimizeEnergy(maxIterations=1000)

        st_min = single_sim.context.getState(getEnergy=True, getPositions=True)
        e_min = float(st_min.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))
        pos_nm = np.array(st_min.getPositions().value_in_unit(unit.nanometer))
        pos_nm = pos_nm - pos_nm.mean(axis=0)  # center chain at origin

        min_path = STRUCT_PEP / min_name
        with open(min_path, "w", encoding="utf-8") as f:
            app.PDBFile.writeFile(fixer.topology, pos_nm * unit.nanometer, f)

        # Shift along X for packed non-interacting simulation
        shifted_pos = (pos_nm + np.array([k * CHAIN_SPACING_NM, 0.0, 0.0])) * unit.nanometer
        if modeller is None:
            modeller = app.Modeller(fixer.topology, shifted_pos)
        else:
            modeller.add(fixer.topology, shifted_pos)

        n_atoms = fixer.topology.getNumAtoms()
        ca_local = [a.index for a in fixer.topology.atoms() if a.name == "CA"]
        heavy_local = [a.index for a in fixer.topology.atoms() if a.element.symbol != "H"]
        r6_local = [a.index for a in fixer.topology.atoms() if a.residue.index == 5 and a.element.symbol != "H"]
        r7_local = [a.index for a in fixer.topology.atoms() if a.residue.index == 6 and a.element.symbol != "H"]

        pos_A = pos_nm * 10.0
        ref_ca = pos_A[ca_local] - pos_A[ca_local].mean(axis=0)

        traj_path = STRUCT_MD / traj_name
        tf = open(traj_path, "w", encoding="utf-8")

        per_chain_info.append({
            "k": k,
            "sys_name": sys_name,
            "target_seq": target_seq,
            "has_flp": has_flp,
            "restraint_desc": restraint_desc,
            "e_min": e_min,
            "topology": fixer.topology,
            "single_sim": single_sim,
            "offset": offset,
            "n_atoms": n_atoms,
            "ca_local": ca_local,
            "r6_local": r6_local,
            "r7_local": r7_local,
            "ref_ca": ref_ca,
            "anchor_global": offset + ca_local[5],
            "traj_fh": tf,
            "rmsd_list": [],
            "rg_list": [],
            "dyad_list": [],
            "pot_list": [],
            "aligned_frames": [],
        })
        offset += n_atoms
        print(f"  [Setup {k+1}/5] {sys_name}: {n_atoms} atoms, E_min={e_min:.2f} kcal/mol", flush=True)

    # Combined packed system (CutoffNonPeriodic r=6.0 nm >> max intra-chain span < 4.2 nm; spacing=200 nm >> 6.0 nm)
    packed_sys = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=6.0 * unit.nanometer,
        constraints=app.HBonds,
        hydrogenMass=HMR_MASS_AMU * unit.amu,
    )

    # Add PPII restraint only on chain 4 (OMG072_Vanguard_PPII)
    for info in per_chain_info:
        if info["has_flp"]:
            add_ppii_torsion_force(packed_sys, modeller.topology, chain_index=info["k"])

    # Flat-bottom localization tether beyond 30 nm sphere centered at x0 = k * CHAIN_SPACING_NM (zero force inside 30 nm!)
    tether = openmm.CustomExternalForce("0.5 * 100.0 * step(r - 30.0) * (r - 30.0)^2; r = sqrt((x - x0)^2 + y^2 + z^2)")
    tether.addPerParticleParameter("x0")
    for info in per_chain_info:
        tether.addParticle(info["anchor_global"], [info["k"] * CHAIN_SPACING_NM])
    packed_sys.addForce(tether)

    packed_int = openmm.LangevinMiddleIntegrator(310.15 * unit.kelvin, 1.0 / unit.picosecond, dt_q)
    packed_int.setRandomNumberSeed(42)
    packed_sim = app.Simulation(modeller.topology, packed_sys, packed_int, prod_platform, prod_props)
    packed_sim.context.setPositions(modeller.positions)
    packed_sim.context.setVelocitiesToTemperature(310.15 * unit.kelvin, 42)

    equil_steps = int(round((EQUIL_PS * 1000.0) / DT_FS))
    total_prod_steps = int(round((prod_ns * 1e6) / DT_FS))
    steps_per_frame = total_prod_steps // N_FRAMES

    t0 = time.perf_counter()
    packed_sim.step(equil_steps)
    print(f"  [Equilibration] {EQUIL_PS:.0f} ps ({equil_steps} steps) done in {time.perf_counter() - t0:.1f} s", flush=True)

    ts_rows = []
    t_prod0 = time.perf_counter()
    for f_i in range(N_FRAMES):
        packed_sim.step(steps_per_frame)
        st_all = packed_sim.context.getState(getPositions=True)
        all_pos_nm = np.array(st_all.getPositions().value_in_unit(unit.nanometer))
        if np.isnan(all_pos_nm).any():
            raise RuntimeError(f"NaN encountered in packed OpenMM simulation at frame {f_i + 1}")

        t_ns = (f_i + 1) * (prod_ns / N_FRAMES)
        for info in per_chain_info:
            sl = slice(info["offset"], info["offset"] + info["n_atoms"])
            chain_nm = all_pos_nm[sl].copy()
            chain_nm -= chain_nm.mean(axis=0)  # recenters chain at origin

            # Exact single-chain potential energy on Amber14/OBC2 NoCutoff CPU context
            info["single_sim"].context.setPositions(chain_nm * unit.nanometer)
            pe = float(
                info["single_sim"].context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
            )

            pos_A = chain_nm * 10.0
            ca_now = pos_A[info["ca_local"]]
            rmsd_val, ca_al = kabsch_rmsd(ca_now, info["ref_ca"])
            ca_cent = ca_now - ca_now.mean(axis=0)
            rg_val = float(np.sqrt(np.mean(np.sum(ca_cent ** 2, axis=1))))
            dyad_val = float(np.linalg.norm(pos_A[info["r6_local"]].mean(axis=0) - pos_A[info["r7_local"]].mean(axis=0)))

            info["rmsd_list"].append(rmsd_val)
            info["rg_list"].append(rg_val)
            info["dyad_list"].append(dyad_val)
            info["pot_list"].append(pe)
            info["aligned_frames"].append(ca_al)

            ts_rows.append({
                "Sistema_MD_310K": info["sys_name"],
                "Frame": f_i + 1,
                "Tiempo_ns": round(t_ns, 3),
                "RMSD_CA_A": round(rmsd_val, 3),
                "Rg_CA_A": round(rg_val, 3),
                "Distancia_Diada_Res6_Res7_A": round(dyad_val, 3),
                "E_Pot_kcal_mol": round(pe, 2),
            })
            app.PDBFile.writeModel(info["topology"], chain_nm * unit.nanometer, info["traj_fh"], modelIndex=f_i + 1)

        if (f_i + 1) % 10 == 0:
            el = time.perf_counter() - t_prod0
            print(f"  [Progress] Frame {f_i + 1}/{N_FRAMES} ({t_ns:.2f}/{prod_ns:.1f} ns) elapsed={el:.1f} s", flush=True)

    summary_rows = []
    rmsf_rows = []
    for info in per_chain_info:
        app.PDBFile.writeFooter(info["topology"], info["traj_fh"])
        info["traj_fh"].close()

        aligned_arr = np.array(info["aligned_frames"])
        mean_ca = aligned_arr.mean(axis=0)
        per_res_rmsf = np.sqrt(np.mean(np.sum((aligned_arr - mean_ca) ** 2, axis=2), axis=0))
        for res_pos, val in enumerate(per_res_rmsf, start=1):
            rmsf_rows.append({
                "Sistema_MD_310K": info["sys_name"],
                "Posicion_Residuo": res_pos,
                "Residuo": info["target_seq"][res_pos - 1],
                "RMSF_CA_A": round(float(val), 3),
            })

        hinge_rmsf = float((per_res_rmsf[4] + per_res_rmsf[7]) / 2.0)
        summary_rows.append({
            "Sistema_MD_310K": info["sys_name"],
            "Secuencia_Modelo": "-".join(info["target_seq"]),
            "Duracion_ns": prod_ns,
            "Modelo_Torsional_Flp": info["restraint_desc"],
            "E_Min_Amber14_OBC2_kcal_mol": round(info["e_min"], 2),
            "E_Pot_Media_310K_kcal_mol": round(float(np.mean(info["pot_list"])), 2),
            "RMSD_CA_Medio_A": round(float(np.mean(info["rmsd_list"])), 3),
            "RMSD_CA_SD_A": round(float(np.std(info["rmsd_list"])), 3),
            "RMSF_Maximo_A": round(float(np.max(per_res_rmsf)), 3),
            "RMSF_Bisagras_Pro5_Pro8_A": round(hinge_rmsf, 3),
            "Radio_Giro_Rg_Medio_A": round(float(np.mean(info["rg_list"])), 3),
            "Distancia_Diada_Res6_Res7_A": round(float(np.mean(info["dyad_list"])), 3),
        })
        print(
            f"  [Summary {info['sys_name']}] RMSD={np.mean(info['rmsd_list']):.3f}+/-{np.std(info['rmsd_list']):.3f} A | "
            f"RMSF_5/8={hinge_rmsf:.3f} A | Rg={np.mean(info['rg_list']):.3f} A | Dyad={np.mean(info['dyad_list']):.3f} A",
            flush=True,
        )

    if seed_pdb.exists():
        seed_pdb.unlink()

    for old_csv in (DATA_COMP / "openmm_10ns_timeseries_310K.csv", DATA_COMP / "openmm_10ns_per_residue_rmsf.csv"):
        if old_csv.exists():
            old_csv.unlink()

    df_sum = pd.DataFrame(summary_rows)
    df_ts = pd.DataFrame(ts_rows)
    df_rmsf = pd.DataFrame(rmsf_rows)

    df_sum.to_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv", index=False, encoding="utf-8")
    df_ts.to_csv(DATA_COMP / "openmm_ns_timeseries_310K.csv", index=False, encoding="utf-8")
    df_rmsf.to_csv(DATA_COMP / "openmm_ns_per_residue_rmsf.csv", index=False, encoding="utf-8")
    return df_sum, df_ts, df_rmsf


def plot_figure_s12(df_sum: pd.DataFrame, df_ts: pd.DataFrame, df_rmsf: pd.DataFrame) -> Path:
    prod_ns = float(df_sum["Duracion_ns"].iloc[0])
    dur_lbl = fmt_es(prod_ns, 1)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })

    sys_order = [
        ("Omiganan_Nativo",       "Omiganán Nativo (4×Trp, libre)",          "#2563EB", "-"),
        ("Omiganan_Oxidado_HOCl", "Omiganán Oxidado (+HOCl, libre)",         "#DC2626", "-"),
        ("Variante3_Tesis",       "Variante 3 OMG_045 (libre)",              "#D97706", "-"),
        ("OMG072_Control_Libre",  "OMG_072 Control Libre (k = 0)",           "#7C3AED", "--"),
        ("OMG072_Vanguard_PPII",  "OMG_072 Preorganizado PPII (ψ₀ = 145°)",  "#059669", "-"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.6), layout="constrained")

    ax = axes[0, 0]
    for k, lbl, col, ls in sys_order:
        sub = df_ts[df_ts["Sistema_MD_310K"] == k]
        ax.plot(sub["Tiempo_ns"], sub["RMSD_CA_A"], label=lbl, color=col, ls=ls, lw=1.6)
    ax.set_xlabel("Tiempo de producción en solvente implícito a 310,15 K (ns)", fontweight="bold")
    ax.set_ylabel("RMSD Cα respecto al mínimo (Å)", fontweight="bold")
    ax.set_title(f"A) Estabilidad Conformacional Cα (Amber14 / OBC2, {dur_lbl} ns)", fontweight="bold")
    ax.grid(alpha=0.25, ls="--")
    ax.legend(frameon=True, facecolor="white", fontsize=8.0, loc="best")

    ax = axes[0, 1]
    for k, lbl, col, ls in sys_order:
        sub = df_rmsf[df_rmsf["Sistema_MD_310K"] == k]
        ax.plot(sub["Posicion_Residuo"], sub["RMSF_CA_A"], marker="o", ms=4.2, label=lbl, color=col, ls=ls, lw=1.7)
    ax.axvspan(4.7, 8.3, color="#E2E8F0", alpha=0.50, label="Región central Pos. 5–8")
    ax.set_xticks(np.arange(1, 13))
    ax.set_xlabel("Posición residual en el dodecapéptido (1–12)", fontweight="bold")
    ax.set_ylabel("Fluctuación RMSF Cα (Å)", fontweight="bold")
    ax.set_title("B) Fluctuación por Residuo: Control Libre vs. Modelo PPII", fontweight="bold")
    ax.grid(alpha=0.25, ls="--")
    ax.legend(frameon=True, facecolor="white", fontsize=7.8, loc="upper center")

    ax = axes[1, 0]
    for k, lbl, col, ls in sys_order:
        sub = df_ts[df_ts["Sistema_MD_310K"] == k]
        ax.plot(sub["Tiempo_ns"], sub["Rg_CA_A"], label=lbl, color=col, ls=ls, lw=1.55)
    ax.set_xlabel("Tiempo de producción en solvente implícito a 310,15 K (ns)", fontweight="bold")
    ax.set_ylabel("Radio de giro Cα Rg (Å)", fontweight="bold")
    ax.set_title("C) Evolución del Radio de Giro Cα (Rg)", fontweight="bold")
    ax.grid(alpha=0.25, ls="--")

    ax = axes[1, 1]
    dyad_data = [df_ts[df_ts["Sistema_MD_310K"] == k]["Distancia_Diada_Res6_Res7_A"].values for k, _, _, _ in sys_order]
    bp = ax.boxplot(
        dyad_data,
        patch_artist=True,
        tick_labels=["Nativo", "+HOCl", "Var. 3", "OMG_072\nLibre", "OMG_072\nPPII"],
    )
    for patch, (_, _, col, _) in zip(bp["boxes"], sys_order):
        patch.set_facecolor(col)
        patch.set_alpha(0.75)
    for med in bp["medians"]:
        med.set_color("#0F172A")
        med.set_linewidth(1.5)
    ax.set_ylabel("Distancia centroide Pos. 6–7 (Å)", fontweight="bold")
    ax.set_title("D) Cohesión de la Díada Aromática Central (Pos. 6–7)", fontweight="bold")
    ax.grid(alpha=0.25, ls="--")

    fig.suptitle(
        "Trayectorias de Dinámica Molecular de Langevin en Solvente Implícito (Amber14 / OBC2) a 310,15 K",
        fontsize=12.0,
        fontweight="bold",
    )
    out_p = FIG_SUPP / "Figure_S12_Full_OpenMM_310K_Langevin_MD_Trajectories.png"
    fig.savefig(out_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Regenerated Figure S12: {out_p}", flush=True)
    return out_p


def main() -> None:
    df_sum, df_ts, df_rmsf = run_simulations(PROD_NS)
    plot_figure_s12(df_sum, df_ts, df_rmsf)


if __name__ == "__main__":
    main()
