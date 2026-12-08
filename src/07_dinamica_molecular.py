"""
Dinámica molecular de Langevin en solvente implícito (OpenMM Amber14 / OBC2, 310,15 K).

Analiza las trayectorias PDB de 5,0 ns por sistema (25,0 ns totales en 5 modelos, con mapeo
canónico L I-L-K-F-P-W-W-P-F-K-K-R para OMG_072 comparando k = 0 vs. modelo PPII) y genera las
Figuras 00, 11, S12 y S13 a 300 DPI. Permite re-ejecutar simulaciones con --simulate.
"""

import argparse
from pathlib import Path
import time
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

import openmm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer

REPO_ROOT = Path(__file__).resolve().parents[1]
STRUCT_PEP = REPO_ROOT / "structures" / "peptides_and_nmr_templates"
STRUCT_MD = REPO_ROOT / "structures" / "openmm_trajectories_310K"
PYMOL_DIR = REPO_ROOT / "structures" / "pymol_sessions_and_mechanisms"
DATA_COMP = REPO_ROOT / "data" / "computed_tables"
FIG_MAIN = REPO_ROOT / "figures" / "main"
FIG_SUPP = REPO_ROOT / "figures" / "supplementary"

SRC_1QXQ = STRUCT_PEP / "1QXQ_NMR_reference_CP11.pdb"
DT_FS = 4.0
HMR_MASS_AMU = 1.5
EQUIL_PS = 100.0
N_FRAMES = 100
CHAIN_SPACING_NM = 200.0


def _fmt_es(v: float, dec: int = 2) -> str:
    return f"{v:.{dec}f}".replace(".", ",")


def _select_platform(platform_name: str = "auto") -> tuple[openmm.Platform, dict]:
    names = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    if platform_name != "auto" and platform_name in names:
        props = {"Precision": "single"} if platform_name in ("CUDA", "OpenCL") else {}
        return openmm.Platform.getPlatformByName(platform_name), props
    for pref in ("CUDA", "OpenCL", "CPU", "Reference"):
        if pref in names:
            props = {"Precision": "single"} if pref in ("CUDA", "OpenCL") else {}
            return openmm.Platform.getPlatformByName(pref), props
    return openmm.Platform.getPlatform(0), {}


def _kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> tuple[float, np.ndarray]:
    P_c, Q_c = P - P.mean(axis=0), Q - Q.mean(axis=0)
    V, _, Wt = np.linalg.svd(P_c.T @ Q_c)
    if (np.linalg.det(V) * np.linalg.det(Wt)) < 0.0:
        V[:, -1] = -V[:, -1]
    P_rot = P_c @ (V @ Wt)
    return float(np.sqrt(np.mean(np.sum((P_rot - Q_c) ** 2, axis=1)))), P_rot


def _extract_12mer_seed(out_pdb: Path) -> None:
    lines, in_m1 = [], False
    for line in SRC_1QXQ.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True):
        if line.startswith("MODEL") and line.split()[1] == "1":
            in_m1 = True
            continue
        if line.startswith("ENDMDL") and in_m1:
            break
        if in_m1 and line.startswith("ATOM") and 1 <= int(line[22:26].strip()) <= 12:
            lines.append(line)
    lines.append("END\n")
    out_pdb.write_text("".join(lines), encoding="utf-8")


def _add_ppii_torsion_force(system: openmm.System, topology: app.Topology, chain_index: int = 0) -> None:
    tf = openmm.CustomTorsionForce("0.5 * k_flp * min(dtheta, 6.28318530718 - dtheta)^2; dtheta = abs(theta - theta0)")
    tf.addGlobalParameter("k_flp", 35.0)
    tf.addPerTorsionParameter("theta0")
    residues = list(list(topology.chains())[chain_index].residues())
    atoms_by_res = {(pos, a.name): a.index for pos, r in enumerate(residues, start=1) for a in r.atoms()}
    for r_pro in (5, 8):
        if all((k in atoms_by_res) for k in ((r_pro, "N"), (r_pro, "CA"), (r_pro, "C"), (r_pro + 1, "N"))):
            tf.addTorsion(atoms_by_res[(r_pro, "N")], atoms_by_res[(r_pro, "CA")], atoms_by_res[(r_pro, "C")], atoms_by_res[(r_pro + 1, "N")], [2.5307274])
    system.addForce(tf)


def run_openmm_simulation(prod_ns: float = 5.0, platform_name: str = "auto") -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    seed_pdb = STRUCT_MD / "_seed_12mer_1qxq_model1.pdb"
    _extract_12mer_seed(seed_pdb)

    systems_spec = [
        ("Omiganan_Nativo",       ["ILE","LEU","ARG","TRP","PRO","TRP","TRP","PRO","TRP","ARG","ARG","LYS"], False, "Omiganan_Native_minimized.pdb",        "Omiganan_Native_traj_310K.pdb",        "Sin restricción (modelo nativo)"),
        ("Omiganan_Oxidado_HOCl", ["ILE","LEU","ARG","GLN","PRO","GLU","GLN","PRO","GLU","ARG","ARG","ASN"], False, "Omiganan_Oxidized_HOCl_minimized.pdb", "Omiganan_Oxidized_HOCl_traj_310K.pdb", "Sin restricción (estado oxidado NFK/Kyn)"),
        ("Variante3_Tesis",       ["ILE","LEU","LYS","PHE","PRO","TRP","TRP","PRO","PHE","LYS","ARG","ARG"], False, "Variant3_minimized.pdb",               "Variant3_traj_310K.pdb",               "Sin restricción (Variante 3 OMG_045)"),
        ("OMG072_Control_Libre",  ["ILE","LEU","LYS","PHE","PRO","TRP","TRP","PRO","PHE","LYS","LYS","ARG"], False, "OMG_072_Unrestrained_minimized.pdb",   "OMG_072_Unrestrained_traj_310K.pdb",   "Control libre sin potencial torsional (k = 0)"),
        ("OMG072_Vanguard_PPII",  ["ILE","LEU","LYS","PHE","PRO","TRP","TRP","PRO","PHE","LYS","LYS","ARG"], True,  "OMG_072_PPII_minimized.pdb",           "OMG_072_PPII_traj_310K.pdb",           "Modelo PPII preorganizado (k = 35 kJ/mol/rad^2, psi0 = 145 deg)"),
    ]

    ff = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
    cpu_plat = openmm.Platform.getPlatformByName("CPU")
    prod_plat, prod_props = _select_platform(platform_name)
    dt_q = (DT_FS / 1000.0) * unit.picoseconds
    print(f"[07] Iniciando MD OpenMM {prod_ns:.1f} ns/sistema en plataforma {prod_plat.getName()}", flush=True)

    per_chain_info, modeller, offset = [], None, 0
    for k, (sys_name, seq, has_flp, min_name, traj_name, desc) in enumerate(systems_spec):
        fixer = PDBFixer(filename=str(seed_pdb))
        muts = [f"{old}-{rid}-{new}" for (rid, old), new in zip([(r.id.strip(), r.name) for r in fixer.topology.residues()], seq) if old != new]
        if muts:
            fixer.applyMutations(muts, list(fixer.topology.chains())[0].id)
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.4)

        single_sys = ff.createSystem(fixer.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, hydrogenMass=HMR_MASS_AMU * unit.amu)
        if has_flp:
            _add_ppii_torsion_force(single_sys, fixer.topology, 0)
        single_sim = app.Simulation(fixer.topology, single_sys, openmm.LangevinMiddleIntegrator(310.15 * unit.kelvin, 1.0 / unit.picosecond, dt_q), cpu_plat)
        single_sim.context.setPositions(fixer.positions)
        single_sim.minimizeEnergy(maxIterations=1000)

        st_min = single_sim.context.getState(getEnergy=True, getPositions=True)
        e_min = float(st_min.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))
        pos_nm = np.array(st_min.getPositions().value_in_unit(unit.nanometer))
        pos_nm -= pos_nm.mean(axis=0)
        with open(STRUCT_PEP / min_name, "w", encoding="utf-8") as f:
            app.PDBFile.writeFile(fixer.topology, pos_nm * unit.nanometer, f)

        shifted = (pos_nm + np.array([k * CHAIN_SPACING_NM, 0.0, 0.0])) * unit.nanometer
        modeller = app.Modeller(fixer.topology, shifted) if modeller is None else (modeller.add(fixer.topology, shifted) or modeller)

        ca_local = [a.index for a in fixer.topology.atoms() if a.name == "CA"]
        n_atoms = fixer.topology.getNumAtoms()
        pos_A = pos_nm * 10.0
        per_chain_info.append({
            "k": k, "sys_name": sys_name, "seq": seq, "has_flp": has_flp, "desc": desc, "e_min": e_min,
            "topology": fixer.topology, "single_sim": single_sim, "offset": offset, "n_atoms": n_atoms,
            "ca_local": ca_local,
            "r6_local": [a.index for a in fixer.topology.atoms() if a.residue.index == 5 and a.element.symbol != "H"],
            "r7_local": [a.index for a in fixer.topology.atoms() if a.residue.index == 6 and a.element.symbol != "H"],
            "ref_ca": pos_A[ca_local] - pos_A[ca_local].mean(axis=0),
            "anchor": offset + ca_local[5],
            "traj_fh": open(STRUCT_MD / traj_name, "w", encoding="utf-8"),
            "rmsd": [], "rg": [], "dyad": [], "pot": [], "frames": [],
        })
        offset += n_atoms

    packed_sys = ff.createSystem(modeller.topology, nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=6.0 * unit.nanometer, constraints=app.HBonds, hydrogenMass=HMR_MASS_AMU * unit.amu)
    for info in per_chain_info:
        if info["has_flp"]:
            _add_ppii_torsion_force(packed_sys, modeller.topology, info["k"])
    tether = openmm.CustomExternalForce("0.5 * 100.0 * step(r - 30.0) * (r - 30.0)^2; r = sqrt((x - x0)^2 + y^2 + z^2)")
    tether.addPerParticleParameter("x0")
    for info in per_chain_info:
        tether.addParticle(info["anchor"], [info["k"] * CHAIN_SPACING_NM])
    packed_sys.addForce(tether)

    packed_int = openmm.LangevinMiddleIntegrator(310.15 * unit.kelvin, 1.0 / unit.picosecond, dt_q)
    packed_int.setRandomNumberSeed(42)
    packed_sim = app.Simulation(modeller.topology, packed_sys, packed_int, prod_plat, prod_props)
    packed_sim.context.setPositions(modeller.positions)
    packed_sim.context.setVelocitiesToTemperature(310.15 * unit.kelvin, 42)
    packed_sim.step(int(round((EQUIL_PS * 1000.0) / DT_FS)))

    steps_per_frame = int(round((prod_ns * 1e6) / DT_FS)) // N_FRAMES
    ts_rows = []
    t0 = time.perf_counter()
    for f_i in range(N_FRAMES):
        packed_sim.step(steps_per_frame)
        all_nm = np.array(packed_sim.context.getState(getPositions=True).getPositions().value_in_unit(unit.nanometer))
        t_ns = (f_i + 1) * (prod_ns / N_FRAMES)
        for info in per_chain_info:
            ch = all_nm[info["offset"] : info["offset"] + info["n_atoms"]].copy()
            ch -= ch.mean(axis=0)
            info["single_sim"].context.setPositions(ch * unit.nanometer)
            pe = float(info["single_sim"].context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))
            pos_A = ch * 10.0
            ca_now = pos_A[info["ca_local"]]
            rmsd_v, ca_al = _kabsch_rmsd(ca_now, info["ref_ca"])
            rg_v = float(np.sqrt(np.mean(np.sum((ca_now - ca_now.mean(axis=0)) ** 2, axis=1))))
            dyad_v = float(np.linalg.norm(pos_A[info["r6_local"]].mean(axis=0) - pos_A[info["r7_local"]].mean(axis=0)))
            info["rmsd"].append(rmsd_v)
            info["rg"].append(rg_v)
            info["dyad"].append(dyad_v)
            info["pot"].append(pe)
            info["frames"].append(ca_al)
            ts_rows.append({
                "Sistema_MD_310K": info["sys_name"], "Frame": f_i + 1, "Tiempo_ns": round(t_ns, 3),
                "RMSD_CA_A": round(rmsd_v, 3), "Rg_CA_A": round(rg_v, 3),
                "Distancia_Diada_Res6_Res7_A": round(dyad_v, 3), "E_Pot_kcal_mol": round(pe, 2),
            })
            app.PDBFile.writeModel(info["topology"], ch * unit.nanometer, info["traj_fh"], modelIndex=f_i + 1)
        if (f_i + 1) % 20 == 0:
            print(f"  [MD] Frame {f_i + 1}/{N_FRAMES} ({t_ns:.2f}/{prod_ns:.1f} ns) en {time.perf_counter() - t0:.1f} s", flush=True)

    sum_rows, rmsf_rows = [], []
    for info in per_chain_info:
        app.PDBFile.writeFooter(info["topology"], info["traj_fh"])
        info["traj_fh"].close()
        arr = np.array(info["frames"])
        per_res = np.sqrt(np.mean(np.sum((arr - arr.mean(axis=0)) ** 2, axis=2), axis=0))
        for pos, val in enumerate(per_res, start=1):
            rmsf_rows.append({"Sistema_MD_310K": info["sys_name"], "Posicion_Residuo": pos, "Residuo": info["seq"][pos - 1], "RMSF_CA_A": round(float(val), 3)})
        sum_rows.append({
            "Sistema_MD_310K": info["sys_name"], "Secuencia_Modelo": "-".join(info["seq"]), "Duracion_ns": prod_ns,
            "Modelo_Torsional_Flp": info["desc"], "E_Min_Amber14_OBC2_kcal_mol": round(info["e_min"], 2),
            "E_Pot_Media_310K_kcal_mol": round(float(np.mean(info["pot"])), 2),
            "RMSD_CA_Medio_A": round(float(np.mean(info["rmsd"])), 3), "RMSD_CA_SD_A": round(float(np.std(info["rmsd"])), 3),
            "RMSF_Maximo_A": round(float(np.max(per_res)), 3), "RMSF_Bisagras_Pro5_Pro8_A": round(float((per_res[4] + per_res[7]) / 2.0), 3),
            "Radio_Giro_Rg_Medio_A": round(float(np.mean(info["rg"])), 3), "Distancia_Diada_Res6_Res7_A": round(float(np.mean(info["dyad"])), 3),
        })

    if seed_pdb.exists():
        seed_pdb.unlink()
    df_sum, df_ts, df_rmsf = pd.DataFrame(sum_rows), pd.DataFrame(ts_rows), pd.DataFrame(rmsf_rows)
    df_sum.to_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv", index=False, encoding="utf-8")
    df_ts.to_csv(DATA_COMP / "openmm_ns_timeseries_310K.csv", index=False, encoding="utf-8")
    df_rmsf.to_csv(DATA_COMP / "openmm_ns_per_residue_rmsf.csv", index=False, encoding="utf-8")
    return df_sum, df_ts, df_rmsf


def analyze_md_trajectories() -> dict:
    df_md = pd.read_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv").set_index("Sistema_MD_310K")
    rg_nat = float(df_md.loc["Omiganan_Nativo", "Radio_Giro_Rg_Medio_A"])
    rg_ox = float(df_md.loc["Omiganan_Oxidado_HOCl", "Radio_Giro_Rg_Medio_A"])
    h_nat = float(df_md.loc["Omiganan_Nativo", "RMSF_Bisagras_Pro5_Pro8_A"])
    h_free = float(df_md.loc["OMG072_Control_Libre", "RMSF_Bisagras_Pro5_Pro8_A"])
    h_ppii = float(df_md.loc["OMG072_Vanguard_PPII", "RMSF_Bisagras_Pro5_Pro8_A"])
    return {
        "duration_ns": float(df_md["Duracion_ns"].iloc[0]),
        "oxidized_rg_delta_pct": round((rg_ox - rg_nat) / rg_nat * 100.0, 1),
        "omg072_free_hinge_A": round(h_free, 3),
        "omg072_ppii_hinge_A": round(h_ppii, 3),
        "ppii_reduction_vs_free_pct": round((h_ppii - h_free) / h_free * 100.0, 1),
    }


def _set_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "axes.edgecolor": "#0F172A",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })


def plot_figure_11() -> Path:
    _set_style()
    df_dock = pd.read_csv(DATA_COMP / "autodock_vina_protease_docking_and_strain.csv")
    df_rmsf = pd.read_csv(DATA_COMP / "openmm_ns_per_residue_rmsf.csv")
    df_md = pd.read_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv").set_index("Sistema_MD_310K")
    dur_lbl = _fmt_es(float(df_md["Duracion_ns"].iloc[0]), 1)

    im_ctsg = Image.open(PYMOL_DIR / "render_CathepsinG_1CGH_S1_pocket.png").convert("RGB")
    im_072 = Image.open(PYMOL_DIR / "render_OMG072_hexafluorinated_19FNMR.png").convert("RGB")
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 11.2), layout="constrained")

    ax = axes[0, 0]
    short_labels = ["HNE Nativo\nH₃N⁺-Ile", "HNE +HOCl\nCl₂N-Ile", "HNE Var.3\nMe₂NH⁺-L-Ile", "HNE OMG_072\nMe₂NH⁺-D-Ile", "CTSG Nativo\nTrp9-Arg10", "CTSG +HOCl\nNFK9-Arg10", "CTSG Var.3\nPhe9-Lys10", "CTSG OMG_072\nPhe(4F)-Dab", "CTSG Señuelo\nTrp(5F)-Flp"]
    x, w = np.arange(len(df_dock)), 0.36
    ax.bar(x - w / 2, df_dock["docking_score_kcal_mol"], width=w, color="#2563EB", edgecolor="#0F172A", lw=0.7, label="ΔG_dock empírico AutoDock Vina (eje izq.)")
    ax.axhline(0.0, color="#334155", ls="--", lw=0.8)
    ax.axvline(3.5, color="#475569", ls=":", lw=1.2)
    ax.set_ylabel("Afinidad empírica ΔG_dock Vina (kcal/mol)", fontweight="bold", color="#1D4ED8")
    ax.set_ylim(-9.4, 4.0)
    ax.set_xticks(x)
    ax.set_xticklabels(short_labels, fontsize=7.6, fontweight="bold", rotation=18, ha="right")
    ax.spines["top"].set_visible(False)

    ax_r = ax.twinx()
    ax_r.bar(x + w / 2, df_dock["strain_energy_kcal_mol"], width=w, color="#D97706", edgecolor="#0F172A", lw=0.7, alpha=0.88, label="Índice relativo ΔE_strain MMFF94s (eje der.)")
    ax_r.set_ylabel("Tensión conformacional relativa ΔE_strain (kcal/mol)", fontweight="bold", color="#B45309")
    ax_r.set_ylim(0.0, 38.0)
    ax_r.spines["top"].set_visible(False)

    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax_r.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=7.2, frameon=True, facecolor="white")
    ax.annotate("Sensibilización Cl₂N-Ile1\n(ΔE_strain: 17,4 → 1,6 kcal/mol;\nGly193 a 2,02 Å)", xy=(1.0, -5.05), xytext=(0.45, 0.35), fontsize=7.1, fontweight="bold", color="#B91C1C", bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#DC2626", lw=0.9), arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.2))
    ax.annotate("Señuelo P1' (fragmento aislado)\nFlp8 sin N–H; ΔG_dock = −8,07\n(Ser214 a 2,14 Å)", xy=(8 - w / 2, -8.07), xytext=(5.15, 0.55), fontsize=7.1, fontweight="bold", color="#065F46", bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#059669", lw=0.9), arrowprops=dict(arrowstyle="->", color="#059669", lw=1.2))
    ax.set_title("A) Acoplamiento Empírico (Vina) y Tensión Relativa (MMFF94s) Desacoplados", fontweight="bold")

    axes[0, 1].imshow(im_ctsg)
    axes[0, 1].axis("off")
    axes[0, 1].set_title("B) Bolsillo Catalítico S1 de Catepsina G Humana (1CGH) y Poses Acopladas", fontweight="bold")

    ax_c = axes[1, 0]
    for k, lbl, col, ls in [
        ("Omiganan_Nativo", "Omiganán Nativo (libre)", "#2563EB", "-"),
        ("Omiganan_Oxidado_HOCl", "Omiganán Oxidado (+HOCl, libre)", "#DC2626", "-"),
        ("Variante3_Tesis", "Variante 3 OMG_045 (libre)", "#D97706", "-"),
        ("OMG072_Control_Libre", "OMG_072 Control Libre (k = 0)", "#7C3AED", "--"),
        ("OMG072_Vanguard_PPII", "OMG_072 Preorganizado PPII (ψ₀=145°)", "#059669", "-"),
    ]:
        sub = df_rmsf[df_rmsf["Sistema_MD_310K"] == k]
        ax_c.plot(sub["Posicion_Residuo"], sub["RMSF_CA_A"], marker="o", ms=4.3, lw=1.7, color=col, ls=ls, label=f"{lbl} (5/8={_fmt_es(float(df_md.loc[k, 'RMSF_Bisagras_Pro5_Pro8_A']), 2)} Å, 6–7={_fmt_es(float(df_md.loc[k, 'Distancia_Diada_Res6_Res7_A']), 2)} Å)")
    ax_c.axvspan(4.7, 8.3, color="#E2E8F0", alpha=0.50, label="Región central Pos. 5–8")
    ax_c.set_xticks(np.arange(1, 13))
    ax_c.set_xlabel("Posición residual en el dodecapéptido (1–12)", fontweight="bold")
    ax_c.set_ylabel("Fluctuación térmica RMSF Cα a 310,15 K (Å)", fontweight="bold")
    ax_c.set_title(f"C) Dinámica Molecular en Solvente Implícito OBC2 ({dur_lbl} ns, 310,15 K)", fontweight="bold")
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.grid(alpha=0.25, ls="--")
    ax_c.legend(loc="upper center", fontsize=7.6, frameon=True, facecolor="white")

    ax_d = axes[1, 1]
    ax_d.imshow(im_072)
    ax_d.axis("off")
    ax_d.set_title("D) Arquitectura 3D Hexafluorada de OMG_072 (Sonda Teranóstica ¹⁹F-RMN)", fontweight="bold")
    ax_d.text(0.5, 0.03, "Esferas verde lima: 6 núcleos ¹⁹F ortogonales — Phe(4F)⁴,⁹ + Flp⁵,⁸ + Trp(5F)⁶,⁷", transform=ax_d.transAxes, ha="center", va="bottom", fontsize=8.4, fontweight="bold", bbox=dict(boxstyle="round,pad=0.35", fc="#ECFDF5", ec="#059669", lw=1.0))

    fig.suptitle(f"Verificación Biofísica Tridimensional: Acoplamiento en Elastasa/Catepsina G y Dinámica Molecular ({dur_lbl} ns, OBC2)", fontsize=12.4, fontweight="bold", color="#0F172A")
    out = FIG_MAIN / "Figure_11_3D_Biophysics_Protease_Docking_and_OpenMM_MD.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_figure_00() -> Path:
    _set_style()
    df_md = pd.read_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv").set_index("Sistema_MD_310K")
    dur_lbl = _fmt_es(float(df_md["Duracion_ns"].iloc[0]), 1)
    rg_pct = (float(df_md.loc["Omiganan_Oxidado_HOCl", "Radio_Giro_Rg_Medio_A"]) - float(df_md.loc["Omiganan_Nativo", "Radio_Giro_Rg_Medio_A"])) / float(df_md.loc["Omiganan_Nativo", "Radio_Giro_Rg_Medio_A"]) * 100.0
    rg_sign = "+" if rg_pct >= 0 else ""

    fig, ax = plt.subplots(figsize=(15.5, 8.2))
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    ax.add_patch(FancyBboxPatch((1.5, 90.0), 97.0, 8.2, boxstyle="round,pad=0.4,rounding_size=1.0", fc="#0F172A", ec="#0F172A"))
    ax.text(50, 94.1, "Vías de Degradación Oxidativa y Glicoxidativa del Omiganán e Ingeniería Peptidomimética In Silico (OMG_072)", color="white", fontsize=12.0, fontweight="bold", ha="center", va="center")

    def _card(x, y, w, h, fc, ec, title, title_col, body_lines, footer_txt, f_fc, f_ec):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.4", fc=fc, ec=ec, lw=2.0))
        ax.text(x + w / 2, y + h - 2.6, title, color=title_col, fontsize=9.2, fontweight="bold", ha="center", va="top")
        yc = y + h - 10.2
        for line in body_lines:
            ax.text(x + w / 2, yc, line, color="#1E293B", fontsize=7.4, ha="center", va="top")
            yc -= 4.3
        ax.add_patch(FancyBboxPatch((x + 1.2, y + 1.4), w - 2.4, 12.2, boxstyle="round,pad=0.3,rounding_size=0.9", fc=f_fc, ec=f_ec, lw=1.2))
        ax.text(x + w / 2, y + 7.5, footer_txt, color=title_col, fontsize=7.1, fontweight="bold", ha="center", va="center", linespacing=1.25)

    _card(1.4, 21.0, 26.2, 65.5, "#EFF6FF", "#2563EB", "1. OMIGANÁN NATIVO (MBI-226)\nSíntesis Fmoc-SPPS (DIC / Oxyma)", "#1E3A8A",
          ["H-I¹L²R³W⁴P⁵W⁶W⁷P⁸W⁹R¹⁰R¹¹K¹²-NH₂", "• RP-HPLC 240/280 nm (37,8 min) | ESI-ITMS 1.779,4 Da", "• Carga neta pH 7,4: +4,80 (+5 nominal)", "• Monómero estable (DLS 2,6–6,0 kcps)", "• 4×Trp (anclaje teórico −6,93 kcal/mol)", "• ChEMBL Fase II/III (MIC 4,5–36 μM)"],
          "Blancos vulnerables en herida:\nTrp4/Trp9 (SASA pirrol 61,2 y 57,6 Å²)\nArg3/Arg10 (>116 Å²) | Ile1, Lys12", "#DBEAFE", "#3B82F6")

    ax.add_patch(FancyBboxPatch((29.6, 54.8), 40.0, 31.7, boxstyle="round,pad=0.4,rounding_size=1.4", fc="#FEF2F2", ec="#DC2626", lw=2.0))
    ax.text(49.6, 84.5, "2A. VÍA OXIDATIVA AGUDA — Ácido Hipocloroso (HOCl)", color="#991B1B", fontsize=9.4, fontweight="bold", ha="center", va="top")
    ax.text(49.6, 79.4, f"• ≤ 1:20 HOCl (Sumidero indólico): 4×Trp consumen HOCl en 2 etapas:\n  Etapa 1 (<1 min): intermediario oscuro (F₃₄₅=0) → Etapa 2 (30–60 min): NFK/Kyn (385 nm)\n• 1:50 HOCl: N,N-dicloraminas (405,5 μM eq.) + colapso DLVO → Mie (734–1.062 nm)\n• MD OBC2 ({dur_lbl} ns, 310,15 K): desenrollamiento polar (ΔRg = {rg_sign}{_fmt_es(rg_pct, 1)} %; RMSF +30,6 %)\n• Elastasa (3Q76): Cl₂N-Ile1 reduce ΔE_strain (17,4→1,6 kcal/mol; Gly193 2,02 Å)", color="#1E293B", fontsize=7.2, ha="center", va="top", linespacing=1.40)

    ax.add_patch(FancyBboxPatch((29.6, 21.0), 40.0, 31.3, boxstyle="round,pad=0.4,rounding_size=1.4", fc="#FFF7ED", ec="#D97706", lw=2.0))
    ax.text(49.6, 50.3, "2B. VÍA GLICOXIDATIVA CRÓNICA — α-Dicarbonilos (0–120 h)", color="#9A3412", fontsize=9.4, fontweight="bold", ha="center", va="top")
    ax.text(49.6, 45.2, "• D-Glucosa (1:100): Inerte a 120 h en fluorescencia, turbidez y DLS (1,0×)\n• Metilglioxal (1:100): Acumulación superlineal (∝ C¹·²²) de argpirimidina\n  (+2.753 RFU; α=7,03) con liberación de HCOOH + apagamiento FRET (8,7 Å)\n• Glioxal (1:100): Máxima dispersión DLS (18,9×; 102,6 kcps a 120 h) por\n  reticulación intermolecular GOLD⁺/GODIC (+HCOO⁻); precipitado a 100 μM\n• Neutralización catiónica (+4,80→+2,31) colapsa barrera DLVO (−77 %)", color="#1E293B", fontsize=7.2, ha="center", va="top", linespacing=1.40)

    _card(71.6, 21.0, 27.0, 65.5, "#ECFDF5", "#059669", "3. DISEÑO COMBINATORIO IN SILICO (72)\nCandidato Teórico Líder: OMG_072", "#065F46",
          ["Me₂N-dIle¹-L²-Dab³-Phe(4F)⁴-Flp⁵-", "Trp(5F)⁶,⁷-Flp⁸-Phe(4F)⁹-Dab¹⁰-Orn¹¹-Har¹²", "• 0/72 alertas PAINS | 9/12 no canónicos", "• Flp⁵,⁸ PPII (+2,12 kcal/mol barrera gauche)", "• Dab/Orn/Har: suprime argpirimidina/GOLD⁺", "• D-Ile¹ + Flp⁸ P1': bloquea ELANE/CTSG"],
          "Estimaciones teóricas vs. Nativo y Var. 3:\n• ΔG_bind +HOCl: −6,83 vs +2,26 / −3,53\n• IS +HOCl: 393,1 (11,1× Var. 3) | t₁/₂ 438 m\n• Validación escalonada: 045 → 054/071 → 072", "#D1FAE5", "#10B981")

    for xy1, xy2, col in [((30.0, 70.0), (28.0, 58.0), "#DC2626"), ((30.0, 36.5), (28.0, 48.0), "#D97706"), ((71.0, 58.0), (69.0, 70.0), "#059669"), ((71.0, 48.0), (69.0, 36.5), "#059669")]:
        ax.annotate("", xy=xy1, xytext=xy2, arrowprops=dict(arrowstyle="->", color=col, lw=2.5))

    ax.add_patch(FancyBboxPatch((1.8, 2.5), 96.6, 15.0, boxstyle="round,pad=0.4,rounding_size=1.2", fc="#F8FAFC", ec="#475569", lw=1.6))
    ax.text(50, 14.0, "CONCLUSIÓN CENTRAL Y PROYECCIÓN EXPERIMENTAL", color="#0F172A", fontsize=10.2, fontweight="bold", ha="center", va="center")
    ax.text(50, 7.6, f"La oxidación aguda por HOCl y la glicoxidación crónica por α-dicarbonilos desacoplan la estabilidad coloidal del omiganán (26 muestras DLS) por vías opuestas.\nEl modelo sustituto QSAR (R²_CV = 0,994), análisis MMPA/SALI y dinámica OBC2 a {dur_lbl} ns convergen en OMG_072 como candidato teórico líder para validación escalonada.", color="#334155", fontsize=8.6, ha="center", va="center", linespacing=1.35)

    out = FIG_MAIN / "Figure_00_Graphical_Abstract_Mechanisms_and_OMG072.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_figure_s12() -> Path:
    _set_style()
    df_sum = pd.read_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv")
    df_ts = pd.read_csv(DATA_COMP / "openmm_ns_timeseries_310K.csv")
    df_rmsf = pd.read_csv(DATA_COMP / "openmm_ns_per_residue_rmsf.csv")
    dur_lbl = _fmt_es(float(df_sum["Duracion_ns"].iloc[0]), 1)

    sys_order = [
        ("Omiganan_Nativo", "Omiganán Nativo (4×Trp, libre)", "#2563EB", "-"),
        ("Omiganan_Oxidado_HOCl", "Omiganán Oxidado (+HOCl, libre)", "#DC2626", "-"),
        ("Variante3_Tesis", "Variante 3 OMG_045 (libre)", "#D97706", "-"),
        ("OMG072_Control_Libre", "OMG_072 Control Libre (k = 0)", "#7C3AED", "--"),
        ("OMG072_Vanguard_PPII", "OMG_072 Preorganizado PPII (ψ₀ = 145°)", "#059669", "-"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.6), layout="constrained")

    ax = axes[0, 0]
    for k, lbl, col, ls in sys_order:
        sub = df_ts[df_ts["Sistema_MD_310K"] == k]
        ax.plot(sub["Tiempo_ns"], sub["RMSD_CA_A"], label=lbl, color=col, ls=ls, lw=1.6)
    ax.set_xlabel("Tiempo de producción en solvente implícito a 310,15 K (ns)", fontweight="bold")
    ax.set_ylabel("RMSD Cα respecto al mínimo (Å)", fontweight="bold")
    ax.set_title(f"A) Estabilidad Conformacional Cα (Amber14 / OBC2, {dur_lbl} ns)", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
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
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")
    ax.legend(frameon=True, facecolor="white", fontsize=7.8, loc="upper center")

    ax = axes[1, 0]
    for k, lbl, col, ls in sys_order:
        sub = df_ts[df_ts["Sistema_MD_310K"] == k]
        ax.plot(sub["Tiempo_ns"], sub["Rg_CA_A"], label=lbl, color=col, ls=ls, lw=1.55)
    ax.set_xlabel("Tiempo de producción en solvente implícito a 310,15 K (ns)", fontweight="bold")
    ax.set_ylabel("Radio de giro Cα Rg (Å)", fontweight="bold")
    ax.set_title("C) Evolución del Radio de Giro Cα (Rg)", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")

    ax = axes[1, 1]
    bp = ax.boxplot([df_ts[df_ts["Sistema_MD_310K"] == k]["Distancia_Diada_Res6_Res7_A"].values for k, _, _, _ in sys_order], patch_artist=True, tick_labels=["Nativo", "+HOCl", "Var. 3", "OMG_072\nLibre", "OMG_072\nPPII"])
    for patch, (_, _, col, _) in zip(bp["boxes"], sys_order):
        patch.set_facecolor(col); patch.set_alpha(0.75)
    for med in bp["medians"]:
        med.set_color("#0F172A"); med.set_linewidth(1.5)
    ax.set_ylabel("Distancia centroide Pos. 6–7 (Å)", fontweight="bold")
    ax.set_title("D) Cohesión de la Díada Aromática Central (Pos. 6–7)", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.25, ls="--")

    fig.suptitle("Trayectorias de Dinámica Molecular de Langevin en Solvente Implícito (Amber14 / OBC2) a 310,15 K", fontsize=12.0, fontweight="bold")
    out = FIG_SUPP / "Figure_S12_Full_OpenMM_310K_Langevin_MD_Trajectories.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def plot_figure_s13() -> Path:
    _set_style()

    def _ca(pdb_path: Path) -> np.ndarray:
        return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines() if l.startswith("ATOM") and l[12:16].strip() == "CA"])

    ref = _ca(STRUCT_PEP / "Omiganan_Native_minimized.pdb")
    r_ox, _ = _kabsch_rmsd(_ca(STRUCT_PEP / "Omiganan_Oxidized_HOCl_minimized.pdb"), ref)
    r_v3, _ = _kabsch_rmsd(_ca(STRUCT_PEP / "Variant3_minimized.pdb"), ref)
    r_072f, _ = _kabsch_rmsd(_ca(STRUCT_PEP / "OMG_072_Unrestrained_minimized.pdb"), ref)
    r_072p, _ = _kabsch_rmsd(_ca(STRUCT_PEP / "OMG_072_PPII_minimized.pdb"), ref)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.0, 6.2), layout="constrained")
    ax1.imshow(Image.open(PYMOL_DIR / "render_Four_State_Superposition.png").convert("RGB"))
    ax1.axis("off")
    ax1.set_title("A) Superposición Conformacional Cα de Mínimos Amber14 / OBC2 (PyMOL)", fontsize=10.4, fontweight="bold", pad=8)
    ax1.text(0.5, -0.02, f"Azul: Nativo | Salmón: +HOCl (RMSD {_fmt_es(r_ox, 2)} Å) | Verde bosque: Var. 3 ({_fmt_es(r_v3, 2)} Å) | Verde azulado: OMG_072 ({_fmt_es(r_072f, 2)} Å libre / {_fmt_es(r_072p, 2)} Å PPII)", transform=ax1.transAxes, ha="center", va="top", fontsize=7.9, fontweight="bold", color="#0F172A", bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#475569", lw=1.0))

    ax2.imshow(Image.open(PYMOL_DIR / "render_OMG072_hexafluorinated_19FNMR.png").convert("RGB"))
    ax2.axis("off")
    ax2.set_title("B) Escudo Electrónico Hexafluorado ¹⁹F-RMN del Candidato OMG_072", fontsize=10.4, fontweight="bold", pad=8)
    ax2.text(0.5, -0.02, "Modelo atómico completo ETKDGv3 / Amber14 (esferas verde lima = 6 núcleos ortogonales ¹⁹F)", transform=ax2.transAxes, ha="center", va="top", fontsize=8.1, fontweight="bold", color="#065F46", bbox=dict(boxstyle="round,pad=0.35", fc="#ECFDF5", ec="#059669", lw=1.0))

    fig.suptitle("Visualización Estructural Tridimensional en PyMOL: Superposición Multieje y Arquitectura Teranóstica de OMG_072", fontsize=12.0, fontweight="bold", color="#0F172A")
    out = FIG_SUPP / "Figure_S13_PyMOL_3D_Superposition_Four_States_and_19FNMR.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def run(render_figures: bool = True, simulate_md: bool = False, prod_ns: float = 5.0, platform_name: str = "auto") -> dict:
    if simulate_md:
        run_openmm_simulation(prod_ns=prod_ns, platform_name=platform_name)
    metrics = analyze_md_trajectories()
    print(
        f"[07] Dinámica molecular OBC2 ({metrics['duration_ns']:.1f} ns): delta Rg oxidado = {metrics['oxidized_rg_delta_pct']} %; "
        f"RMSF 5/8 OMG_072 libre = {metrics['omg072_free_hinge_A']} A vs PPII = {metrics['omg072_ppii_hinge_A']} A ({metrics['ppii_reduction_vs_free_pct']} %)"
    )
    if render_figures:
        metrics["figure_00"] = str(plot_figure_00().relative_to(REPO_ROOT))
        metrics["figure_11"] = str(plot_figure_11().relative_to(REPO_ROOT))
        metrics["figure_s12"] = str(plot_figure_s12().relative_to(REPO_ROOT))
        metrics["figure_s13"] = str(plot_figure_s13().relative_to(REPO_ROOT))
    return metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Análisis y simulación de dinámica molecular OpenMM (Amber14/OBC2)")
    parser.add_argument("--simulate", action="store_true", help="Re-ejecuta las simulaciones MD antes de graficar")
    parser.add_argument("--ns", type=float, default=5.0, help="Duración por sistema en nanosegundos")
    parser.add_argument("--platform", type=str, default="auto", help="Plataforma OpenMM (auto, CUDA, OpenCL, CPU)")
    parser.add_argument("--no-figures", action="store_true", help="Omite la generación de figuras")
    args = parser.parse_args()
    run(render_figures=not args.no_figures, simulate_md=args.simulate, prod_ns=args.ns, platform_name=args.platform)
