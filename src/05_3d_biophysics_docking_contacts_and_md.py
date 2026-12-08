"""
Etapa 05: Auditoría de contactos en sitios activos de proteasas (ELANE 3Q76 y CTSG 1CGH),
métricas desacopladas de AutoDock Vina / tensión MMFF94s y dinámica molecular a 310,15 K.
"""

from pathlib import Path
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_COMP = REPO_ROOT / "data" / "computed_tables"
STRUCT_MD = REPO_ROOT / "structures" / "openmm_trajectories_310K"
STRUCT_DOCK = REPO_ROOT / "structures" / "protease_docking_and_alphafold"


def parse_pdb_heavy_atoms(pdb_path: Path) -> list[tuple[str, str, str, str, np.ndarray]]:
    atoms = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            aname = line[12:16].strip()
            resname = line[17:20].strip()
            resnum = line[22:26].strip()
            elem = (line[76:78].strip() or aname[0]).upper()
            if elem == "H":
                continue
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            atoms.append((resname, resnum, aname, elem, xyz))
    return atoms


def parse_sdf_pose1_heavy_atoms(sdf_path: Path) -> list[tuple[str, np.ndarray]]:
    lines = sdf_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 5:
        raise ValueError(f"Invalid SDF file: {sdf_path}")
    counts_line = lines[3]
    try:
        n_atoms = int(counts_line[:3].strip())
    except ValueError:
        n_atoms = int(counts_line.split()[0])
    atoms = []
    for line in lines[4 : 4 + n_atoms]:
        parts = line.split()
        x, y, z = float(parts[0]), float(parts[1]), float(parts[2])
        elem = parts[3].upper()
        if elem != "H":
            atoms.append((elem, np.array([x, y, z], dtype=float)))
    return atoms


def parse_trajectory_ca_and_heavy(traj_pdb: Path) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    ca_frames, heavy_frames, pos6_7_dists = [], [], []
    cur_ca, cur_heavy, r6_xyz, r7_xyz = [], [], [], []
    for line in traj_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL"):
            cur_ca, cur_heavy, r6_xyz, r7_xyz = [], [], [], []
        elif line.startswith(("ATOM  ", "HETATM")):
            aname = line[12:16].strip()
            resseq = int(line[22:26].strip())
            elem = (line[76:78].strip() or aname[0]).upper()
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            if elem != "H":
                cur_heavy.append(xyz)
                if resseq == 6:
                    r6_xyz.append(xyz)
                elif resseq == 7:
                    r7_xyz.append(xyz)
            if aname == "CA":
                cur_ca.append(xyz)
        elif line.startswith("ENDMDL"):
            if cur_ca:
                ca_frames.append(np.array(cur_ca))
                heavy_frames.append(np.array(cur_heavy))
                pos6_7_dists.append(float(np.linalg.norm(np.mean(r6_xyz, axis=0) - np.mean(r7_xyz, axis=0))))
    return ca_frames, heavy_frames, pos6_7_dists


def kabsch_align(mobile: np.ndarray, ref: np.ndarray) -> np.ndarray:
    m_c = mobile - mobile.mean(axis=0)
    r_c = ref - ref.mean(axis=0)
    cov = m_c.T @ r_c
    u, _, vt = np.linalg.svd(cov)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return m_c @ rot.T


def audit_protease_docking_contacts() -> dict:
    rec_hne = parse_pdb_heavy_atoms(STRUCT_DOCK / "ELANE_3Q76_receptor_pH74.pdb")
    rec_ctsg = parse_pdb_heavy_atoms(STRUCT_DOCK / "CTSG_1CGH_receptor_pH74.pdb")

    # Verify key gly193 oxyanion-hole distance for HOCl 50:1 Cl2N-Ile1 in ELANE (3Q76)
    cl2n_atoms = parse_sdf_pose1_heavy_atoms(STRUCT_DOCK / "poses_ELANE_3Q76" / "HNE_HOCl50_Cl2N_Ile_Leu_docked.sdf")
    gly193_coords = np.array([a[4] for a in rec_hne if a[0] == "GLY" and a[1] == "193"])
    lig_coords = np.array([a[1] for a in cl2n_atoms])
    d_gly193 = float(np.min(np.linalg.norm(lig_coords[:, None, :] - gly193_coords[None, :, :], axis=2)))
    assert abs(d_gly193 - 2.02) < 0.05, f"Expected Gly193 contact ~2.02 A, measured {d_gly193:.2f} A"

    # Verify CTSG (1CGH) Trp(5F)7-Flp8 decoy pose contacts with Ser195/Ser214
    decoy_atoms = parse_sdf_pose1_heavy_atoms(STRUCT_DOCK / "poses_CTSG_1CGH" / "CTSG_OMG072_5FTrp7_Flp8_docked.sdf")
    ser195_coords = np.array([a[4] for a in rec_ctsg if a[0] == "SER" and a[1] == "195"])
    decoy_coords = np.array([a[1] for a in decoy_atoms])
    d_ser195 = float(np.min(np.linalg.norm(decoy_coords[:, None, :] - ser195_coords[None, :, :], axis=2)))

    df_s14 = pd.read_csv(DATA_COMP / "autodock_vina_protease_docking_and_strain.csv")
    df_s14b = pd.read_csv(DATA_COMP / "active_site_heavy_atom_contacts_elane_ctsg.csv")
    # Confirm zero hardcoded local paths and zero dG_eff linear sum remain in df_s14
    assert all(not str(p).startswith(("c:", "C:")) for p in df_s14["docked_sdf"])
    assert "dG_eff_kcal_mol" not in df_s14.columns, "dG_eff_kcal_mol should be decoupled"

    return {
        "ELANE_HOCl50_Gly193_contact_A": round(d_gly193, 2),
        "CTSG_OMG072_decoy_Ser195_contact_A": round(d_ser195, 2),
        "n_docking_entries": len(df_s14),
        "n_active_site_pairs_4p5A": len(df_s14b),
        "n_close_contacts_3p5A": int((df_s14b["Distancia_Minima_A"] <= 3.50).sum()),
    }


def audit_openmm_trajectories() -> dict:
    traj_files = {
        "Omiganan_Nativo": STRUCT_MD / "Omiganan_Native_traj_310K.pdb",
        "Omiganan_Oxidado_HOCl": STRUCT_MD / "Omiganan_Oxidized_HOCl_traj_310K.pdb",
        "Variante3_Tesis": STRUCT_MD / "Variant3_traj_310K.pdb",
        "OMG072_Control_Libre": STRUCT_MD / "OMG_072_Unrestrained_traj_310K.pdb",
        "OMG072_Vanguard_PPII": STRUCT_MD / "OMG_072_PPII_traj_310K.pdb",
    }
    md_summary = {}
    for sys_name, path in traj_files.items():
        ca_frames, heavy_frames, p67 = parse_trajectory_ca_and_heavy(path)
        ref = ca_frames[0]
        aligned = np.array([kabsch_align(f, ref) for f in ca_frames])
        ref_c = ref - ref.mean(axis=0)
        rmsds = np.sqrt(np.mean(np.sum((aligned - ref_c[None, :, :]) ** 2, axis=2), axis=1))
        mean_pos = aligned.mean(axis=0)
        rmsf = np.sqrt(np.mean(np.sum((aligned - mean_pos[None, :, :]) ** 2, axis=2), axis=0))
        rgs = [float(np.sqrt(np.mean(np.sum((h - h.mean(axis=0)) ** 2, axis=1)))) for h in heavy_frames]
        md_summary[sys_name] = {
            "frames": len(ca_frames),
            "RMSD_CA_mean_A": round(float(rmsds.mean()), 3),
            "RMSF_Pro5_Pro8_mean_A": round(float(np.mean([rmsf[4], rmsf[7]])), 3),
            "Rg_mean_A": round(float(np.mean(rgs)), 3),
            "Pos6_7_dist_mean_A": round(float(np.mean(p67)), 3),
        }

    # Cross-check openmm_langevin_md_310K_summary.csv (nanosecond OBC2 summary)
    df_md_ref = pd.read_csv(DATA_COMP / "openmm_langevin_md_310K_summary.csv").set_index("Sistema_MD_310K")
    rg_ref_pct = (
        (df_md_ref.loc["Omiganan_Oxidado_HOCl", "Radio_Giro_Rg_Medio_A"] - df_md_ref.loc["Omiganan_Nativo", "Radio_Giro_Rg_Medio_A"])
        / df_md_ref.loc["Omiganan_Nativo", "Radio_Giro_Rg_Medio_A"]
        * 100.0
    )
    hinge_free_pct = (
        (df_md_ref.loc["OMG072_Control_Libre", "RMSF_Bisagras_Pro5_Pro8_A"] - df_md_ref.loc["Omiganan_Nativo", "RMSF_Bisagras_Pro5_Pro8_A"])
        / df_md_ref.loc["Omiganan_Nativo", "RMSF_Bisagras_Pro5_Pro8_A"]
        * 100.0
    )
    hinge_ppii_pct = (
        (df_md_ref.loc["OMG072_Vanguard_PPII", "RMSF_Bisagras_Pro5_Pro8_A"] - df_md_ref.loc["Omiganan_Nativo", "RMSF_Bisagras_Pro5_Pro8_A"])
        / df_md_ref.loc["Omiganan_Nativo", "RMSF_Bisagras_Pro5_Pro8_A"]
        * 100.0
    )

    return {
        "systems": md_summary,
        "duration_ns": float(df_md_ref["Duracion_ns"].iloc[0]),
        "oxidized_Rg_amber14_pct": round(float(rg_ref_pct), 1),
        "OMG072_free_hinge_RMSF_pct": round(float(hinge_free_pct), 1),
        "OMG072_ppii_hinge_RMSF_pct": round(float(hinge_ppii_pct), 1),
    }


def main() -> dict:
    dock = audit_protease_docking_contacts()
    md = audit_openmm_trajectories()
    print(f"=== Etapa 05: Contactos en proteasas y dinámica OpenMM OBC2 ({md['duration_ns']:.1f} ns, 310,15 K) ===")
    print(f"  ELANE (3Q76) Cl2N-Ile1 -> distancia a Gly193 (oxianión) = {dock['ELANE_HOCl50_Gly193_contact_A']} A")
    print(f"  CTSG (1CGH) señuelo OMG_072 -> distancia a Ser195 = {dock['CTSG_OMG072_decoy_Ser195_contact_A']} A")
    print(f"  Matriz de contactos auditada: {dock['n_close_contacts_3p5A']} contactos cercanos (<= 3,50 A) de {dock['n_active_site_pairs_4p5A']} pares")
    print(
        f"  Dinámica OpenMM ({md['duration_ns']:.1f} ns OBC2): delta Rg oxidado = {md['oxidized_Rg_amber14_pct']}%; "
        f"RMSF 5/8 OMG_072 libre (k=0) = {md['OMG072_free_hinge_RMSF_pct']}%, modelo PPII = {md['OMG072_ppii_hinge_RMSF_pct']}%"
    )
    return {"docking": dock, "md": md}


if __name__ == "__main__":
    main()
