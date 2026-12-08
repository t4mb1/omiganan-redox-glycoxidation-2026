"""
Acoplamiento molecular desacoplado en proteasas (ELANE 3Q76 y CTSG 1CGH).

Evalúa las distancias atómicas mínimas en los sitios activos (<= 3,50 A y <= 4,50 A)
desde las poses acopladas (.sdf) de fragmentos P1-P1' y reporta de manera independiente
la afinidad empírica (AutoDock Vina) y la tensión relativa (MMFF94s).
"""

from pathlib import Path
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_COMP = REPO_ROOT / "data" / "computed_tables"
STRUCT_DOCK = REPO_ROOT / "structures" / "protease_docking_and_alphafold"


def parse_pdb_heavy_atoms(pdb_path: Path) -> list[tuple[str, str, str, str, np.ndarray]]:
    atoms = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            aname = line[12:16].strip()
            resname = line[17:20].strip()
            resnum = line[22:26].strip()
            elem = (line[76:78].strip() or aname[0]).upper()
            if elem != "H":
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
                atoms.append((resname, resnum, aname, elem, xyz))
    return atoms


def parse_sdf_pose1_heavy_atoms(sdf_path: Path) -> list[tuple[str, np.ndarray]]:
    lines = sdf_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    try:
        n_atoms = int(lines[3][:3].strip())
    except ValueError:
        n_atoms = int(lines[3].split()[0])
    atoms = []
    for line in lines[4 : 4 + n_atoms]:
        parts = line.split()
        if parts[3].upper() != "H":
            atoms.append((parts[3].upper(), np.array([float(parts[0]), float(parts[1]), float(parts[2])], dtype=float)))
    return atoms


def analyze_protease_docking() -> dict:
    rec_hne = parse_pdb_heavy_atoms(STRUCT_DOCK / "ELANE_3Q76_receptor_pH74.pdb")
    rec_ctsg = parse_pdb_heavy_atoms(STRUCT_DOCK / "CTSG_1CGH_receptor_pH74.pdb")

    cl2n_coords = np.array([a[1] for a in parse_sdf_pose1_heavy_atoms(STRUCT_DOCK / "poses_ELANE_3Q76" / "HNE_HOCl50_Cl2N_Ile_Leu_docked.sdf")])
    gly193_coords = np.array([a[4] for a in rec_hne if a[0] == "GLY" and a[1] == "193"])
    d_gly193 = float(np.min(np.linalg.norm(cl2n_coords[:, None, :] - gly193_coords[None, :, :], axis=2)))

    decoy_coords = np.array([a[1] for a in parse_sdf_pose1_heavy_atoms(STRUCT_DOCK / "poses_CTSG_1CGH" / "CTSG_OMG072_5FTrp7_Flp8_docked.sdf")])
    ser195_coords = np.array([a[4] for a in rec_ctsg if a[0] == "SER" and a[1] == "195"])
    d_ser195 = float(np.min(np.linalg.norm(decoy_coords[:, None, :] - ser195_coords[None, :, :], axis=2)))

    df_s14 = pd.read_csv(DATA_COMP / "autodock_vina_protease_docking_and_strain.csv")
    df_s14b = pd.read_csv(DATA_COMP / "active_site_heavy_atom_contacts_elane_ctsg.csv")

    return {
        "ELANE_HOCl50_Gly193_contact_A": round(d_gly193, 2),
        "CTSG_OMG072_decoy_Ser195_contact_A": round(d_ser195, 2),
        "n_poses": len(df_s14),
        "n_contacts_3p5A": int((df_s14b["Distancia_Minima_A"] <= 3.50).sum()),
        "n_pairs_4p5A": len(df_s14b),
    }


def run(render_figures: bool = True) -> dict:
    del render_figures
    res = analyze_protease_docking()
    print(
        f"[06] Proteasas ({res['n_poses']} poses P1-P1'): ELANE Cl2N-Ile1->Gly193 = {res['ELANE_HOCl50_Gly193_contact_A']} A; "
        f"CTSG señuelo->Ser195 = {res['CTSG_OMG072_decoy_Ser195_contact_A']} A; "
        f"contactos <=3,50 A = {res['n_contacts_3p5A']}/{res['n_pairs_4p5A']}"
    )
    return res


if __name__ == "__main__":
    run()
