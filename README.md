# Oxidative and Glycoxidative Remodeling of Omiganan (`omiganan-redox-glycoxidation-2026`)

Reproducible bioinformatics, cheminformatics, 3D structural biophysics, and *in vitro* biostatistics pipeline accompanying the B.Sc. Biotechnology thesis:

> **Efecto de la modificación oxidativa y glicoxidativa sobre la estructura, agregación y función del péptido antimicrobiano omiganán**  
> Sebastián Andrés Tamburini Arcos — Escuela de Biotecnología, Facultad de Ciencias, Ingeniería y Tecnología, Universidad Mayor, Santiago, Chile (2026).

This repository provides all curated experimental measurements, external database annotations, combinatorial peptidomimetic datasets (`OMG_001`–`OMG_072`), 3D coordinates/trajectories, docked protease complexes, publication figures, and portable verification scripts required for peer reviewers and thesis committee members to inspect and replicate every quantitative finding.

---

## Scientific Scope and Key Findings

Trp/Arg-rich antimicrobial dodecapeptides such as clinical **omiganan** (`MBI-226`, `ILRWPWWPWRRK-NH2`) face severe chemical stress in infected and inflamed wounds from neutrophil myeloperoxidase-derived **hypochlorous acid (`HOCl`)** and reactive alpha-dicarbonyls (**methylglyoxal `MGO`**, **glyoxal**). Integrating *in vitro* spectroscopy/DLS with multi-scale *in silico* engineering establishes four core mechanisms:

1. **Biphasic Indole Oxidation & DLVO Colloidal Collapse (`HOCl`):** Four Trp residues act as a sacrificial redox sink that suppresses free chloramines up to a `1:20` molar ratio (`0.0 uM eq.` vs `467.6 uM eq.` in L-lysine, *p* = `2.38e-6`). Saturation at `1:50` (`405.5 +/- 103.0 uM eq.`) chlorinates free amines (`Cl2N-Ile1`), collapses electrostatic repulsion, and yields monodisperse Mie spheres (`733.8–1062.3 nm`, `PDI < 0.20`).
2. **Dicarbonyl Divergence (`MGO` vs. Glyoxal vs. Glucose):** Glucose shows chemical inertness over `120 h`, whereas `MGO` drives superlinear argpyrimidine formation (ANOVA `F = 45.63`, *p* = `2.24e-5`) and Förster resonance energy transfer (`FRET`) indole quenching, and glyoxal promotes intermolecular cross-linking (`39.2x` DLS `DCR` increase at `120 h`; macroscopic precipitation at `100 uM`).
3. **Protease Sensitization (`ELANE` / `CTSG`):** N-terminal dichlorination abates `ELANE` (`PDB 3Q76`) binding strain (`17.44 -> 1.57 kcal/mol`) and positions `Cl2N-Ile1` `2.02 A` from the `Gly193` oxyanion hole.
4. **Combinatorial Engineering of `OMG_072` (`N = 72`):** Full-factorial enumeration across 4 N-caps, 3 cationic scaffolds, 3 aromatic wedges, and 2 proline hinges (`OMG_001`–`OMG_072`) converges on **`OMG_072`** as the Pareto Rank-1 leader (`MPO = 0.990`), outperforming both native omiganan (`OMG_001`) and canonical Variant 3 (`OMG_045`):

| Peptide Variant | Sequence | Net Charge (pH 7.4) | `dG_bind` post-`HOCl` (kcal/mol) | `IS` post-`HOCl` (`HC50/MIC90`) | Protease `t1/2` (min) | FRET Quenching Risk (%) | Resilience Score / Pareto |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`OMG_001`** (Native Omiganan) | `H-I-L-R-W-P-W-W-P-W-R-R-K-NH2` | `+4.80` | `+2.26` | `0.6` | `9.5` | `96.4%` | `8.30` (Rank 8) |
| **`OMG_045`** (Canonical Variant 3) | `Me2N-I-L-K-F-P-W-W-P-F-K-R-R-NH2` | `+4.90` | `-3.53` | `35.5` | `81.5` | `12.2%` | `63.55` (Rank 3) |
| **`OMG_072`** (Pareto Leader, theoretical) | `Me2N-dI-L-Dab-Phe(4F)-Flp-Trp(5F)-Trp(5F)-Flp-Phe(4F)-Dab-Orn-Har-NH2` | `+4.82` | **`-6.83`** | **`393.1`** | **`437.6`** | **`1.4%`** | **`93.96` (Rank 1)** |

*Note on RP-HPLC & Methodological Scope:* Analytical RP-HPLC characterization (`Figure 1A`, `t_R = 37.8 min`) monitors PDA channels **`CH9` (`240 nm`, blue trace — peptide/aromatic absorption shoulder selected to avoid PDA saturation at semi-preparative load)** and **`CH10` (`280 nm`, red trace)**. Chemical modifications and colloidal aggregation (26 DLS samples) were measured experimentally *in vitro*, whereas `dG_bind`, `MIC90`, `HC50`, `IS`, and `t1/2` across `OMG_001`–`OMG_072` are theoretical *in silico* estimates pending stepwise experimental validation (`OMG_045 -> OMG_054/OMG_071 -> OMG_072`). QSAR models (`RidgeCV` `R2_CV = 0.994`) serve strictly as **surrogate sensitivity models** over the biophysical design space, AutoDock Vina `dG_dock` and MMFF94s `dE_strain` are reported independently on isolated `P1–P1'` fragments, and OpenMM Langevin MD (`Amber14 / OBC2`, `310.15 K`, `5.0 ns/system`, `25.0 ns` total) maps non-canonical `OMG_072` residues onto their canonical L-surrogate topology (`I-L-K-F-P-W-W-P-F-K-K-R`) and explicitly contrasts `OMG072_Control_Libre (k = 0)` against the preorganized `PPII` model (`psi0 = 145 deg`). For optional extended `100 ns` explicit-GPU runs, see [`scripts/run_md_100ns_gpu.py`](scripts/run_md_100ns_gpu.py).

---

## Repository Structure

```text
omiganan-redox-glycoxidation-2026/
├── data/
│   ├── experimental/              # RP-HPLC, glycoxidation, HOCl, TNB 96-well A412, and strictly 26 validated DLS samples
│   ├── external_annotations/      # PubChem, stoichiometry R1-R6, ChEMBL, wound proteome atlas, Reactome pathways
│   └── computed_tables/           # SASA/FRET, 72-variant catalog, QSAR benchmarks, 288 MMPA pairs, SALI, Vina, MD
├── structures/
│   ├── peptides_and_nmr_templates/# 3D PDB models (1QXQ/1G89 NMR templates, MMFF94s, OpenMM minimized states, OMG_072)
│   ├── openmm_trajectories_310K/  # Multi-frame 310.15 K Langevin MD trajectories (Amber14 + OBC2)
│   ├── protease_docking_and_alphafold/ # Protonated ELANE (3Q76), CTSG (1CGH), docked SDF/PDBQT poses, AlphaFold v6 CIFs
│   └── pymol_sessions_and_mechanisms/  # Interactive PyMOL sessions (.pse) and ACS-1996 ChemDraw schemes (.cdxml)
├── figures/
│   ├── main_manuscript/           # 300-DPI main thesis figures (Figure_00 to Figure_11)
│   └── supplementary_annex/       # 300-DPI supplementary figures (Figure_S01 to Figure_S13)
├── scripts/                         # Utility scripts: Figure regeneration, 100 ns GPU MD template, and cross-audit (`audit_consistency.py`)
├── src/                             # Path-portable replication scripts (Stages 01-06, 05b nanosecond MD, run_all_verifications.py)
├── docs/                          # Thesis Traceability Map (ES <-> EN) and Mathematical Equations Reference
├── CITATION.cff
├── LICENSE                        # MIT License
├── environment.yml
├── requirements.txt
└── README.md
```

---

## Quickstart & One-Command Replication

### 1. Environment Setup
The core verification pipeline (`Stages 01–06`) requires only standard scientific Python (`numpy`, `scipy`, `pandas`, `matplotlib`, `pillow`). Full-atom SMILES/QED/PAINS re-generation and live QSAR regression additionally activate when `rdkit` and `scikit-learn` are present.

```bash
git clone https://github.com/t4mb1/omiganan-redox-glycoxidation-2026.git
cd omiganan-redox-glycoxidation-2026

# Option A: Minimal core stack
pip install -r requirements.txt

# Option B: Full cheminformatics & MD stack via Conda
conda env create -f environment.yml
conda activate omiganan-redox-2026
```

### 2. Run Full Pipeline Audit
```bash
python src/run_all_verifications.py
```

Individual modules can also be executed independently:
- `python src/01_in_vitro_biostatistics_and_dls_qc.py` — RP-HPLC (`CH9 = 240 nm`, `CH10 = 280 nm`) verification, 120 h ANOVA/Tukey HSD, HOCl biphasic & Ångström analysis, TNB *t*-test, and strict 26-sample DLS audit (`18.9x` `120 h/0 h` intraserie; `39.2x` vs. `120 h` control).
- `python src/02_reaction_stoichiometry_and_fret_sasa.py` — Exact elemental conservation (`Δatoms = 0`) for reactions `R1–R6` and 3D Trp–Arg FRET calculations from `1QXQ` / minimized coordinates.
- `python src/03_combinatorial_library_72_and_pareto.py` — Full-factorial enumeration (`4 x 3 x 3 x 2 = 72`), theoretical biophysical scoring, and multi-objective Pareto ranking.
- `python src/04_qsar_benchmark_mmpa_and_sali.py` — Surrogate QSAR sensitivity analysis (`RidgeCV` Nested 5-Fold `R2 = 0.994`), Bemis-Murcko scaffold rank preservation (`r = 0.968`, `rho = 0.986`), 288 MMPA pairs, and top SALI discontinuities on the theoretical design surface.
- `python src/05_3d_biophysics_docking_contacts_and_md.py` — Direct parsing of protease PDBs (`3Q76`, `1CGH`), docked `.sdf` poses (`71/108` contacts `<= 3.50 A`, `Gly193` `2.02 A`), decoupled Vina `dG_dock` / MMFF94s `dE_strain` on isolated `P1–P1'` fragments, and `5.0 ns/system` (`25.0 ns` total) `310.15 K` OpenMM `Amber14/OBC2` trajectory geometry (`OMG072_Control_Libre k = 0` vs `PPII`).
- `python src/05b_run_openmm_nanosecond_md.py` — Runs the packed 5-system `5.0 ns/system` implicit-solvent (`Amber14/OBC2`) MD protocol and regenerates `Figure S12`.
- `python scripts/audit_consistency.py` — Automated cross-audit verifying CSV, figure, README, and manuscript consistency (`[PASS]` = exit `0`).
- `python src/06_generate_publication_figures.py` — Renders verification plots into `figures/reproduced_check/`.

---

## Data Integrity & Traceability Notes
- **Strict 26-Sample DLS Policy:** Every DLS analysis in this repository strictly uses the **26 effectively worked measurements at 20 uM** (`20` chronic glycoxidation `0–120 h` + `6` acute `HOCl` `0–24 h`), excluding the 54 exploratory pre-screen runs.
- **Thesis Cross-Reference:** Complete Spanish-to-English mapping from Thesis Sections `3.1`–`4.6`, Main Tables `Tabla 1`–`Tabla 10`, Main Figures `Figura 1`–`Figura 11`, Supplementary Tables `Tabla S1`–`Tabla S15`, and Supplementary Figures `Figura S1`–`Figura S13` is documented in [`docs/THESIS_TRACEABILITY_MAP.md`](docs/THESIS_TRACEABILITY_MAP.md).

---

## Funding & Acknowledgments
This research was supported by ANID Chile and institutional grants **Fondecyt Regular 1241229**, **Fondecyt Regular 1260967**, and **Avanza UC AV25006**.
