# Thesis Traceability Map (Spanish Thesis <-> English Repository)

This guide maps every chapter, table, and figure of the hardened integrated thesis (`escrito_v2.0_blindado.docx`, 78 pages) to its exact reproducible dataset, 3D structure, figure asset, and Python module in this repository.

---

## 1. Pipeline Script Correspondence

| Thesis Sections | Topic | Repository Script | Primary Inputs |
| :--- | :--- | :--- | :--- |
| `3.1–3.5`, `4.1–4.5` | RP-HPLC, fluorescence kinetics, TNB chloramines, Ångström turbidity, 26 DLS QC | [`src/01_in_vitro_biostatistics_and_dls_qc.py`](../src/01_in_vitro_biostatistics_and_dls_qc.py) | `data/experimental/*.csv` |
| `3.6`, `4.6` (Mechanisms & FRET) | Elemental stoichiometry `R1–R6` (`Δatoms = 0`), `1QXQ` SASA & FRET network | [`src/02_reaction_stoichiometry_and_fret_sasa.py`](../src/02_reaction_stoichiometry_and_fret_sasa.py) | `reaction_stoichiometry_prochirality_R1_R6.csv`, `1QXQ_NMR_reference_CP11.pdb` |
| `3.6`, `4.6` (Combinatorial Library) | Factorial enumeration (`OMG_001–OMG_072`), thermodynamics, Pareto & MPO | [`src/03_combinatorial_library_72_and_pareto.py`](../src/03_combinatorial_library_72_and_pareto.py) | `combinatorial_library_72_dodecapeptides.csv` |
| `3.6`, `4.6` (ML & SAR) | Nested 5-Fold QSAR, Bemis-Murcko extrapolation, 288 MMPA pairs, SALI cliffs | [`src/04_qsar_benchmark_mmpa_and_sali.py`](../src/04_qsar_benchmark_mmpa_and_sali.py) | `qsar_*.csv`, `mmpa_*.csv`, `sali_*.csv` |
| `3.6`, `4.6` (3D Biophysics) | `ELANE (3Q76)` & `CTSG (1CGH)` contacts/decoupled strain, `5.0 ns` `310.15 K` OpenMM `OBC2` MD | [`src/05_3d_biophysics_docking_contacts_and_md.py`](../src/05_3d_biophysics_docking_contacts_and_md.py) & [`src/05b_run_openmm_nanosecond_md.py`](../src/05b_run_openmm_nanosecond_md.py) | `structures/protease_docking_and_alphafold/`, `structures/openmm_trajectories_310K/` |
| All visual checks | Verification rendering of chromatograms, DLS kinetics, Pareto frontier | [`src/06_generate_publication_figures.py`](../src/06_generate_publication_figures.py) | Curated CSVs in `data/` |

---

## 2. Main Manuscript Figures (`Figura 1`–`Figura 11`)

| Thesis Figure | Repository File (`figures/main_manuscript/`) |
| :--- | :--- |
| Graphical Abstract (Summary) | `Figure_00_Graphical_Abstract_Mechanisms_and_OMG072.png` |
| `Figura 1` (RP-HPLC & ESI-ITMS) | `Figure_01_Analytical_Characterization_RP_HPLC_ESI_ITMS.png` |
| `Figura 2` (Glycoxidation 120 h) | `Figure_02_Glycoxidation_Fluorescence_Kinetics_120h.png` |
| `Figura 3` (HOCl Biphasic & CSM) | `Figure_03_HOCl_Biphasic_Oxidation_and_RedShift.png` |
| `Figura 4` (TNB Chloramines) | `Figure_04_TNB_Chloramine_Quantification_Indole_Sink.png` |
| `Figura 5` (Ångström Turbidity) | `Figure_05_Spectral_Turbidimetry_and_Angstrom_Exponent.png` |
| `Figura 6` (DLS 26 Samples) | `Figure_06_Colloidal_Dynamics_DLS_26_Validated_Samples.png` |
| `Figura 7` (Redox/AGE Atlas) | `Figure_07_Structural_Atlas_Redox_and_AGE_Adducts.png` |
| `Figura 8` (ChEMBL & Wound Proteome) | `Figure_08_ChEMBL_Clinical_Positioning_and_Wound_Proteome.png` |
| `Figura 9` (Pareto & QSAR) | `Figure_09_Pareto_Optimization_QSAR_and_Leader_OMG072.png` |
| `Figura 10` (MMPA & SALI) | `Figure_10_MMPA_Transformation_Landscape_and_SALI_Cliffs.png` |
| `Figura 11` (Docking & OpenMM MD) | `Figure_11_3D_Biophysics_Protease_Docking_and_OpenMM_MD.png` |

---

## 3. Supplementary Annex Tables (`Tabla S1`–`Tabla S15`)

| Thesis Table | Repository File |
| :--- | :--- |
| `Tabla S1` | `data/experimental/glycoxidation_kinetics_0_120h.csv` |
| `Tabla S2` | `data/experimental/hocl_biphasic_oxidation_0_60min.csv` |
| `Tabla S3` | `data/experimental/tnb_chloramine_96well_raw_a412.csv` |
| `Tabla S4` (Strict 26 DLS) | `data/experimental/dls_26_validated_measurements.csv` |
| `Tabla S5` | `data/external_annotations/pubchem_standardized_species.csv` |
| `Tabla S6` | `data/external_annotations/reaction_stoichiometry_prochirality_R1_R6.csv` |
| `Tabla S7A` | `data/external_annotations/chembl_clinical_indications.csv` |
| `Tabla S7B` | `data/external_annotations/chembl_antimicrobial_mic_35_pathogens.csv` |
| `Tabla S8` | `data/external_annotations/reactome_enriched_pathways.csv` |
| `Tabla S9` | `data/computed_tables/sasa_and_fret_network_native_1qxq.csv` |
| `Tabla S10` (`N = 72`) | `data/computed_tables/combinatorial_library_72_dodecapeptides.csv` |
| `Tabla S11` | `data/computed_tables/qsar_nested_5fold_benchmark_25_models.csv` & `qsar_bemis_murcko_scaffold_extrapolation.csv` |
| `Tabla S12A` | `data/computed_tables/mmpa_single_factor_288_pairs.csv` |
| `Tabla S12B` | `data/computed_tables/sali_top30_activity_cliffs.csv` |
| `Tabla S13` | `data/computed_tables/ensemble_3d_pmi_asphericity_entropy.csv` |
| `Tabla S14A` | `data/computed_tables/autodock_vina_protease_docking_and_strain.csv` |
| `Tabla S14B` | `data/computed_tables/active_site_heavy_atom_contacts_elane_ctsg.csv` |
| `Tabla S15` | Mapped below in Section 4 (`Figure_S01`–`Figure_S13`) |

---

## 4. Supplementary Annex Figures (`Figura S1`–`Figura S13`)

Following editorial consolidation in the final manuscript (moving RP-HPLC and ESI-ITMS into unified Main `Figura 1`), the 13 supplementary figures correspond cleanly one-to-one as follows:

| Thesis Annex Figure | Repository File (`figures/supplementary_annex/`) |
| :--- | :--- |
| `Figura S1` | `Figure_S01_DLS_Glycoxidation_Kinetics_120h_Three_Parameters.png` |
| `Figura S2` | `Figure_S02_DLS_Raw_Correlograms_g2_26_Samples.png` |
| `Figura S3` | `Figure_S03_DLS_Metrological_Quality_Audit_26_Samples.png` |
| `Figura S4` | `Figure_S04_Native_1QXQ_SASA_Vulnerability_and_FRET_Network.png` |
| `Figura S5` | `Figure_S05_Curved_Arrow_Reaction_Mechanisms_HOCl_and_MGO.png` |
| `Figura S6` | `Figure_S06_Reactome_Antimicrobial_and_Neutrophil_Pathways.png` |
| `Figura S7` | `Figure_S07_2D_Structural_Progression_Benchmarks_vs_Pareto.png` |
| `Figura S8` | `Figure_S08_QSAR_Bemis_Murcko_Scaffold_Extrapolation_and_Betas.png` |
| `Figura S9` | `Figure_S09_Crippen_LogP_Atomic_Attribution_OMG072_vs_NFK_Kyn.png` |
| `Figura S10` | `Figure_S10_MMFF94s_Torsional_PES_Scans_Flp_and_5FTrp.png` |
| `Figura S11` | `Figure_S11_Active_Site_Contacts_ELANE_3Q76_and_CTSG_1CGH.png` |
| `Figura S12` | `Figure_S12_Full_OpenMM_310K_Langevin_MD_Trajectories.png` |
| `Figura S13` | `Figure_S13_PyMOL_3D_Superposition_Four_States_and_19FNMR.png` |
