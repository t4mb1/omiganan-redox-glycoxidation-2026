# Mapa de Trazabilidad (Tesis - Repositorio)

Este documento relaciona cada capítulo, tabla (`Tabla 1`-`10`, `Tabla S1`-`S15`) y figura (`Figura 1`-`11`, `Figura S1`-`S13`) de la tesis con su archivo de datos, estructura 3D y script de verificación en el repositorio.

---

## 1. Correspondencia entre secciones y scripts

| Secciones de la tesis | Contenido | Script | Entradas principales |
| :--- | :--- | :--- | :--- |
| `3.1-3.5`, `4.1-4.5` | RP-HPLC (240/280 nm), cinética de fluorescencia, cloraminas TNB, turbidimetría y control DLS (26 muestras) | [`src/01_in_vitro_biostatistics_and_dls_qc.py`](../src/01_in_vitro_biostatistics_and_dls_qc.py) | `data/experimental/*.csv` |
| `3.6`, `4.6` (Mecanismos y FRET) | Balance elemental `R1-R6` (`Delta átomos = 0`), SASA en `1QXQ` y distancias FRET | [`src/02_reaction_stoichiometry_and_fret_sasa.py`](../src/02_reaction_stoichiometry_and_fret_sasa.py) | `reaction_stoichiometry_prochirality_R1_R6.csv`, `1QXQ_NMR_reference_CP11.pdb` |
| `3.6`, `4.6` (Librería combinatoria) | Enumeración factorial (`OMG_001`-`OMG_072`), termodinámica teórica, Pareto y MPO | [`src/03_combinatorial_library_72_and_pareto.py`](../src/03_combinatorial_library_72_and_pareto.py) | `combinatorial_library_72_dodecapeptides.csv` |
| `3.6`, `4.6` (QSAR, MMPA y SALI) | Modelo sustituto QSAR, extrapolación de Bemis-Murcko, 288 pares MMPA y saltos SALI | [`src/04_qsar_benchmark_mmpa_and_sali.py`](../src/04_qsar_benchmark_mmpa_and_sali.py) | `qsar_*.csv`, `mmpa_*.csv`, `sali_*.csv` |
| `3.6`, `4.6` (Biofísica 3D) | Contactos en `ELANE (3Q76)` y `CTSG (1CGH)`, métricas Vina/MMFF94s y trayectorias OpenMM de `5,0 ns` (`310,15 K`) | [`src/05_3d_biophysics_docking_contacts_and_md.py`](../src/05_3d_biophysics_docking_contacts_and_md.py) y [`src/05b_run_openmm_nanosecond_md.py`](../src/05b_run_openmm_nanosecond_md.py) | `structures/protease_docking_and_alphafold/`, `structures/openmm_trajectories_310K/` |
| Gráficos de verificación | Gráficos de chequeo rápido para cromatograma, DLS y frontera de Pareto | [`src/06_generate_publication_figures.py`](../src/06_generate_publication_figures.py) | Tablas CSV en `data/` |

---

## 2. Figuras principales (`Figura 1` - `Figura 11`)

| Figura de la tesis | Archivo en `figures/main_manuscript/` |
| :--- | :--- |
| Resumen gráfico | `Figure_00_Graphical_Abstract_Mechanisms_and_OMG072.png` |
| `Figura 1` (RP-HPLC 240/280 nm y ESI-ITMS) | `Figure_01_Analytical_Characterization_RP_HPLC_ESI_ITMS.png` |
| `Figura 2` (Glicoxidación 120 h) | `Figure_02_Glycoxidation_Fluorescence_Kinetics_120h.png` |
| `Figura 3` (Oxidación bifásica por HOCl y CSM) | `Figure_03_HOCl_Biphasic_Oxidation_and_RedShift.png` |
| `Figura 4` (Cloraminas por ensayo TNB) | `Figure_04_TNB_Chloramine_Quantification_Indole_Sink.png` |
| `Figura 5` (Turbidimetría espectral y Ångström) | `Figure_05_Spectral_Turbidimetry_and_Angstrom_Exponent.png` |
| `Figura 6` (DLS en 26 muestras validadas) | `Figure_06_Colloidal_Dynamics_DLS_26_Validated_Samples.png` |
| `Figura 7` (Atlas estructural de 12 especies) | `Figure_07_Structural_Atlas_Redox_and_AGE_Adducts.png` |
| `Figura 8` (Posicionamiento clínico ChEMBL y proteoma) | `Figure_08_ChEMBL_Clinical_Positioning_and_Wound_Proteome.png` |
| `Figura 9` (Optimización de Pareto y modelo sustituto QSAR) | `Figure_09_Pareto_Optimization_QSAR_and_Leader_OMG072.png` |
| `Figura 10` (MMPA y acantilados de diseño SALI) | `Figure_10_MMPA_Transformation_Landscape_and_SALI_Cliffs.png` |
| `Figura 11` (Acoplamiento en proteasas y dinámica OpenMM) | `Figure_11_3D_Biophysics_Protease_Docking_and_OpenMM_MD.png` |

---

## 3. Tablas suplementarias (`Tabla S1` - `Tabla S15`)

| Tabla en la tesis | Archivo en `data/` |
| :--- | :--- |
| `Tabla S1` | `data/experimental/glycoxidation_kinetics_0_120h.csv` |
| `Tabla S2` | `data/experimental/hocl_biphasic_oxidation_0_60min.csv` |
| `Tabla S3` | `data/experimental/tnb_chloramine_96well_raw_a412.csv` |
| `Tabla S4` (26 muestras DLS) | `data/experimental/dls_26_validated_measurements.csv` |
| `Tabla S5` | `data/external_annotations/pubchem_standardized_species.csv` |
| `Tabla S6` | `data/external_annotations/reaction_stoichiometry_prochirality_R1_R6.csv` |
| `Tabla S7A` | `data/external_annotations/chembl_clinical_indications.csv` |
| `Tabla S7B` | `data/external_annotations/chembl_antimicrobial_mic_35_pathogens.csv` |
| `Tabla S8` | `data/external_annotations/reactome_enriched_pathways.csv` |
| `Tabla S9` | `data/computed_tables/sasa_and_fret_network_native_1qxq.csv` |
| `Tabla S10` (`N = 72`) | `data/computed_tables/combinatorial_library_72_dodecapeptides.csv` |
| `Tabla S11` | `data/computed_tables/qsar_nested_5fold_benchmark_25_models.csv` y `qsar_bemis_murcko_scaffold_extrapolation.csv` |
| `Tabla S12A` | `data/computed_tables/mmpa_single_factor_288_pairs.csv` |
| `Tabla S12B` | `data/computed_tables/sali_top30_activity_cliffs.csv` |
| `Tabla S13` | `data/computed_tables/ensemble_3d_pmi_asphericity_entropy.csv` |
| `Tabla S14A` | `data/computed_tables/autodock_vina_protease_docking_and_strain.csv` |
| `Tabla S14B` | `data/computed_tables/active_site_heavy_atom_contacts_elane_ctsg.csv` |
| `Tabla S15` | Índice descriptivo de `Figura S1`-`Figura S13` (Sección 4) |

---

## 4. Figuras suplementarias (`Figura S1` - `Figura S13`)

| Figura suplementaria | Archivo en `figures/supplementary_annex/` |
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
