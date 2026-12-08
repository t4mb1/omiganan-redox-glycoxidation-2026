# Índice de Figuras, Tablas y Módulos

Este documento relaciona las tablas (`Tabla S1`-`Tabla S15`) y figuras (`Figura 1`-`11`, `Figura S1`-`S13`) de la tesis con sus conjuntos de datos, modelos estructurales 3D y módulos de análisis en el repositorio.

---

## 1. Correspondencia entre secciones y módulos

| Secciones | Contenido | Módulo | Entradas principales |
| :--- | :--- | :--- | :--- |
| Orquestador | Ejecución secuencial de los siete módulos y regeneración gráfica | [`run_analysis.py`](../run_analysis.py) | Todos los datos en `data/` y `structures/` |
| `3.1`, `4.1` | Cromatografía RP-HPLC (`240/280 nm`) y espectrometría ESI-ITMS | [`src/01_caracterizacion_hplc_ms.py`](../src/01_caracterizacion_hplc_ms.py) | `rp_hplc_chromatogram_ch9_ch10.csv`, `esi_itms_spectrum_panel.png` |
| `3.2`, `4.2`, `3.6` | Cinética de glicoxidación (`120 h`), estequiometría `R1-R6`, SASA `1QXQ` y distancias FRET | [`src/02_cinetica_glicoxidacion.py`](../src/02_cinetica_glicoxidacion.py) | `glycoxidation_kinetics_0_120h.csv`, `reaction_stoichiometry_prochirality_R1_R6.csv`, `1QXQ_NMR_reference_CP11.pdb` |
| `3.3`, `4.3` | Oxidación bifásica por HOCl, cloraminas con TNB (`412 nm`) y especies químicas | [`src/03_oxidacion_hocl_cloraminas.py`](../src/03_oxidacion_hocl_cloraminas.py) | `hocl_biphasic_oxidation_0_60min.csv`, `tnb_chloramine_96well_raw_a412.csv`, `chemical_adducts_12_states.csv` |
| `3.4`, `3.5`, `4.4`, `4.5` | Turbidimetría espectral (exponente de Ångström) y dispersión dinámica de luz (26 muestras) | [`src/04_turbidimetria_dls.py`](../src/04_turbidimetria_dls.py) | `dls_26_validated_measurements.csv`, `glycoxidation_kinetics_0_120h.csv` |
| `3.6`, `4.6` (Quimioinformática) | Librería peptidomimética (`N = 72`), frontera de Pareto, modelo sustituto QSAR (`RidgeCV`), MMPA (`288` pares) y SALI (`2.420` pares) | [`src/05_libreria_peptidomimetica_qsar.py`](../src/05_libreria_peptidomimetica_qsar.py) | `combinatorial_library_72_dodecapeptides.csv`, `qsar_*.csv`, `mmpa_*.csv`, `sali_*.csv` |
| `3.6`, `4.6` (Acoplamiento 3D) | Contactos atómicos en `ELANE (3Q76)` y `CTSG (1CGH)`, afinidad Vina (`dG_dock`) y tensión `MMFF94s` (`dE_strain`) | [`src/06_acoplamiento_proteasas.py`](../src/06_acoplamiento_proteasas.py) | `structures/protease_docking_and_alphafold/`, `autodock_vina_protease_docking_and_strain.csv`, `active_site_heavy_atom_contacts_elane_ctsg.csv` |
| `3.6`, `4.6` (Dinámica molecular) | Análisis estadístico de trayectorias OpenMM (`5,0 ns`, `310,15 K`) y motor de simulación `Amber14 / OBC2` | [`src/07_dinamica_molecular.py`](../src/07_dinamica_molecular.py) | `openmm_langevin_md_310K_summary.csv`, `openmm_ns_timeseries_310K.csv`, `openmm_ns_per_residue_rmsf.csv`, `structures/openmm_trajectories_310K/` |

---

## 2. Figuras principales (`figures/main/`)

| Figura | Archivo |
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

## 3. Tablas suplementarias (`data/`)

| Tabla | Archivo |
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
| `Tabla S11` | `data/computed_tables/qsar_nested_5fold_benchmark_25_models.csv` y `data/computed_tables/qsar_bemis_murcko_scaffold_extrapolation.csv` |
| `Tabla S12A` | `data/computed_tables/mmpa_single_factor_288_pairs.csv` |
| `Tabla S12B` | `data/computed_tables/sali_top30_activity_cliffs.csv` |
| `Tabla S13` | `data/computed_tables/ensemble_3d_pmi_asphericity_entropy.csv` |
| `Tabla S14A` | `data/computed_tables/autodock_vina_protease_docking_and_strain.csv` |
| `Tabla S14B` | `data/computed_tables/active_site_heavy_atom_contacts_elane_ctsg.csv` |
| `Tabla S15` | Índice descriptivo de `Figura S1`-`Figura S13` |

---

## 4. Figuras suplementarias (`figures/supplementary/`)

| Figura | Archivo |
| :--- | :--- |
| `Figura S1` | `Figure_S01_DLS_Glycoxidation_Kinetics_120h_Three_Parameters.png` |
| `Figura S2` | `Figure_S02_DLS_Raw_Correlograms_g2_26_Samples.png` |
| `Figura S3` | `Figure_S03_DLS_Metrological_Quality_Control_26_Samples.png` |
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
