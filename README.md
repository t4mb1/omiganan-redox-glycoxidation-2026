# Remodelamiento Oxidativo y Glicoxidativo del Omiganán (`omiganan-redox-glycoxidation-2026`)

**Tesis de Pregrado en Biotecnología**  
**Título:** *Efecto de la modificación oxidativa y glicoxidativa sobre la estructura, agregación y función del péptido antimicrobiano omiganán*  
**Autor:** Sebastián Andrés Tamburini Arcos  
**Institución:** Escuela de Biotecnología, Facultad de Ciencias, Ingeniería y Tecnología, Universidad Mayor, Santiago, Chile (2026)

---

## Resumen del proyecto

Este repositorio reúne los datos experimentales, tablas computacionales, estructuras tridimensionales, figuras y código reproducible asociados a la tesis sobre el dodecapéptido catiónico omiganán (`ILRWPWWPWRRK-NH2`). En la etapa experimental *in vitro*, el péptido se sintetizó en fase sólida (`Fmoc/tBu`), se verificó mediante cromatografía líquida de alta eficacia (`RP-HPLC`, canales PDA `CH9` a `240 nm` —hombro de absorción peptídica/aromática seleccionado para evitar saturación en carga semipreparativa— y `CH10` a `280 nm`) y espectrometría de masas (`ESI-ITMS`, `1.779,4 Da`), y se sometió a estrés oxidativo agudo por ácido hipocloroso (`HOCl`, relaciones `1:1` a `50:1`) y glicoxidativo crónico (`1:100`, `0-120 h` con D-glucosa, metilglioxal y glioxal), cuantificando modificaciones químicas y estabilidad coloidal por espectroscopía de fluorescencia, ensayo de cloraminas con `TNB`, turbidimetría espectral de Ångström y 26 mediciones validadas de dispersión dinámica de luz (`DLS`) a `20 µM`. A partir de estos hallazgos, la etapa computacional *in silico* integró balance estequiométrico elemental (`R1-R6`), análisis `SASA/FRET`, evaluación factorial de 72 variantes peptidomiméticas (`OMG_001`–`OMG_072`) mediante un modelo sustituto `RidgeCV`, pares moleculares emparejados (`MMPA`), acantilados de diseño (`SALI`), acoplamiento desacoplado (`AutoDock Vina` y tensión `MMFF94s`) en fragmentos `P1-P1'` frente a elastasa (`ELANE`) y catepsina G (`CTSG`), y dinámica molecular de Langevin de `5,0 ns` por sistema en solvente implícito (`Amber14/OBC2`, `310,15 K`), priorizando al candidato teórico `OMG_072` para una validación experimental escalonada (`OMG_045 -> OMG_054/OMG_071 -> OMG_072`).

---

## Estructura del repositorio

```text
omiganan-redox-glycoxidation-2026/
├── data/
│   ├── experimental/              # Datos crudos y procesados in vitro (RP-HPLC, fluorescencia, TNB y 26 muestras DLS)
│   ├── external_annotations/      # Anotaciones PubChem, estequiometría R1-R6, ChEMBL, Reactome y aductos
│   └── computed_tables/           # SASA/FRET, librería de 72 variantes, modelo sustituto QSAR, MMPA, SALI, docking y MD
├── structures/
│   ├── peptides_and_nmr_templates/# Coordenadas 3D minimizadas y plantillas RMN (1QXQ, 1G89, Nativo, Var. 3, OMG_072)
│   ├── openmm_trajectories_310K/  # Trayectorias PDB de dinámica molecular de 5,0 ns a 310,15 K (Amber14/OBC2)
│   ├── protease_docking_and_alphafold/ # Receptores ELANE (3Q76), CTSG (1CGH), poses acopladas y modelos AlphaFold
│   └── pymol_sessions_and_mechanisms/  # Sesiones PyMOL (.pse), renders 3D y esquemas químicos (.cdxml)
├── figures/
│   ├── main_manuscript/           # Figuras principales de la tesis a 300 DPI (Figure_00 a Figure_11)
│   └── supplementary_annex/       # Figuras del anexo suplementario a 300 DPI (Figure_S01 a Figure_S13)
├── src/                           # Scripts modulares de verificación y análisis (Etapas 01 a 06 y MD de 5,0 ns)
├── scripts/                       # Scripts auxiliares para generación de figuras, auditoría y corrida GPU de 100 ns
├── docs/                          # Ecuaciones metodológicas y mapa de trazabilidad con la tesis
├── CITATION.cff                   # Metadatos de citación
├── LICENSE                        # Licencia MIT
├── environment.yml                # Entorno Conda completo
└── requirements.txt               # Dependencias Python
```

---

## Guía rápida de contenido (Qué genera qué)

| Script | Entradas principales | Tablas CSV / Estructuras asociadas | Figuras y secciones de la tesis |
| :--- | :--- | :--- | :--- |
| [`src/01_in_vitro_biostatistics_and_dls_qc.py`](src/01_in_vitro_biostatistics_and_dls_qc.py) | `data/experimental/*.csv` | `rp_hplc_chromatogram_ch9_ch10.csv`, `glycoxidation_kinetics_0_120h.csv`, `hocl_biphasic_oxidation_0_60min.csv`, `tnb_chloramine_96well_raw_a412.csv`, `dls_26_validated_measurements.csv` | Secciones `3.1-3.5`, `4.1-4.5`; `Tablas 1-6`, `S1-S4`; `Figuras 1-6`, `S1-S3` |
| [`src/02_reaction_stoichiometry_and_fret_sasa.py`](src/02_reaction_stoichiometry_and_fret_sasa.py) | `reaction_stoichiometry_prochirality_R1_R6.csv`, `1QXQ_NMR_reference_CP11.pdb` | `sasa_and_fret_network_native_1qxq.csv`, `chemical_adducts_12_states.csv` | Secciones `3.6.1`, `4.6.1`; `Tablas 7, S5-S9`; `Figuras 7, 8, S4-S6` |
| [`src/03_combinatorial_library_72_and_pareto.py`](src/03_combinatorial_library_72_and_pareto.py) | Diseño factorial `4 x 3 x 3 x 2` | `combinatorial_library_72_dodecapeptides.csv` | Secciones `3.6.3`, `4.6.3`; `Tablas 8, S10`; `Figuras 9A-B, S7` |
| [`src/04_qsar_benchmark_mmpa_and_sali.py`](src/04_qsar_benchmark_mmpa_and_sali.py) | `combinatorial_library_72_dodecapeptides.csv` | `qsar_nested_5fold_benchmark_25_models.csv`, `qsar_bemis_murcko_scaffold_extrapolation.csv`, `mmpa_single_factor_288_pairs.csv`, `sali_top30_activity_cliffs.csv` | Secciones `3.6.3`, `4.6.3`; `Tablas 9, S11, S12A-B`; `Figuras 9C-D, 10, S8, S9` |
| [`src/05b_run_openmm_nanosecond_md.py`](src/05b_run_openmm_nanosecond_md.py) | `1QXQ_NMR_reference_CP11.pdb` | `openmm_langevin_md_310K_summary.csv`, `openmm_ns_timeseries_310K.csv`, `openmm_ns_per_residue_rmsf.csv`, trayectorias PDB en `structures/openmm_trajectories_310K/` | Secciones `3.6.4`, `4.6.4`; `Tabla 10`; `Figuras 11C, S12` |
| [`src/05_3d_biophysics_docking_contacts_and_md.py`](src/05_3d_biophysics_docking_contacts_and_md.py) | Receptores `3Q76`/`1CGH`, poses `.sdf`, trayectorias OpenMM | `autodock_vina_protease_docking_and_strain.csv`, `active_site_heavy_atom_contacts_elane_ctsg.csv`, `openmm_langevin_md_310K_summary.csv` | Secciones `3.6.4`, `4.6.4`; `Tablas 10, S13, S14A-B`; `Figuras 11, S10-S13` |
| [`src/06_generate_publication_figures.py`](src/06_generate_publication_figures.py) | Tablas CSV en `data/` | Gráficos de control en `figures/reproduced_check/` | Control visual rápido |
| [`scripts/render_figure_01_hplc_ms.py`](scripts/render_figure_01_hplc_ms.py) | `rp_hplc_chromatogram_ch9_ch10.csv`, `esi_itms_clean_panel.png` | `Figure_01_Analytical_Characterization_RP_HPLC_ESI_ITMS.png` | `Figura 1` (RP-HPLC `CH9` 240 nm / `CH10` 280 nm y ESI-ITMS) |
| [`scripts/render_manuscript_figures.py`](scripts/render_manuscript_figures.py) | Tablas CSV y modelos PyMOL 3D | Figuras `00`, `04`, `07`, `09`, `10`, `11`, `S08`, `S09` y `S13` a 300 DPI | Figuras principales y suplementarias correspondientes |
| [`scripts/audit_consistency.py`](scripts/audit_consistency.py) | Tablas CSV, figuras PNG y documentación | Informe de verificación en consola | Control cruzado de integridad del repositorio |

---

## Referentes y estimaciones teóricas *in silico* (`N = 72`)

Los parámetros funcionales (`dG_bind`, `MIC90`, `HC50`, `IS` y `t1/2`) corresponden a estimaciones teóricas obtenidas mediante modelamiento biofísico para orientar la síntesis y validación experimental. En el acoplamiento molecular se reportan de forma independiente la afinidad empírica (`dG_dock`) y la tensión relativa `MMFF94s` (`dE_strain`) sobre fragmentos `P1-P1'` aislados; en la dinámica molecular a `5,0 ns` (`Amber14/OBC2`, `310,15 K`), los residuos no canónicos de `OMG_072` se mapearon sobre su topología canónica L equivalente (`I-L-K-F-P-W-W-P-F-K-K-R`) comparando el control libre (`k = 0`) con el modelo preorganizado `PPII` (`psi0 = 145°`). Para simulaciones extendidas de `100 ns` con GPU CUDA se incluye [`scripts/run_md_100ns_gpu.py`](scripts/run_md_100ns_gpu.py).

| Variante | Secuencia | Carga neta (pH 7,4) | `dG_bind` post-`HOCl` (kcal/mol) | `IS` teórico post-`HOCl` | `t1/2` teórico (min) | Riesgo FRET (%) | Score (Rango Pareto) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`OMG_001`** (Omiganán nativo) | `H-Ile-L-R-W-P-W-W-P-W-R-R-K-NH2` | `+4,80` | `+2,26` | `0,6` | `9,5` | `96,4 %` | `8,30` (`8`) |
| **`OMG_045`** (Variante 3 canónica) | `Me2N-Ile-L-K-F-P-W-W-P-F-K-R-R-NH2` | `+4,90` | `-3,53` | `35,5` | `81,5` | `12,2 %` | `63,55` (`3`) |
| **`OMG_072`** (Candidato priorizado) | `Me2N-dIle-L-Dab-Phe(4F)-Flp-Trp(5F)2-Flp-Phe(4F)-Dab-Orn-Har-NH2` | `+4,82` | `-6,83` | `393,1` | `437,6` | `1,4 %` | `93,96` (`1`) |

---

## Instalación y ejecución

```bash
git clone https://github.com/t4mb1/omiganan-redox-glycoxidation-2026.git
cd omiganan-redox-glycoxidation-2026

# Instalación con pip (dependencias principales; agregar rdkit, scikit-learn, openmm y pdbfixer para módulos 3D)
pip install -r requirements.txt

# O bien mediante Conda con el entorno completo
conda env create -f environment.yml
conda activate omiganan-redox-2026

# Ejecutar la verificación completa del repositorio
python src/run_all_verifications.py
python scripts/audit_consistency.py
```

---

## Agradecimientos y licencia

Esta investigación contó con el financiamiento de los proyectos **ANID Fondecyt Regular 1241229**, **ANID Fondecyt Regular 1260967** y **Avanza UC AV25006**. El código y las tablas procesadas se distribuyen bajo [Licencia MIT](LICENSE).
