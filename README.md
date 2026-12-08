# Efecto de la modificación oxidativa y glicoxidativa sobre la estructura, agregación y función del péptido antimicrobiano omiganán

**Autor:** Sebastián Andrés Tamburini Arcos  
**Institución:** Escuela de Biotecnología, Facultad de Ciencias, Ingeniería y Tecnología, Universidad Mayor, Santiago, Chile (2026)

Repositorio de datos experimentales, modelos estructurales 3D y flujos de procesamiento bioinformático correspondientes a la tesis de pregrado sobre el deterioro oxidativo (HOCl) y glicoxidativo (metilglioxal y glioxal) del péptido antimicrobiano omiganán (`ILRWPWWPWRRK-NH2`), junto con el diseño racional de la variante resistente `OMG_072` (`D-Ile1-Leu2-Lys3-(4F)Phe4-(4R)Flp5-(5F)Trp6-(5F)Trp7-(4R)Flp8-(4F)Phe9-Dab10-Dab11-Arg12-NH2`).

---

## Estructura del repositorio

```text
omiganan-redox-glycoxidation-2026/
├── data/
│   ├── experimental/             # Datos analíticos RP-HPLC, ESI-ITMS, fluorescencia, TNB y DLS (26 muestras)
│   ├── external_annotations/     # Anotaciones PubChem, ChEMBL, Reactome y estequiometría R1-R6
│   └── computed_tables/          # Tablas de QSAR (N = 72), MMPA, SALI, Vina, MMFF94s y OpenMM
├── structures/
│   ├── peptides_and_nmr_templates/
│   ├── protease_docking_and_alphafold/
│   ├── openmm_trajectories_310K/
│   └── pymol_sessions_and_mechanisms/
├── figures/
│   ├── main/                     # Figuras principales (Figura 0 a Figura 11)
│   └── supplementary/            # Figuras suplementarias (Figura S1 a Figura S13)
├── src/
│   ├── 01_caracterizacion_hplc_ms.py
│   ├── 02_cinetica_glicoxidacion.py
│   ├── 03_oxidacion_hocl_cloraminas.py
│   ├── 04_turbidimetria_dls.py
│   ├── 05_libreria_peptidomimetica_qsar.py
│   ├── 06_acoplamiento_proteasas.py
│   └── 07_dinamica_molecular.py
├── docs/
│   ├── metodologia_y_ecuaciones.md
│   └── indice_figuras_y_tablas.md
├── run_analysis.py               # Orquestador principal de análisis y renderizado
├── environment.yml
├── requirements.txt
├── CITATION.cff
└── LICENSE
```

---

## Instalación y ejecución

### Entorno Conda (recomendado)

```bash
conda env create -f environment.yml
conda activate omiganan-redox-2026
```

### Entorno pip

```bash
pip install -r requirements.txt
```

### Comandos de ejecución

Reproducción completa de cálculos analíticos, modelos quimioinformáticos, trayectorias precalculadas y regeneración de figuras:

```bash
python run_analysis.py --only-fast
```

Reproducción completa incluyendo la ejecución física en OpenMM de las simulaciones de dinámica molecular (`5,0 ns` por sistema en CPU/GPU):

```bash
python run_analysis.py --include-md
```

Parámetros opcionales: `--no-figures` omite la regeneración de archivos PNG; `--md-ns` ajusta la duración de producción; `--md-platform` permite seleccionar `auto`, `CUDA`, `OpenCL` o `CPU`.

---

## Correspondencia entre módulos y salidas

| Módulo | Función científica | Salidas principales |
| :--- | :--- | :--- |
| `run_analysis.py` | Ejecución secuencial de los módulos `01`-`07` y consolidación de estadísticas | Resumen en consola y figuras actualizadas en `figures/` |
| `src/01_caracterizacion_hplc_ms.py` | Integración cromatográfica RP-HPLC (`240/280 nm`) y composición con espectrometría ESI-ITMS | `figures/main/Figure_01_Analytical_Characterization_RP_HPLC_ESI_ITMS.png` |
| `src/02_cinetica_glicoxidacion.py` | Regresiones lineales OLS, ANOVA/Tukey (0-120 h), balance elemental `R1-R6`, SASA y FRET en `1QXQ` | Estadísticos cinéticos y estequiométricos `R1-R6` |
| `src/03_oxidacion_hocl_cloraminas.py` | Cinética bifásica de HOCl (`0-60 min`), calibración de cloraminas con TNB (`412 nm`) y atlas de 12 especies | `Figure_04_TNB_Chloramine_Quantification_Indole_Sink.png`, `Figure_07_Structural_Atlas_Redox_and_AGE_Adducts.png` |
| `src/04_turbidimetria_dls.py` | Cálculo del exponente espectral de Ångström y control metrológico DLS sobre las 26 muestras validadas | Estadísticos coloidales de DLS y turbidimetría |
| `src/05_libreria_peptidomimetica_qsar.py` | Librería combinatoria (`N = 72`), frontera de Pareto, modelo sustituto `RidgeCV`, 288 pares MMPA y 2.420 pares SALI | `Figure_09_Pareto_Optimization_QSAR_and_Leader_OMG072.png`, `Figure_10_MMPA_Transformation_Landscape_and_SALI_Cliffs.png`, `Figure_S08`, `Figure_S09` |
| `src/06_acoplamiento_proteasas.py` | Verificación geométrica de contactos (`<= 3,50 A`) en `ELANE (3Q76)` y `CTSG (1CGH)`, afinidad Vina y tensión `MMFF94s` | Matriz de contactos en `ELANE` y `CTSG` y energías de acoplamiento |
| `src/07_dinamica_molecular.py` | Resumen estadístico OpenMM (`310,15 K`) y motor `Amber14 / OBC2` para los cinco modelos estructurales | `Figure_00`, `Figure_11`, `Figure_S12`, `Figure_S13` y trayectorias en `structures/openmm_trajectories_310K/` |

---

## Alcance metodológico

- **Caracterización cromatográfica RP-HPLC:** La detección a `240 nm` y `280 nm` evalúa la pureza cromatográfica y el contenido peptídico por área integrada bajo la curva (`>= 96 %`).
- **Dispersión dinámica de luz (DLS):** Los análisis de agregación coloidal reúnen 26 registros validados en concentración de `20 uM`, discriminando la fracción monomérica respecto de agregados supramoleculares y los 14 controles o muestras con artefactos cromóforos excluidos.
- **Priorización peptidomimética y acoplamiento en proteasas:** La exploración de las 72 variantes combinatorias utiliza un modelo sustituto lineal `RidgeCV` sobre superficie teórica (`N = 72`; partición externa por andamiajes de Bemis-Murcko sobre la subfamilia hexafluorada, orden de rango `r = 0,968`, `rho = 0,986`). Las poses de acoplamiento en `ELANE (3Q76)` y `CTSG (1CGH)` corresponden a fragmentos dipeptídicos aislados `Ac-P1-P1'-NHMe` evaluados con AutoDock Vina v1.2.5 y tensión conformacional independiente en `MMFF94s`.
- **Dinámica molecular en OpenMM:** Las trayectorias de `5,0 ns` por sistema (`25,0 ns` totales) emplean solvente implícito `Amber14 / OBC2` (`310,15 K`, paso `4,0 fs`) mapeando el candidato `OMG_072` sobre su topología canónica L equivalente (`I-L-K-F-P-W-W-P-F-K-K-R`) para comparar directamente el control libre (`k = 0`) frente al modelo preorganizado tipo poliprolina II (`k = 35 kJ/(mol * rad^2)` en `psi0 = 145 deg`, posiciones 5 y 8).

---

## Financiamiento y licencia

Esta investigación contó con el apoyo de los proyectos **Fondecyt Regular 1241229**, **Fondecyt Regular 1260967** y **Avanza UC AV25006**.  
Código y datos distribuidos bajo licencia **MIT** ([`LICENSE`](LICENSE)).
