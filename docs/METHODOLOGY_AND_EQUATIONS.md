# Ecuaciones y Protocolos Metodológicos

## 1. Espectroscopía *in vitro*, cloraminas y estabilidad coloidal

### 1.1 Corrección de efecto filtro interno (IFE) y centro de masa espectral (CSM)
La atenuación óptica primaria y secundaria se corrigió promediando las absorbancias a las longitudes de onda de excitación y emisión:

```text
F_corr = F_obs * 10^((OD_ex + OD_em) / 2)
```

Los desplazamientos espectrales de fluorescencia indólica (`315-450 nm`) se cuantificaron mediante el centro de masa espectral (CSM):

```text
CSM = sum(lambda_i * I_i) / sum(I_i)
```

### 1.2 Cuantificación colorimétrica de cloraminas con TNB (412 nm)
La oxidación del dianión 5-tio-2-nitrobenzoato (TNB, estequiometría 2:1) se calculó según Beer-Lambert:

```text
[Cloramina] (uM) = ((A412_blanco - A412_muestra) / (2 * epsilon_412 * l)) * FD * 10^6
```

con `epsilon_412 = 14.150 M^-1 cm^-1`, paso óptico calibrado en microplaca `l = 0,6 cm` (`210 uL`), factor de dilución `FD = 21` y blanco oficial de reactivo (Fila D) `A412_blanco = 0,5898 +/- 0,0063 UA`.

### 1.3 Exponente espectral de Ångström por turbidimetría
Regresión lineal log-log sobre `lambda` en `{350, 405, 500} nm`:

```text
ln OD(lambda) = ln k - alpha * ln(lambda)
```

Este exponente permite distinguir absorción cromofórica UV pura (`alpha > 4,0`) de dispersión de Rayleigh (`alpha ~ 4,0`) y condensación coloidal de Mie (`alpha ~ 2,0-3,2`).

---

## 2. Quimioinformática y diseño combinatorio (N = 72)

### 2.1 Transferencia de energía de resonancia de Förster (FRET)
```text
E_FRET = 1 / (1 + (r / R0)^6)
```

con radios de Förster `R0 = 16,0 Å` (par Trp -> argpirimidina) y `R0 = 11,2 Å` (par Trp -> MG-H1).

### 2.2 Estimación teórica de partición en membranas bacterianas
```text
dG_bind = dG_if (Wimley-White) + dG_elec (Gouy-Chapman, Psi0 = -40 mV) + dG_PPII ((4R)-Flp)
```

donde `dG_elec = -0,621 * Q_net` a pH 7,4. Los valores de `dG_bind`, `MIC90`, `HC50`, `IS` y vida media proteolítica (`t1/2`) en las 72 variantes combinatorias (`OMG_001`-`OMG_072`) corresponden a estimaciones teóricas *in silico* para priorización racional antes de ensayos biológicos.

### 2.3 Modelo sustituto QSAR, análisis MMPA y saltos SALI
- **Modelo sustituto QSAR:** Cinco familias de regresión (`RidgeCV`, `ElasticNetCV`, `SVR-RBF`, `RandomForest`, `GradientBoosting`) ajustadas como modelo sustituto sobre la superficie teórica (`N = 72`, validación cruzada anidada de 5 pliegues) y partición externa por andamiajes de Bemis-Murcko (`N_train = 48`, `N_test = 24` reteniendo la subfamilia hexafluorada; `R^2_Test = -3,28` en modelo híbrido y `-0,33` en 2D RDKit por desplazamiento basal, conservando el orden de rango `r = 0,968`, `rho = 0,986`).
- **MMPA y SALI sobre la superficie teórica:** 288 pares moleculares emparejados de factor único (13 transformaciones) y 2.420 pares con similitud Morgan `ECFP4 >= 0,60`:

```text
SALI(i, j) = |Score(i) - Score(j)| / (1 - Tanimoto_ECFP4(i, j))
```

---

## 3. Biofísica estructural 3D

- **Acoplamiento en elastasa (ELANE 3Q76) y catepsina G (CTSG 1CGH):** AutoDock Vina v1.2.5 (`exhaustiveness = 8`, cajas cúbicas de `20 Å` centradas en `Ser195`, pH 7,4) sobre fragmentos dipeptídicos aislados `Ac-P1-P1'-NHMe`. La afinidad empírica (`dG_dock`) y la tensión conformacional relativa calculada en `MMFF94s` (`dE_strain`) se reportan de manera independiente junto con los contactos atómicos pesados cercanos (`<= 3,50 Å`).
- **Dinámica molecular de Langevin en OpenMM (310,15 K):** Solvente implícito `Amber14 / OBC2`, paso `4,0 fs` con repartición de masa de hidrógenos (`m_H = 1,5 uma`), `100 ps` de equilibración y `5,0 ns` de producción por sistema (`25,0 ns` totales en 5 modelos). Para los residuos no canónicos de `OMG_072` se empleó su topología canónica L equivalente (`I-L-K-F-P-W-W-P-F-K-K-R`), comparando directamente el control libre (`k = 0`) frente al modelo con conformación preorganizada tipo poliprolina II (`k = 35 kJ/(mol * rad^2)` en `psi0 = 145°` sobre las posiciones 5 y 8).
