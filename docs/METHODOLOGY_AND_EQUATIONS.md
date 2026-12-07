# Methodology and Biophysical Equations Reference

## 1. *In Vitro* Spectroscopy, Chloramines, and Colloidal Physics

### 1.1 Inner-Filter Effect (IFE) and Spectral Center of Mass (CSM)
Primary and secondary optical attenuation is corrected over path-averaged absorbances:
$$F_{\mathrm{corr}} = F_{\mathrm{obs}} \times 10^{(\mathrm{OD}_{\mathrm{ex}} + \mathrm{OD}_{\mathrm{em}})/2}$$

Net indole fluorescence shifts are quantified via spectral center of mass (`315–450 nm`):
$$\mathrm{CSM} = \frac{\sum \lambda_i I_i}{\sum I_i}$$

### 1.2 TNB Colorimetric Chloramine Quantification (`412 nm`)
Reaction of peptide or amino acid chloramines with 5-thio-2-nitrobenzoic acid (`TNB`, 2:1 stoichiometry):
$$[\mathrm{Chloramine}]\ (\mu\mathrm{M}) = \frac{A_{412,\mathrm{blank}} - A_{412,\mathrm{sample}}}{2 \cdot \varepsilon_{412} \cdot l} \times \mathrm{DF} \times 10^6$$
with $\varepsilon_{412} = 14{,}150\ \mathrm{M}^{-1}\mathrm{cm}^{-1}$, calibrated microplate optical path $l = 0.6\ \mathrm{cm}$ (`210 uL`), $\mathrm{DF} = 21$, and Row D official blank $A_{412,\mathrm{blank}} = 0.5898 \pm 0.0063\ \mathrm{AU}$.

### 1.3 Multi-Wavelength Ångström Turbidity Law
Log–log linear regression over $\lambda \in \{350, 405, 500\}\ \mathrm{nm}$:
$$\ln \mathrm{OD}(\lambda) = \ln k - \alpha \ln \lambda$$
discriminates pure UV chromophoric absorption ($\alpha > 4.0$) from Rayleigh scattering ($\alpha \approx 4.0$) and colloidal Mie aggregation ($\alpha \approx 2.0\text{–}3.2$).

---

## 2. Cheminformatics & Peptidomimetic Engineering (`N = 72`)

### 2.1 Förster Resonance Energy Transfer (FRET)
$$E_{\mathrm{FRET}} = \frac{1}{1 + (r / R_0)^6}$$
with Förster radii $R_0 = 16.0\ \text{\AA}$ (Trp $\to$ argpyrimidine) and $11.2\ \text{\AA}$ (Trp $\to$ MG-H1).

### 2.2 Membrane Binding Thermodynamics
$$\Delta G_{\mathrm{bind}} = \Delta G_{\mathrm{if}}\ (\text{Wimley–White}) + \Delta G_{\mathrm{elec}}\ (\text{Gouy–Chapman},\ \Psi_0 = -40\ \mathrm{mV}) + \Delta G_{\mathrm{PPII}}\ (\text{(4}R\text{)-Flp})$$
where $\Delta G_{\mathrm{elec}} = -0.621 \cdot Q_{\mathrm{net}}$ at physiological pH 7.4.

### 2.3 QSAR, MMPA, and SALI Activity Cliffs
- **QSAR Benchmark:** 5 regressor families (`RidgeCV`, `ElasticNetCV`, `SVR-RBF`, `RandomForest`, `GradientBoosting`) evaluated via Nested 5-Fold CV (`N = 72`) and strict Bemis–Murcko scaffold holdout (`N_train = 48`, `N_test = 24` hexafluorinated scaffold).
- **MMPA / SALI:** 288 single-factor matched molecular pairs across 13 transformations and 2,420 pairs with Morgan `ECFP4` Tanimoto $\ge 0.60$:
$$\mathrm{SALI}(i,j) = \frac{|\Delta \mathrm{Score}_{i,j}|}{1 - \mathrm{Tanimoto}_{\mathrm{ECFP4}}(i,j)}$$

---

## 3. 3D Structural Biophysics

- **AutoDock Vina v1.2.5 (`ELANE 3Q76`, `CTSG 1CGH`):** `exhaustiveness = 8`, `20 A` cubic grid boxes centered on catalytic `Ser195`, evaluated at pH 7.4 with `MMFF94s` conformational strain penalty:
$$\Delta G_{\mathrm{eff}} = \Delta G_{\mathrm{dock}} + \Delta E_{\mathrm{strain}}$$
- **OpenMM Langevin MD (`310.15 K`):** `Amber14 + OBC2` implicit solvent, `2 fs` timestep, `4 ps` equilibration + `30 ps` production (harmonic `(4R)-Flp5/Flp8` dihedral restraint $k = 35\ \mathrm{kJ\,mol^{-1}\,rad^{-2}}$ at $\psi_0 = 145^\circ$).
