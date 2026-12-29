# Gupta et al. (2027), *Journal of Experimental Botany*: data and code

**Early drought shifts crop seedlings along a size–contact axis shaped by soil texture and species-associated differences in carbon at the root–soil interface**

Saniv Gupta, Damilola Olanipon, Bahareh Hosseini, Johanna Pausch, Benjamin D. Hafner, John Derera, Mohsen Zarebanadkouki. *Journal of Experimental Botany* (submitted).

This repository contains the raw data and the Python code that reproduce every statistical result, the statistical figures (Figs 3–5, Supplementary Fig. S1) and Supplementary Tables S1–S9 of the paper.

## Study

Twelve maize (*Zea mays*; six African and six European), three soybean (*Glycine max*) and three cowpea (*Vigna unguiculata*) genotypes were grown for 14 days in mesocosms filled with a silt loam or a sandy loam, under well-watered (~0.8 × pot capacity) or drought (~0.4 × pot capacity) conditions maintained from sowing. The full factorial design (18 genotypes × 2 soils × 2 water regimes × 6 replicates) comprised 432 mesocosms with one plant each, of which 418 yielded data. At harvest, total root length, rhizosheath dry mass and rhizosheath C and N contents were measured.

## Contents

| File or folder | Description |
|---|---|
| `Data.xlsx` | Raw data, one row per mesocosm (one plant), harvested 14 days after sowing |
| `code_JXB.py` | Analysis module: data loading, unit conversion, bulk-soil correction, linear mixed models, contrasts and compact letter displays |
| `LICENSE`, `LICENSE-DATA` | Licenses: MIT for the code, CC BY 4.0 for the data and outputs |
| `requirements.txt` | Python packages and the versions used for the paper |
| `CITATION.cff` | Citation metadata for this repository |
| `make_figures_tables.py` | Runs the analysis with `code_JXB.py` and writes all statistical figures and Supplementary Tables |
| `outputs/figures/` | `Fig3.png`, `Fig4.png`, `Fig5.png`, `FigS1.png` |
| `outputs/tables/` | `TableS1.csv` … `TableS9.csv` and `Supplementary_Tables.xlsx` (one sheet per table) |
| `outputs/statistics/` | Every P value and letter shown in Figs 3, 4 and S1 |

## How to run

1. Install Python 3.10 or later and the required packages:

   ```
   pip install -r requirements.txt
   ```

   `requirements.txt` lists the versions that produced the files in `outputs/` (Python 3.14).
2. Keep `Data.xlsx`, `code_JXB.py` and `make_figures_tables.py` in the same folder.
3. Run

   ```
   python make_figures_tables.py
   ```

   The script writes everything into `outputs/` next to itself (about 3 minutes; one mixed model is fitted per trait). A different location of `code_JXB.py` or of the output folder can be given as the first and second argument.

## Paper items and the files that reproduce them

| Paper | Output | Content |
|---|---|---|
| Fig. 3 | `outputs/figures/Fig3.png` | Total root length, rhizosheath mass, excess rhizosheath C per plant, rhizosheath C content |
| Fig. 4 | `outputs/figures/Fig4.png` | Rhizosheath mass per root length (RhizoM/L), excess C per root length |
| Fig. 5 | `outputs/figures/Fig5.png` | Drought / well-watered ratios of rhizosheath mass and root length: each plant, genotype means, species means |
| Supplementary Fig. S1 | `outputs/figures/FigS1.png` | Excess rhizosheath N, N content, excess N per root length, rhizosheath C:N |
| Supplementary Table S1 | `outputs/tables/TableS1.csv` | Genotypes and number of mesocosms (type, adaptation and seed source of each genotype are given in the paper's Table S1 only) |
| Supplementary Table S2 | `outputs/tables/TableS2.csv` | Sample sizes per species, soil, water regime and trait |
| Supplementary Table S3 | `outputs/tables/TableS3.csv` | Linear mixed model: fixed and random effects for all traits |
| Supplementary Table S4 | `outputs/tables/TableS4.csv` | Planned contrasts, legumes vs maize |
| Supplementary Table S5 | `outputs/tables/TableS5.csv` | Drought vs well watered within each species and soil |
| Supplementary Table S6 | `outputs/tables/TableS6.csv` | Soil and species effects under drought |
| Supplementary Table S7 | `outputs/tables/TableS7.csv` | Silt loam vs sandy loam within each species and water regime |
| Supplementary Table S8 | `outputs/tables/TableS8.csv` | Pairwise species comparisons under drought (Holm-adjusted) |
| Supplementary Table S9 | `outputs/tables/TableS9.csv` | Rhizosheath N and C:N, drought vs well watered |

Figs 1, 2 and 6 are not produced by this code: Fig. 1 shows photographs and schematics of the set-up, Fig. 2 the soil hydraulic curves measured with HYPROP, and Fig. 6 is a conceptual figure created in BioRender.

## What the analysis does

1. **Data preparation** (`code_JXB.py`, `load_data`). Root length is converted from mm to m. Excess rhizosheath C (mg plant⁻¹) is the rhizosheath C content minus the bulk-soil C content of the same soil, multiplied by rhizosheath dry mass; bulk-soil values are 13.04 (silt loam) and 9.96 (sandy loam) mg C g⁻¹, and 1.21 and 0.83 mg N g⁻¹. Excess N is calculated in the same way. RhizoM/L is rhizosheath mass divided by root length; excess C and N per root length are the excess values divided by root length. Rhizosheath C:N is the ratio of rhizosheath C content to N content.
2. **Linear mixed model** (one per trait, REML). Fixed effects: water regime × soil × species (sum-to-zero coding), plus maize origin (African vs European) within maize. Random effects: genotype nested within species, genotype × water regime and genotype × soil. Fixed effects are tested with Wald F-tests (denominator degrees of freedom = number of genotypes − number of species − 1); random effects with likelihood-ratio tests on maximum-likelihood fits (50:50 χ² mixture at the boundary). Transformations are tried in the order none, log(x + 1), square root, Box–Cox, Yeo–Johnson; the first whose conditional residuals pass the Shapiro–Wilk and Breusch–Pagan tests is used, otherwise the best-performing one is kept (listed in Table S3).
3. **Contrasts** from the same model: drought vs well watered within each species × soil (Table S5); silt loam vs sandy loam within each species and water regime (Table S7, letters in Figs 3, 4 and S1); pairwise species comparisons under drought, Holm-adjusted (Table S8); planned contrasts of legumes vs maize (Table S4). Estimates and 95% confidence intervals are on the analysis (transformed) scale given in Table S3.
4. **Comparison with bulk soil.** Rhizosheath C and N contents are compared with the bulk-soil value by one-sided one-sample t-tests, Holm-adjusted across all species × soil × water-regime groups (daggers in Figs 3 and S1).
5. **Response ratios** (Fig. 5). Root length and rhizosheath mass of each drought mesocosm are divided by the well-watered geometric mean of the same genotype and soil. Genotype means are geometric means of these ratios; species means are geometric means of the genotype means, so each genotype counts equally.

Means in figures and tables are of untransformed data and are not floored at zero: a negative mean of excess C or N indicates rhizosheath C or N content below the bulk-soil value.

## Data dictionary (`Data.xlsx`)

One sheet per species or maize origin: `German Maize`, `African Maize`, `Soybean`, `Cowpea`. All sheets have the same columns.

| Column | Unit | Description |
|---|---|---|
| Pot | – | Mesocosm number, unique within each sheet |
| Soil type | – | Silt Loam or Sandy Loam |
| Moisture content | – | Well-Watered (~0.8 × pot capacity) or Drought (~0.4 × pot capacity) |
| Genotype | – | Genotype name |
| Total Root Length | mm | Total root length from image analysis of scanned roots (converted to m by the code) |
| Root Diameter | mm | Mean root diameter (not used in the analysis) |
| Rhizosheath Mass | g | Dry rhizosheath mass |
| Ct mgC/g | mg C g⁻¹ | Rhizosheath C content |
| Nt mgN/g | mg N g⁻¹ | Rhizosheath N content |
| Total Carbon | mg | Ct × rhizosheath mass (bulk-soil C is subtracted by the code) |
| Total Nitrogen | mg | Nt × rhizosheath mass (bulk-soil N is subtracted by the code) |
| Shoot Area | cm² | Shoot image area (not used in the analysis) |
| Root/Shoot | – | Root area / shoot area (not used in the analysis) |

Empty cells are missing values (sample lost or not measured); Supplementary Table S2 gives the resulting sample sizes.

Genotype names follow the data sheets. Three soybean genotypes appear as "Tax 1835-10E", "Tax 1987-62F" and "Tax 2024-7E" (TGx 1835-10E, TGx 1987-62F and TGx 2024-7E in the paper), and the maize hybrid "P888" is P8888.

## How to cite

If you use these data or this code, please cite the article:

Gupta S, Olanipon D, Hosseini B, Pausch J, Hafner BD, Derera J, Zarebanadkouki M. Early drought shifts crop seedlings along a size–contact axis shaped by soil texture and species-associated differences in carbon at the root–soil interface. *Journal of Experimental Botany* (submitted).

Citation metadata for this repository are in `CITATION.cff`.

## License

The code (`code_JXB.py`, `make_figures_tables.py`) is released under the [MIT License](LICENSE). The data (`Data.xlsx`) and the generated figures, tables and statistics in `outputs/` are released under the [Creative Commons Attribution 4.0 International License](LICENSE-DATA) (CC BY 4.0). Please cite the article when you use either.

## Contact

Saniv Gupta (saniv.gupta@tum.de) and Mohsen Zarebanadkouki (mohsen.zare@tum.de), Chair of Soil Biophysics and Environmental Systems, Technical University of Munich.
