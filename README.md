# Cytometric fingerprinting of a cooling water microbial community

**Status:** in progress (started December 2026)
**Type:** self-directed learning project using public tutorial data (no new biological finding is claimed)
**Author:** Hadeer Ibrahiem

## Question
How does phenotypic diversity of a cooling water microbial community change over a reactor cycle when it is described from flow cytometry data alone, and how robust is that description to analysis choices (kernel bandwidth, number of cells per sample)?

## Background
Flow cytometry measures cells one at a time (size, granularity, DNA stain fluorescence) without sequencing. The Phenoflow R package turns each sample into a *cytometric fingerprint* (a kernel density estimate over the chosen channels) and computes phenotypic diversity from it. This is diversity of cell properties, not of species.

## Data
The test dataset `flowData` that ships with the Phenoflow R package (flow cytometry of a cooling water community, SYBR Green I stain). No data are stored in this repository.

- 41 samples over 33 days (day -7 to day 26)
- Reactor phases (as labelled in the sample names): precycle 4 (days -7 to -1), start 5 (day 0), operation 20 (days 1-20), shutdown 7 (day 21), postcycle 5 (days 22-26). I do not have the authors' exact definitions of these phases.
- Cells per sample after gating: minimum 9,143, median about 29,000, maximum 67,033

## Methods
All steps follow the Phenoflow tutorial unless stated otherwise (see Credits). Script: `scripts/phenoflow_analysis.R`.

1. Transform FL1-H, FL3-H, SSC-H and FSC-H with `asinh`.
2. Gate cells on FL1-H vs FL3-H with a polygon gate (coordinates taken from the tutorial, which gives no derivation; checked visually on samples 1, 10, 25 and 41, where 87-94% of cells fell inside the gate). Apply to all samples with `Subset()`.
3. Extract metadata (day, reactor phase, time point) from the sample names.
4. Normalize all four channels by the global maximum of FL1-H (values 0-1).
5. Build fingerprints with `flowBasis()` (128 bins, bandwidth 0.01).
6. Alpha diversity: D2 with bootstrap error (`Diversity()`, d = 3, R = 999).
7. Beta diversity: PCoA of the fingerprints (`beta_div_fcm()`).
8. Extra checks: PCoA coloured by day range (first group = days -7 to 0, i.e. precycle plus day 0) and by time point.
9. Sensitivity analyses:
   - Kernel bandwidth 0.005, 0.01, 0.02, 0.04 (R = 20 bootstraps).
   - Number of cells: correlation of D2 with cells per sample, and resampling all samples to the smallest size (9,143 cells, one random draw, seed 777).

## Results

### Alpha diversity (D2) over time
![D2 by day](results/figures/D2_by_day.png)

D2 dipped to about 960 on days 2-3 of operation, rose to a maximum of about 1,380 around days 12-14, then fell sharply between days 15 and 18 to about 790-860 (days 17-20), and stayed lower during shutdown and postcycle than before the cycle (precycle: 1,063-1,155). The five start samples (day 0) range from 914 to 1,493 and the seven shutdown samples (day 21) from 784 to 992, so samples taken on the same day can differ considerably. Bootstrap error (sd.D2) is about 22-29, small relative to these changes; it reflects cell sampling, not biological replication (one measurement per sample).

Mean D2 per reactor phase:

| Phase | Samples | Mean D2 |
|---|---|---|
| Precycle | 4 | 1124 |
| Start | 5 | 1191 |
| Operation | 20 | 1114 |
| Shutdown | 7 | 892 |
| Postcycle | 5 | 933 |

The operation mean is close to the precycle mean because the dip and the peak within operation cancel out, so the phase means hide the change over time; the day-by-day plot is more informative.

### Beta diversity (PCoA)
![PCoA by phase](results/figures/PCoA_by_phase.png)

Axis 1 explains 36% and Axis 2 12.5% of the variation. Precycle samples cluster tightly; start samples are widely spread; operation samples fall into a left and a right group; shutdown and postcycle samples are split between left and right. Phases do not separate cleanly. Axis 2 appears to follow time (earlier days lower, later days higher), whereas the left-right split on Axis 1 is not explained by reactor phase, day range or time point (cause not investigated). This is a visual impression, not a statistical test.

### Sensitivity to bandwidth
![Bandwidth sensitivity](results/figures/sensitivity_bandwidth.png)

The pattern of D2 over time was the same at all four bandwidths; only the absolute D2 scale changed. Spearman correlations of D2 between bandwidths ranged from 0.90 to 0.99 (lowest between 0.005 and 0.04), so the ordering of samples was largely unaffected. The drop from precycle to postcycle level was relatively smaller at the widest bandwidth (roughly 5% at 0.04, against about 17-20% at 0.01 and 0.005; read from the plot).

### Sensitivity to number of cells
![Resampling](results/figures/sensitivity_sample_size.png)

D2 was moderately negatively correlated with the number of cells per sample (Spearman -0.46; cause not investigated). After resampling all samples to equal size (one random draw), the ranking of samples was almost unchanged (Spearman 0.98), but D2 was higher after resampling in 33 of 41 samples (median change +17, largest +159, on D2 values of roughly 800-1,500). The direction fits the negative correlation above (fewer cells, higher D2), so absolute D2 values depend somewhat on cell number.

## Limitations
- Learning project on public tutorial data; it does not claim a new finding.
- Gate coordinates, channels and settings come from the tutorial and are specific to its instrument and stain; the gate's left edge is a judgment call.
- D2 describes cell phenotypes, not species, and its absolute values depend on settings (bandwidth, cell number); only trends and comparisons are interpreted.
- One measurement per sample and uneven group sizes (4 to 20 samples per phase); no statistical test between phases was done.
- The resampling check used a single random draw.
- Sensitivity to the gate position was not tested: [update this line if section 8c is done].

## How to rerun
```r
install.packages(c("devtools", "ggplot2", "vegan", "BiocManager"))
BiocManager::install(c("flowCore", "flowViz", "flowAI", "phyloseq"))
devtools::install_github("CMET-UGent/Phenoflow_package")
source("scripts/phenoflow_analysis.R")
```
Run from the project folder. Tested with R 4.6.2 (see `results/sessionInfo.txt`). The sensitivity loops and 999 bootstraps take several minutes.

## Repository contents
- `scripts/phenoflow_analysis.R` : the full analysis
- `results/figures/` : figures used above
- `results/tables/` : diversity values per sample
- `results/sessionInfo.txt` : R and package versions

## Credits
- Phenoflow package and tutorial (Props R and collaborators, CMET, Ghent University): https://github.com/CMET-UGent/Phenoflow_package
- Props R, et al. (2016) Methods Ecol Evol 7:1376.