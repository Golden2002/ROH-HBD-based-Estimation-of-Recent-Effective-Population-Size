# HBD-ROH Simulator: Tree-Sequence-Based Coalescent Simulation & Effective Population Size Estimation

> A ROH/HBD‑based Estimation pipeline of Recent Effective Population Size

This repository contains tools to simulate runs of homozygosity (ROH) under different demographic scenarios and to compare the simulated ROH length spectrum with empirical data from population genomic studies. The goal is to estimate the recent effective population size (*N*<sub>e</sub>) that best explains the observed ROH distribution.

## Introduction
This repository provides an efficient, reproducible toolkit built on the `msprime` and `tskit` ecosystem for:

1. Simulating genome-wide homozygous-by-descent (HBD) segments using coalescent tree sequences
2. Detecting HBD tracts (commonly known as runs of homozygosity, ROH) via TMRCA thresholding
3. Benchmarking simulated HBD length spectra against empirical population genomic data
4. Quantitatively estimating the recent effective population size (Ne) that best explains observed HBD patterns

This tool implements a standardized, tree-sequence-based method for simulating **homozygous-by-descent (HBD)** segments via coalescent modeling, and for quantitatively comparing the resulting HBD length spectra (also widely referred to as runs of homozygosity, ROH, in population genetics) with empirical HBD data derived from population genomic studies.

HBD segments are identified by computing the time to the most recent common ancestor (TMRCA) across the two homologous haplotypes of each diploid individual. Contiguous genomic regions where TMRCA falls below a user-specified threshold are merged into discrete HBD tracts. The core objective of this toolkit is to infer the recent effective population size (Ne) that provides the best statistical fit to the observed HBD length distribution in the target population.

### Core Mechanism

For each simulated diploid individual, we calculate the TMRCA along every position of the genome between its two parental haplotypes. Consecutive regions with TMRCA below a configurable cutoff are merged into continuous HBD segments. By generating HBD distributions across a gradient of Ne values, we perform model fitting to recover the demographic history underlying real genomic datasets.

## Contents

- **`simulate_roh.py`** – Python script using *msprime* to simulate genome-wide ROH segments for a range of *N*<sub>e</sub> values.
- **`plot_roh_spectrum.R`** – R script to visualise the ROH length spectrum of target population(s) together with the simulated spectra, and to estimate the best‑matching *N*<sub>e</sub>.

## Dependencies

### Python (simulate_hbd.py)
- `msprime` (≥1.0)
- `numpy`
- `pandas`

Installation via conda:
```bash
conda create -n roh_env python=3.9 msprime numpy pandas
conda activate roh_env
```

### R (HBD_spectrum_Ne_estimated)
- `dplyr`
- `ggplot2`
- `tidyr`

Install from within R:
```r
install.packages(c("dplyr", "ggplot2", "tidyr"))
```

---

## Step 1: Simulate ROH spectra with Python

The Python script `simulate_hbd.py` uses coalescent simulations to generate ROH segments for a set of user‑specified effective population sizes. It outputs a CSV file containing the mean number of ROH per individual in each predefined length bin.

**Simulation of ROH under different effective population sizes.**
 We used the coalescent simulator *msprime* (Kelleher et al. 2016) to generate genome-wide ROH segments under a constant population size model. Simulations were performed for a range of diploid effective population sizes: *N*e = 100, 500, 1000, 1500, 2500, and 3000. For each *N*e, we simulated 30 unrelated diploid individuals (*n* = 30) and repeated the entire process once (or *k* times for variance estimation, as specified in the text). Genomic regions were modeled according to the human autosomal genetic map (e.g., chromosomes 1 and 2), with physical length derived as genetic length (cM) × 1 Mb and a uniform recombination rate of 1 × 10−8 per base pair per generation.  

For every simulated tree sequence, we extracted the pairwise time to the most recent common ancestor (*T*MRCA) along the genome for each individual (the two haplotypes). Continuous segments where *T*MRCA remained below a predefined threshold of *t* = 150 generations (≈ 3,750–4,500 years before present, assuming a 25–30 year generation interval) were merged into ROH. The physical length of each ROH (bp) was converted to genetic distance (cM) using the constant recombination rate, and only segments ≥ 2 cM were retained for downstream analysis. These ROH segments were then assigned to predefined length bins: 2–4, 4–6, 6–8, 8–10, 10–12, 12–14, 14–16, 16–18, and ≥18 cM. For each *N*e and each bin, we computed the mean number of ROH per individual, the standard deviation, the standard error of the mean (SEM), and the 95% confidence interval across simulation replicates.

### Key configuration parameters (editable inside the script)

| Parameter             | Typical value                        | Rationale                                                    |
| --------------------- | ------------------------------------ | ------------------------------------------------------------ |
| `Ne_list`             | `[100, 500, 1000, 1500, 2500, 3000]` | Covers plausible recent *N*<sub>e</sub> for human populations. |
| `TMRCA_THRESHOLDS`    | `[20]`                               | 20 generations (~ 400‑600 years) captures recent common ancestry. |
| `SIMULATION_MODE`     | `'autosomes'`                        | Simulates the 22 human autosomes (genetic lengths from a standard map). Alternatively `'single'` for a test chromosome. |
| `AUTOSOME_LIST`       | `['1', '2']`                         | Select which chromosomes to simulate (reduce runtime).       |
| `N_REPLICATES`        | `1`                                  | Number of independent simulation replicates per *N*<sub>e</sub>. Increase for variance estimates. |
| `N_INDIV`             | `30`                                 | Number of diploid individuals per replicate.                 |
| `MIN_LENGTH_CM`       | `2.0`                                | Minimum ROH length (cM); shorter segments are discarded (common in ROH studies to reduce false positives). |
| `BINS` / `BIN_LABELS` | 2‑4, 4‑6, …, 18+ cM                  | Standard bins for ROH spectrum analysis; tail bins may be merged later for stability. |

> tips: More Chromosomes（Longer Quasi-Sequence）with lower `TMRCA_THRESHOLDS` is recommended！

### How to run

```bash
python3 simulate_roh.py
```

By default it creates a folder `msprime_roh_output/` containing:
- `roh_binned_fig7_t150.csv` – the main file needed by the R script.
- `roh_summary_t150.csv` – per‑*N*<sub>e</sub> summary statistics.
- `roh_individuals_t150.csv` – individual‑level data (optional).

---

## Step 2: Compare simulations with empirical data in R

The R script `HBD_spectrum_Ne_estimated.R` reads the empirical HBD data and the simulated CSV from Step 1, produces a multi‑population plot, and estimates the *N*<sub>e</sub> that minimises the root‑mean‑square error (RMSE) between observed and simulated ROH length distributions.

### Input data format

- **HBD file** (tab‑separated): columns ID1, ID2, CHR, Start, End, Length. The script retains only rows where ID1 = ID2 (homozygous segments) and filters by length.
- **Sample list files**: one file per population, each line containing one sample ID that matches ID1 in the HBD file.
- **Simulated CSV**: generated by `simulate_roh.py`, containing at least columns `Ne`, `length_cat`, `mean_count`.

### Key configuration parameters (editable at the top of the R script)

| Parameter             | Typical value                                       | Rationale                                                    |
| --------------------- | --------------------------------------------------- | ------------------------------------------------------------ |
| `min_len` / `max_len` | 2 / 300 cM                                          | Limits considered ROH length to the same range as simulations. |
| `merge_tail_bins`     | `TRUE`                                              | Merges 16‑18 cM and 18+ cM bins into a single “≥16 cM” bin because long ROH are very rare; merging stabilises the spectrum and avoids bins with zero counts. |
| `sim_alpha`           | 0.7                                                 | Transparency of simulation lines, reducing visual clutter.   |
| `pop_file_map`        | A named list of population → sample‑list file paths | Batch‑process multiple populations in one run.               |

### How to run

1. Edit the paths in the user configuration section: `base_dir`, `hbd_file`, `sim_file`, and the entries in `pop_file_map`.
2. Launch R and source the script:
```r
source("plot_roh_spectrum.R")
```
3. The script will create an output directory containing:
   - `Figure7_PopName_ROH_vs_sim.pdf` – one PDF per population with the ROH spectrum plot.
   - `estimated_Ne_summary.csv` – table with the best *N*<sub>e</sub> and RMSE for each population.

---

## How the *N*<sub>e</sub> estimation works

For each population, the script computes the **root‑mean‑square error (RMSE)** between the empirical average ROH count per bin and the simulated average for each *N*<sub>e</sub>:

$$
\text{RMSE} = \sqrt{\frac{1}{B}\sum_{b=1}^{B} \left( \bar{C}_{b}^{\text{obs}} - \bar{C}_{b}^{\text{sim}}(N_e) \right)^2 }
$$

The *N*<sub>e</sub> with the smallest RMSE is reported as the point estimate. The reasoning behind this simple approach is that the ROH length distribution is strongly shaped by recent effective population size; a simulation under a well‑matching *N*<sub>e</sub> should reproduce the overall shape of the observed spectrum.

---

## Tips & troubleshooting

- **Memory and runtime**: Simulating all 22 autosomes with many *N*<sub>e</sub> values can be memory‑intensive. Start with a subset of chromosomes (e.g., `AUTOSOME_LIST = ['1','2']`) and few replicates, then scale up.
- **Zero‑count bins**: If a population has no ROH in some bins, the script automatically fills them with 0 to avoid `NA` in the RMSE calculation. If **all** bins are zero, the population is skipped with a warning.
- **Plot legend**: Real population lines are solid, simulated lines are dashed. The legend is placed at the top‑right corner by default.
- **Reproducibility**: The Python script sets a random seed (`SEED = 42`). Change it to obtain independent simulation replicates.

---

## Example usage

```bash
# 1. Edit simulate_roh.py to set Ne_list, chromosomes, thresholds, etc.
python3 simulate_roh.py
# Output: msprime_roh_output/roh_binned_fig7_t150.csv

# 2. Edit plot_roh_spectrum.R:
#    - set hbd_file to your empirical HBD data
#    - set sim_file to the CSV generated above
#    - add populations to pop_file_map
Rscript plot_roh_spectrum.R
```

## Citation

If you use these scripts, please cite the relevant tools:  
- *msprime*: Kelleher et al. (2016) *PLoS Comput. Biol.*  
- R and packages: R Core Team, *dplyr*, *ggplot2*, *tidyr*.