
<h1 align="center">TLASSO-SAR</h1>

<p align="center">
  <strong>Robust LASSO method for spatial autoregressive model</strong>
</p>

<p align="center">
  Jinyao Wang · Lingtao Kong · Yanli Zhang
  <br>
  School of Statistics and Mathematics
  <br>
  Shandong University of Finance and Economics
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Language-R-276DC3?logo=r" alt="R">
  <img src="https://img.shields.io/badge/License-MIT-green" alt="MIT License">
</p>

---

## Overview

This repository provides the R implementation of the proposed TLASSO method for robust variable selection in spatial autoregressive (SAR) models, combining Tukey's biweight loss with the adaptive LASSO penalty and a Gaussian-calibrated spatial Jacobian term.

---

## Repository Structure

| File | Description |
| :--- | :--- |
| `TLASSO_simulation.R` | Simulation studies and sensitivity analyses |
| `TLASSO_empirical.R` | Boston housing data analysis |
| `README.md` | Documentation |
| `LICENSE` | MIT License |

---

## Requirements

The simulation script uses base R. The empirical script requires the `spData` and `Matrix` packages.

Install the required packages using:

```r
install.packages(c("spData", "Matrix"))
```

---

## Usage

### Simulation studies

```bash
Rscript TLASSO_simulation.R
```

### Empirical analysis

```bash
Rscript TLASSO_empirical.R
```

The simulation study uses 100 replications per configuration. Random seeds are specified in the scripts to facilitate reproducibility.

---

## Output Files

| Analysis | Output |
| :--- | :--- |
| Simulation | Replication results, summary statistics, and computation times |
| Empirical | Evaluation metrics and coefficient estimates |

Results are automatically saved as CSV files in the current working directory.

---

## Data Availability

Simulation data are generated within the script. The Boston housing data are publicly available through the R package `spData`.

---

## License

This repository is licensed under the MIT License. See [LICENSE](LICENSE) for details.
