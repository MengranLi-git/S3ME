# S3ME: Skeleton-based Structural learning via Max-linear Extremes

R code for the simulation studies and data applications in:

> **Tail-Induced Asymmetry in High-Dimensional Causal Discovery with Latent Confounding**
> Mengran Li & Daniela Castro-Camilo

## Method Overview

**S3ME** is a two-stage extremal causal discovery method for learning DAGs from heavy-tailed data in the presence of latent confounders:

1. **Skeleton estimation** — Nodewise extremal LASSO on log-Pareto tail transforms, with optional proxy adjustment for latent confounders
2. **Greedy orientation** — Forward-backward DAG search using max-linear BIC scoring (add / delete / reverse moves)

## Repository Structure

```
S3ME/
├── R/                              # Core method functions
│   ├── generators.R                #   Max-linear SEM data generator
│   ├── skeleton.R                  #   Nodewise tail LASSO skeleton estimation
│   ├── orientation.R               #   Greedy tail DAG orientation (add/del/reverse)
│   ├── methods.R                   #   S3ME wrapper (skeleton + orientation)
│   ├── performance.R               #   Graph evaluation metrics + pruning analysis
│   └── ease_wrapper.R              #   EASE baseline wrapper
│
├── simulation/                     # Simulation experiments (Section 5)
│   ├── experiment_1.R              #   High-dimensional scaling (p = 20–200)
│   ├── experiment_2.R              #   Confounding sensitivity (conf_s = 0–p)
│   ├── experiment_3_threshold.R    #   Threshold sensitivity (Supplemental G)
│   ├── robust_graph.R              #   BA vs ER robustness (Supplemental H)
│   ├── plot_exp1_boxplot.R         #   Figures for Experiment 1
│   └── plot_exp3_threshold.R       #   Figure for threshold sensitivity
│
├── application/                    # Real data applications (Section 6)
│   ├── danube.R                    #   Danube River network
│   ├── danube_compare.R            #   Danube true vs estimated DAG comparison
│   ├── sp500.R                     #   S&P 500 tail risk network
│   ├── sp500_select.R              #   Lambda selection via BIC curve
│   ├── sector_plot.R               #   GICS sector colour plot
│   ├── data/                       #   Application datasets
│   └── results/                    #   Output files (CSV, PDF)
│
├── LICENSE                         # MIT
└── README.md
```

## Dependencies

**Required:**

```r
install.packages(c("glmnet", "igraph"))
```

**For the Danube application:**

```r
install.packages("graphicalExtremes")  # provides the danube dataset
```

**For baselines (optional, used in simulation):**

```r
# install.packages("causalXtreme")     # EASE baseline (Experiments 1 & 2)
# install.packages("rcausal")          # FGES baseline (Experiment 1)
```

## Quick Start

```r
source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")

# Simulate data from a max-linear SEM with latent confounders
dat <- generate_data(n = 1000, p = 20, edges_per_step = 3, graph = "BA", seed = 1)

# Run S3ME
res <- run_s3me(dat$X, S = NULL, deg_cap = 10, indeg_cap = 10)

# res$skel_bin  — estimated skeleton (binary adjacency)
# res$dag       — estimated DAG     (binary adjacency)
# res$time      — elapsed time
```

## Running Experiments

All scripts assume the working directory is the repository root.

```bash
# Experiment 1: S3ME vs EASE vs FGES (n = 1000, p in {20, 50, 100, 200})
Rscript simulation/experiment_1.R

# Experiment 2: confounding sensitivity (n = 1000, p = 100)
Rscript simulation/experiment_2.R

# Experiment 3: threshold sensitivity (Supplemental)
Rscript simulation/experiment_3_threshold.R

# Robustness: BA vs ER graph types (Supplemental)
Rscript simulation/robust_graph.R
```

Results are saved as `.rds` files under `simulation/output/` (created at runtime).

## Running Applications

```bash
# Danube River network
Rscript application/danube.R

# Danube: true vs estimated DAG comparison figure
Rscript application/danube_compare.R

# S&P 500 tail risk network
Rscript application/sp500.R

# Lambda selection (BIC curve)
Rscript application/sp500_select.R

# Sector-coloured DAG plot
Rscript application/sector_plot.R
```

Application outputs (figures and CSV files) are saved under `application/results/`.

## License

MIT License. See [LICENSE](LICENSE) for details.
