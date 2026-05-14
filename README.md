# S3ME: Skeleton-based Structural learning via Max-linear Extremes

R code for **Tail-Induced Asymmetry in High-Dimensional Causal Discovery with Latent Confounding** (Mengran Li & Daniela Castro-Camilo).

## Repository Structure

```
S3ME/
├── R/                          # Core method functions
│   ├── generators.R            #   Max-linear SEM data generator
│   ├── skeleton.R              #   Nodewise tail LASSO skeleton estimation
│   ├── orientation.R           #   Greedy tail DAG orientation (add/del/reverse)
│   ├── methods.R               #   S3ME method wrapper
│   ├── performance.R           #   Graph evaluation metrics + pruning analysis
│   └── ease_wrapper.R          #   EASE baseline wrapper
│
├── simulation/                 # Simulation experiments
│   ├── experiment_1.R          #   Main experiment (S3ME vs EASE vs FGES)
│   ├── experiment_2.R          #   Confounding sensitivity (S3ME vs S3ME-no-proxy vs EASE)
│   ├── experiment_3_threshold.R#   Threshold sensitivity (Supplemental)
│   └── robust_graph.R          #   Graph type robustness: BA vs ER (Supplemental)
│
├── application/                # Real data applications
│   ├── danube.R                #   Danube River network
│   ├── sp500.R                 #   S&P 500 tail risk network
│   ├── sp500_select.R          #   Lambda selection via BIC curve
│   ├── sector_plot.R           #   GICS sector visualization
│   ├── data/                   #   Application datasets
│   └── results/                #   Output files
│
├── LICENSE                     # MIT
└── README.md
```

## Method Overview

**S3ME** is a two-stage extremal causal discovery method:

1. **Skeleton estimation** — Nodewise extremal LASSO on log-Pareto tail transforms, with optional proxy adjustment for latent confounders
2. **Greedy orientation** — Forward-backward DAG search using max-linear BIC scoring (add / delete / reverse moves)

## Dependencies

```r
install.packages(c("glmnet", "igraph"))
install.packages("graphicalExtremes")  # for Danube data
# install.packages("causalXtreme")     # for EASE baseline (experiment 1 & 2)
# install.packages("rcausal")          # for FGES baseline (experiment 1)
```

## Quick Start

```r
source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")

# Simulate data from a max-linear SEM with latent confounders
dat <- generate_data(n = 1000, p = 20, m = 3, graph = "BA", seed = 1)

# Run S3ME
res <- run_s3me(dat$X, S = NULL, deg_cap = 10, indeg_cap = 10)
```

## License

MIT License. See [LICENSE](LICENSE) for details.
