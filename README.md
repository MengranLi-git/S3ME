# S3ME: Skeleton-based Structural learning via Max-linear Extremes

R code for **Tail-Induced Asymmetry in High-Dimensional Causal Discovery with Latent Confounding** (Mengran Li & Daniela Castro-Camilo).

## Repository Structure

```
S3ME/
├── R/                          # Core method functions
│   ├── generators.R            #   Max-linear SEM data generator
│   ├── skeleton.R              #   Nodewise tail LASSO skeleton estimation
│   ├── orientation.R           #   Greedy tail DAG orientation (add/del/reverse)
│   ├── methods.R               #   S3ME, EGlasso, EMST method wrappers
│   ├── performance.R           #   Graph evaluation metrics + pruning analysis
│   ├── csd_wrapper.R           #   CSD baseline wrapper
│   └── ease_wrapper.R          #   EASE baseline wrapper
│
├── simulation/                 # Simulation experiments
│   ├── run_simulation.R        #   Quick demo run
│   ├── experiment_1.R          #   Main experiment (S3ME vs EASE vs FGES)
│   ├── experiment_2.R          #   Experiment 2
│   ├── experiment_3_threshold.R#   Threshold sensitivity
│   ├── experiment_n1000_fixed.R#   Fixed n=1000 experiment
│   ├── exp1_lambda_tuning.R    #   Lambda tuning
│   └── robust_graph.R          #   Robustness checks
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
install.packages("graphicalExtremes")  # for EGlasso/EMST baselines and Danube data
# install.packages("causalXtreme")     # for EASE baseline (optional)
# install.packages("rcausal")          # for FGES baseline (optional)
```

## Quick Start

```r
# Simulate data
source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")

dat <- generate_data(n = 1000, p = 20, m = 3, graph = "BA", seed = 1)

# Run S3ME
res <- run_s3me(dat$X, S = NULL)
```

## License

MIT License. See [LICENSE](LICENSE) for details.
