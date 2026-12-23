# S3ME: Sparse Structure Discovery in Multivariate Extremes

R code for the simulation studies and data applications in:

> **Causal Discovery in Multivariate Extremes via Tail Asymmetry**
> Mengran Li and Daniela Castro-Camilo
>
> [arXiv:2604.21620](https://arxiv.org/abs/2604.21620)

## Overview

Causal discovery in multivariate extremes is challenging because extreme observations are sparse, dependent, and often affected by latent common shocks. **S3ME** introduces *tail-induced asymmetry* as a principle for causal directionality in heavy-tailed systems: extreme events propagate asymmetrically so that forward tail prediction is systematically easier than backward prediction. This asymmetry identifies the parent sets of a recursive max-linear model, with two distinct scales of risk separation governing recovery of the directed core and the full graph.

The method is a two-stage data-driven framework implemented in `R/s3me.R`:

1. **Envelope-based skeleton screening** (Section 3.1) — penalised non-negative smooth-envelope regression of each node's log return period on the others, retaining candidate neighbours via an OR rule with a cap on neighbourhood size (`smooth_screen()`).
2. **Score-based DAG learning** (Section 3.2) — greedy add/delete/reverse search minimising a multivariate tail-prediction score with row-scaled EBIC and a path-dependent penalty (`greedy_path_dag()`).

## Repository Structure

```
S3ME/
├── R/                     # Method and helpers
│   ├── s3me.R             #   run_s3me(): envelope screening + score-based DAG learning
│   ├── generators.R       #   generate_data(), minimal_dag()
│   ├── eval_revision.R    #   metrics(), orient_by_order()
│   ├── baselines.R        #   GKL, QTree
│   ├── scalings.R         #   Scalings with thresholding (Kluppelberg & Krali)
│   ├── order_score.R      #   tail-risk score restricted to a causal order (Table S5)
│   └── skeleton.R         #   lasso screen of the original submission (ablation, Section D.4)
├── simulation/            # Simulation scripts (Sections 5 and Supplement D)
│   ├── README.md          #   maps every table/figure to the script that produces it
│   └── common_exact_data.R #  shared data generation for Section D experiments
├── application/           # Data applications (Section 6 and Supplement E)
│   └── data/              #   S&P 500 returns, VIX, Treasury yields
├── LICENSE
└── README.md
```

## Dependencies

```r
install.packages(c("igraph", "pcalg", "parallel", "graphicalExtremes"))
# Baselines
# EASE: causalXtreme
# QTree: python3 with numpy and networkx
```

## Quick Start

```r
source("R/generators.R"); source("R/s3me.R"); source("R/eval_revision.R")
d   <- generate_data(n = 1000, p = 50, graph = "ER", edges_per_step = 2, conf_targets = 0, seed = 1)
res <- run_s3me(d$X)                       # defaults: u = n^0.3, q = 0.05, cap = 10, gamma = 10
metrics(minimal_dag(d$W), res$dag)         # directed-edge precision, recall, F1, SHD
```

## Reproducing the Paper

[`simulation/README.md`](simulation/README.md) maps every table and figure in the paper and supplement to the script that produces it and its output file. All scripts run from the repository root and write to `results/`. For example:

```bash
Rscript simulation/exp_revision_main.R main 50 4       # Table 1 (ER, BA structures)
Rscript simulation/exp_revision_departures_main.R 50 4  # Table S4 (model departures)
Rscript application/app_danube_outdeg.R                  # Danube river network (Section 6.1)
Rscript application/app_sp500.R 0 4                      # S&P 500 tail-risk network (Section 6.2)
```

## License

MIT License. See [LICENSE](LICENSE) for details.
