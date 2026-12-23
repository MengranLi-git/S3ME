# Simulation and Application Scripts

Every script runs from the repository root (e.g. `Rscript simulation/exp_revision_main.R main 50 4`)
and writes to `results/`. All simulations use 50 replicates per setting.

Evaluation target: the minimum max-linear DAG for max-linear data (with or without propagating
noise); the generating DAG when the aggregation rule, the link or the edge transmission is changed.
`common_exact_data.R` (`main_data()`, `target_of()`) fixes the data and the target for the p = 50
settings of Supplemental Section D, using the seeds of `exp_revision_main.R`, so the exact-model
and sigma = 0.2 cells are identical across Table 1, the Section D tables and the D.4 ablation.

## Library (`R/`)

| File | Content |
|---|---|
| `s3me.R` | `run_s3me()`: tail transform, smooth screen, greedy search with path penalty |
| `generators.R` | `generate_data()`, `minimal_dag()` |
| `eval_revision.R` | `metrics()`, `orient_by_order()` |
| `baselines.R` | GKL, QTree |
| `scalings.R` | Scalings with thresholding (Kluppelberg & Krali) |
| `order_score.R` | tail-risk score restricted to a causal order (Table S5) |
| `skeleton.R` | lasso screen of the original submission (ablation in Section D.4 only) |

## Main Paper

| Item | Script(s) | Output |
|---|---|---|
| Table 1, ER(2), BA(2), in-hub BA(1) | `exp_revision_main.R` (sets `main`, `ba1`), `exp_revision_maxlin_baselines.R`, `exp_revision_scalings.R` (blocks `table1`, `table1ba2`) | `exp_revision_main*.csv`, `exp_revision_ba1*.csv`, `exp_revision_scalings_table1*.csv` |
| Table 1, out-hub, near-tree | `exp_revision_struct_p.R`, `exp_revision_struct_tree_p.R` | `exp_revision_struct_p.csv`, `exp_revision_struct_tree_p.csv` |
| Table 1, chain, mixed tree | `exp_revision_trees.R`, `exp_revision_trees_qtree.R` | `exp_revision_trees*.csv` |
| Section 5.3 summary | see Table S4 | |
| Danube (Section 6.1) | `application/app_danube_outdeg.R` (u = n^0.3, q = 0.05, one-child constraint) | `app_danube_outdeg.csv` |
| Figure 2 (Danube graph) | `application/plot_danube_panels.R` | |
| Table 2, Figure 3 (S&P 500) | `application/app_sp500.R`, `sp500_sectors.R`, `sp500_resummarise.R`, `plot_sp500.R`, `sector_plot.R` | `app_sp500_*` |

## Supplement, Section D

| Item | Script(s) | Output |
|---|---|---|
| Table S1 threshold | `exp_revision_thresh_main.R` | `exp_revision_thresh_main.csv` |
| ER(1) and screen F1 (D.2 text) | `exp_revision_main.R` (`main`, p = 50) | `exp_revision_main.csv` |
| In-hub missed edges (D.2 text) | `check_inhub_missed.R` | `check_inhub_missed.csv` |
| Table S2 d_max | `exp_revision_dmax.R` | `exp_revision_dmax.csv` |
| Table S3 skeleton F1 and SHD | Table 1 scripts (`skel_F1`, `shd` columns) | as Table 1 |
| Table S4 departures | `exp_revision_departures_main.R` | `exp_revision_departures_main.csv` |
| ER(1) additive (D.3 text) | `exp_revision_main.R` (set `sum`) | `exp_revision_sum*.csv` |
| D.4 ablation (global event, lasso screen); D.6 path penalty (tau = 0) | `exp_revision_ablation_main.R` | `exp_revision_ablation_main.csv` |
| Stage 1 retention (D.4 text) | `check_screen_retention.R` | `check_screen_retention.csv` |
| Table S5 order vs score | `exp_revision_orderscore.R` | `exp_revision_orderscore.csv` |
| Scalings implementation check (D.5) | `check_scalings_population.R`, `check_scalings_n.R` | `check_scalings_population.csv`, `check_scalings_n.csv` |
| Table S6 sample size; D.6 diagnostics | `exp_revision_ncurve_main.R` | `exp_revision_ncurve_main*.csv` |
| BA(2) at n = 5000 (D.2 text) | `exp_revision_main.R` (set `largen`) | `exp_revision_largen*.csv` |
| Greedy search (D.6, Section 3) | `exp_revision_extra.R scoregap`, `exp_revision_extra.R exact8` | `exp_revision_scoregap.csv`, `exp_revision_exact8.csv` |
| Table S7 Assumption 1 violation check | `exp_revision_extra.R assume`, `diag_assume_errors.R` | `exp_revision_assume.csv`, `diag_assume_errors.csv` |

## Supplement, Section E

| Item | Script(s) | Output |
|---|---|---|
| Table S8 Danube calibration | `application/calib_danube_q.R` | `app_danube_calibration_q.csv` |
| Table S9 Danube with/without one-child constraint | `application/app_danube_outdeg.R` | `app_danube_outdeg.csv` |
| Danube unconstrained fit, other methods, derived proxy (E text) | `application/app_danube.R` | `app_danube_sensitivity.csv`, `app_danube_methods.csv` |
| Danube direction diagnostics (E text) | `application/diag_danube.R` | printed output |
