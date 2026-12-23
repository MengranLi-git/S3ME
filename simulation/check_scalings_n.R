#!/usr/bin/env Rscript
# Supplemental Section D.4: Scalings with thresholding on one exact ER(2) graph (p = 50, sigma = 0) as n grows.
# Graph and weights of replicate 1 of the main design (common_exact_data.R); only n changes.
# Reports F1, precision and recall at delta = 0.1, and the estimated (square-root) coefficients of the
# selected false and true edges, and the share of false edges between ancestrally unrelated nodes. Usage: Rscript simulation/check_scalings_n.R
suppressPackageStartupMessages(library(igraph))
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("R/generators.R", "R/eval_revision.R", "R/scalings.R", "simulation/common_exact_data.R")) source(file.path(root, f))
.closure_anc <- function(G) { R <- G; repeat { R2 <- R | ((R %*% R) > 0); if (all(R2 == R)) return(R2); R <- R2 } }
out <- NULL
for (n in c(1e3, 2e4, 1e5)) {
  d <- main_data("ER2", 1, n = n); Tg <- target_of(d) > 0
  sc <- scalings_threshold(d$X, deltas = 0.1); E <- sc$dags[[1]] > 0     # E[j, i] = 1 for j -> i
  coef <- sqrt(pmax(t(sc$A), 0))                                         # coef[j, i]: estimated coefficient of j in i
  m <- metrics(Tg, E); Anc <- .closure_anc(d$W > 0); FP <- E & !Tg
  unrel <- FP & !Anc & !t(Anc)                                             # neither node is an ancestor of the other
  out <- rbind(out, data.frame(n = n, prec = m[["prec"]], rec = m[["rec"]], F1 = m[["F1"]],
    n_false = sum(FP), frac_false_unrelated = sum(unrel) / max(1, sum(FP)), med_coef_false = median(coef[E & !Tg]), med_coef_true = median(coef[E & Tg]),
    med_sq_false = median(t(sc$A)[E & !Tg]), med_sq_true = median(t(sc$A)[E & Tg]), secs = sc$time))
  print(out[nrow(out), ], digits = 3)
}
write.csv(out, file.path(root, "results/check_scalings_n.csv"), row.names = FALSE)
