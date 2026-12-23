#!/usr/bin/env Rscript
# Implementation check for scalings with thresholding: replace the empirical squared scalings by their
# population values. For X = A x_max Z with Frechet(2) Z and rows of A standardised, the squared scaling of
# max_i w_i X_i equals sum_k max_i (w_i a_ik)^2. Rows of X2 are then the atoms a_{.k}, and .sc2 is the sum.
suppressPackageStartupMessages({ library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/scalings.R"))
source(file.path(root, "R/eval_revision.R"))
maxpath_B <- function(W) { p <- nrow(W); G <- (W > 0)
  ord <- as.integer(topo_sort(graph_from_adjacency_matrix(G * 1), mode = "out")); B <- diag(p)
  for (j in ord) for (i in which(G[, j])) B[, j] <- pmax(B[, j], B[, i] * W[i, j]); B }
.sc2 <- function(R2, Mx, m, k) sum(Mx^2)                      # population squared scaling
out <- NULL
for (g in c("ER2", "BA1")) for (p in c(8, 20, 50)) for (rep in 1:10) {
  m <- as.integer(substr(g, 3, 3))
  d <- generate_data(n = 50, p = p, graph = substr(g, 1, 2), edges_per_step = m, conf_targets = 0,
                     noise_sd = 0, seed = 1000 * p + rep + if (g == "BA1") 5e5 else 0)
  B <- maxpath_B(d$W); A <- t(sqrt(B)); A <- A / sqrt(rowSums(A^2))   # A[i, k] = a_ik, Frechet(2) scale
  gen <- .kk_order(t(A), k = NA)
  anc <- B > 0; diag(anc) <- FALSE
  order_ok <- all(gen[row(anc)[anc]] < gen[col(anc)[anc]])      # every ancestor in an earlier generation
  Ah <- .kk_A(t(A), gen, k = NA)
  Tg <- minimal_dag(d$W)
  f1 <- sapply(c(1e-6, 0.025, 0.05, 0.1), function(dl) metrics(Tg, .kk_threshold(Ah, gen, dl))["F1"])
  out <- rbind(out, data.frame(graph = g, p = p, rep = rep, order_ok = order_ok,
                               max_coef_err = max(abs(Ah - A)), F1_d1e6 = f1[1], F1_d025 = f1[2], F1_d05 = f1[3], F1_d1 = f1[4]))
}
write.csv(out, file.path(root, "results/check_scalings_population.csv"), row.names = FALSE)
print(aggregate(cbind(order_ok, max_coef_err, F1_d1e6, F1_d025, F1_d05, F1_d1) ~ graph + p, out, function(x) signif(mean(x), 3)))
