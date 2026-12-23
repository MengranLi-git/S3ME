#!/usr/bin/env Rscript
# ==============================================================================
# Max-linear baselines GKL and QTree (R/baselines.R) on the same data as
# exp_revision_main.R: identical cells, generator calls and seeds, so the rows can
# be joined with results/exp_revision_<set>.csv.
# Usage: Rscript exp_revision_maxlin_baselines.R <set> <reps> <cores>
#   set: main, sum, largen, ba1 (cells of exp_revision_main.R)
#        ltheta, alpha, conf (cells of exp_revision_robust.R)
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/baselines.R"))
source(file.path(root, "R/eval_revision.R"))
args <- commandArgs(TRUE); set <- args[1]; reps <- as.integer(args[2]); cores <- as.integer(args[3])
cells <- switch(set,
  main   = expand.grid(graph = c("ER1", "ER2", "BA2"), p = c(50, 100, 200), sigma = c(0, 0.2),
                       link = "max", n = 1000, stringsAsFactors = FALSE),
  sum    = expand.grid(graph = c("ER1", "ER2", "BA2"), p = 50, sigma = 0, link = "sum", n = 1000,
                       stringsAsFactors = FALSE),
  largen = expand.grid(graph = c("ER1", "ER2", "BA2"), p = 50, sigma = 0, link = "max", n = 5000,
                       stringsAsFactors = FALSE),
  ba1    = rbind(expand.grid(graph = "BA1", p = c(50, 100, 200), sigma = c(0, 0.2), link = "max", n = 1000,
                             stringsAsFactors = FALSE),
                 data.frame(graph = "BA1", p = 50, sigma = 0, link = "sum", n = 1000),
                 data.frame(graph = "BA1", p = 50, sigma = 0, link = "max", n = 5000)),
  ltheta = expand.grid(graph = c("ER2", "BA1"), p = 50, theta = c(1, 2, 5, Inf), stringsAsFactors = FALSE),
  alpha  = expand.grid(graph = c("ER2", "BA1"), p = 50, alpha = c(0, 0.25, 0.5), stringsAsFactors = FALSE),
  conf   = expand.grid(graph = c("ER2", "BA1"), p = 100, sigma = 0.2, conf_frac = c(0, 0.2, 0.5, 1), stringsAsFactors = FALSE),
  confmult = expand.grid(graph = c("ER2", "BA1"), p = 100, sigma = 0.2, conf_frac = c(0.2, 0.5, 1), stringsAsFactors = FALSE),
  noise  = expand.grid(graph = c("ER2", "BA1"), p = 50, sigma = c(0.5, 1), stringsAsFactors = FALSE))
robust_sets <- c("thresh", "ltheta", "alpha", "conf", "proxy", "confmult", "noise")
one_robust <- function(rep, cell) {         # same data as exp_revision_robust.R
  m <- as.integer(substr(cell$graph, 3, 3)); gr <- substr(cell$graph, 1, 2); p <- cell$p; n <- 1000
  seed <- 50000 + 10000 * match(set, robust_sets) + 1000 * match(cell$graph, c("ER2", "BA1")) + rep
  theta <- if (!is.null(cell$theta)) cell$theta else Inf
  alpha <- if (!is.null(cell$alpha)) cell$alpha else 0
  nl <- if (set %in% c("conf", "confmult")) max(1, floor(0.1 * p)) else 1
  ct <- if (set %in% c("conf", "confmult")) round(cell$conf_frac * p) else 0
  d <- generate_data(n = n, p = p, graph = gr, edges_per_step = m, n_latent = nl, conf_targets = ct,
                     agg_theta = theta, edge_alpha = alpha, proxy_weight_range = c(0.6, 0.9), seed = seed,
                     noise_sd = if (!is.null(cell$sigma)) cell$sigma else 0,
                     conf_type = if (set == "confmult") "mult" else "maxlin")
  Tg <- if (is.infinite(theta) && alpha == 0) minimal_dag(d$W) else d$true_dag * 1
  ca <- if (ct > 0) d$conf_adj else NULL
  row <- function(meth, A, secs) data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A, 0 * A, ca)), secs = secs)
  t0 <- Sys.time(); out <- row("GKL", gkl(d$X), as.numeric(difftime(Sys.time(), t0, units = "secs")))
  t0 <- Sys.time(); Aq <- tryCatch(qtree(d$X), error = function(e) NULL)
  if (!is.null(Aq)) out <- rbind(out, row("QTree", Aq, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  out
}
one <- function(rep, cell) {
  if (set %in% robust_sets) return(one_robust(rep, cell))
  m <- as.integer(substr(cell$graph, 3, 3)); gr <- substr(cell$graph, 1, 2)
  seed <- 10000 * match(cell$graph, c("ER1", "ER2", "BA2", "BA1")) + 100 * cell$p + rep
  d <- generate_data(n = cell$n, p = cell$p, graph = gr, edges_per_step = m, conf_targets = 0,
                     noise_sd = cell$sigma, link = cell$link, seed = seed)
  Tg <- if (cell$link == "sum") d$true_dag * 1 else minimal_dag(d$W)
  row <- function(meth, A, secs) data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A)), secs = secs)
  t0 <- Sys.time(); Ag <- gkl(d$X); out <- row("GKL", Ag, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  t0 <- Sys.time(); Aq <- tryCatch(qtree(d$X), error = function(e) NULL)
  if (!is.null(Aq)) out <- rbind(out, row("QTree", Aq, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  out
}
outfile <- file.path(root, "results", sprintf("exp_revision_%s_maxlin.csv", set)); res <- NULL
for (ci in seq_len(nrow(cells))) {
  rr <- mclapply(seq_len(reps), one, cell = cells[ci, , drop = FALSE], mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " replicates failed")
  res <- rbind(res, do.call(rbind, rr[!bad])); write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] %s cell %d/%d done", format(Sys.time(), "%H:%M"), set, ci, nrow(cells)))
}
