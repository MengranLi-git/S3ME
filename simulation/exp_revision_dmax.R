#!/usr/bin/env Rscript
# Screening cap d_max in {10, 20, 30}: S3ME on the sigma = 0.2 cells of exp_revision_main.R (same data and seeds),
# in-hub BA(1) trees and ER(2), BA(2) graphs, p in {50, 100, 200}. Usage: Rscript exp_revision_dmax.R <reps> <cores>
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/s3me.R")); source(file.path(root, "R/eval_revision.R"))
args <- commandArgs(TRUE); reps <- as.integer(args[1]); cores <- as.integer(args[2])
cells <- expand.grid(graph = c("BA1", "ER2", "BA2"), p = c(50, 100, 200), stringsAsFactors = FALSE)
one <- function(rep, cell) {
  m <- as.integer(substr(cell$graph, 3, 3)); gr <- substr(cell$graph, 1, 2)
  seed <- 10000 * match(cell$graph, c("ER1", "ER2", "BA2", "BA1")) + 100 * cell$p + rep
  d <- generate_data(n = 1000, p = cell$p, graph = gr, edges_per_step = m, conf_targets = 0, noise_sd = 0.2,
                     link = "max", seed = seed)
  Tg <- minimal_dag(d$W)
  do.call(rbind, lapply(c(10, 20, 30), function(cp) { r <- run_s3me(d$X, cap = cp)
    data.frame(cell, sigma = 0.2, cap = cp, rep = rep, t(metrics(Tg, r$dag)), secs = r$time) }))
}
res <- NULL
for (ci in seq_len(nrow(cells))) {
  rr <- mclapply(seq_len(reps), one, cell = cells[ci, ], mc.cores = cores, mc.preschedule = FALSE)
  res <- rbind(res, do.call(rbind, rr[vapply(rr, is.data.frame, TRUE)]))
  write.csv(res, file.path(root, "results/exp_revision_dmax.csv"), row.names = FALSE)
  message(sprintf("[%s] cell %d/%d done", format(Sys.time(), "%H:%M"), ci, nrow(cells)))
}
