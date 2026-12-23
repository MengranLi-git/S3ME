#!/usr/bin/env Rscript
# Table S1 (2026-11-12): threshold sensitivity u = n^a on the exact-model (sigma = 0) p = 50 ER(2) and
# in-hub BA(1) data of the main simulation design; the a = 0.3 cells coincide with the exact-model cells.
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("R/generators.R", "R/s3me.R", "R/eval_revision.R", "simulation/common_exact_data.R")) source(file.path(root, f))
args <- commandArgs(TRUE); reps <- as.integer(args[1]); cores <- as.integer(args[2])
cells <- expand.grid(graph = c("ER2", "BA1"), a = seq(0.2, 0.5, by = 0.05), stringsAsFactors = FALSE)
one <- function(rep, cell) {
  d <- main_data(cell$graph, rep); Tg <- target_of(d)
  r <- run_s3me(d$X, u = nrow(d$X)^cell$a)
  data.frame(cell, rep = rep, method = "S3ME", t(metrics(Tg, r$dag)), K = r$settings$K, secs = r$time)
}
outfile <- file.path(root, "results/exp_revision_thresh_main.csv"); res <- NULL
for (ci in seq_len(nrow(cells))) {
  rr <- mclapply(seq_len(reps), one, cell = cells[ci, , drop = FALSE], mc.cores = cores, mc.preschedule = FALSE)
  res <- rbind(res, do.call(rbind, rr[vapply(rr, is.data.frame, TRUE)])); write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] thresh cell %d/%d done", format(Sys.time(), "%H:%M"), ci, nrow(cells)))
}
