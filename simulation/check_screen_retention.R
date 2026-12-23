#!/usr/bin/env Rscript
# Fraction of target edges retained by the Stage 1 screen on the data of Table 1 (D.4 text, 2026-11-13).
suppressPackageStartupMessages(library(parallel))
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("R/generators.R", "R/s3me.R", "R/eval_revision.R", "simulation/common_exact_data.R")) source(file.path(root, f))
cells <- expand.grid(graph = c("ER2", "BA1"), p = c(50, 200), stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(cells)), function(ci) { cell <- cells[ci, ]
  do.call(rbind, mclapply(1:50, function(rep) {
    d <- main_data(cell$graph, rep, sigma = 0.2, p = cell$p); Tg <- target_of(d) > 0
    cand <- smooth_screen_fast(tail_transform(d$X)$Zc)$cand
    data.frame(cell, rep = rep, retained = sum(cand & (Tg | t(Tg)) & Tg) / sum(Tg))
  }, mc.cores = 4)) }))
write.csv(res, file.path(root, "results", "check_screen_retention.csv"), row.names = FALSE)
print(aggregate(retained ~ graph + p, res, mean))
