#!/usr/bin/env Rscript
# Table S5 (2026-11-12): departures from the exact model on the p = 50 ER(2) and BA(2) graphs of the
# main simulation design (same seeds as exp_revision_main.R, via common_exact_data.R). The sigma = 0
# and sigma = 0.2 cells reproduce the main design; the other cells change noise, aggregation or
# transmission on the same graphs. Targets: minimum DAG for max-linear data, generating DAG otherwise.
# Methods: S3ME, EASE on the S3ME skeleton, GES, GKL, QTree, Scalings (delta grid).
# Usage: Rscript exp_revision_departures_main.R <reps> <cores>
suppressPackageStartupMessages({ library(parallel); library(igraph); library(pcalg); library(causalXtreme) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("R/generators.R", "R/s3me.R", "R/baselines.R", "R/eval_revision.R", "R/scalings.R",
            "simulation/common_exact_data.R")) source(file.path(root, f))
args <- commandArgs(TRUE); reps <- as.integer(args[1]); cores <- as.integer(args[2])
set <- rbind(data.frame(setting = "exact", sigma = 0, theta = Inf, alpha = 0),
             data.frame(setting = paste0("noise", c(0.2, 0.5, 1)), sigma = c(0.2, 0.5, 1), theta = Inf, alpha = 0),
             data.frame(setting = paste0("ltheta", c(5, 2, 1)), sigma = 0, theta = c(5, 2, 1), alpha = 0),
             data.frame(setting = paste0("nonlin", c(0.25, 0.5)), sigma = 0, theta = Inf, alpha = c(0.25, 0.5)))
cells <- merge(data.frame(graph = c("ER2", "BA2")), set)
one <- function(rep, cell) {
  d <- main_data(cell$graph, rep, sigma = cell$sigma, theta = cell$theta, alpha = cell$alpha)
  Tg <- target_of(d, cell$theta, cell$alpha); n <- nrow(d$X)
  row <- function(meth, A, U, secs) data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A, U)), secs = secs)
  tm <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "secs"))
  r <- run_s3me(d$X); out <- row("S3ME", r$dag, 0 * r$dag, r$time); cand <- r$skel_bin > 0
  t0 <- Sys.time(); ord <- tryCatch(ease(dat = d$X, k = floor(n^0.4), both_tails = FALSE), error = function(e) NULL)
  if (!is.null(ord)) { A <- orient_by_order(cand, ord); out <- rbind(out, row("EASE_on_screen", A, 0 * A, tm(t0))) }
  t0 <- Sys.time(); g <- tryCatch(ges(new("GaussL0penObsScore", data = log(d$X))), error = function(e) NULL)
  if (!is.null(g)) { M <- as(g$essgraph, "matrix") > 0
    out <- rbind(out, row("GES", (M & !t(M)) * 1, (M & t(M)) * 1, tm(t0))) }
  t0 <- Sys.time(); A <- gkl(d$X); out <- rbind(out, row("GKL", A, 0 * A, tm(t0)))
  t0 <- Sys.time(); A <- tryCatch(qtree(d$X), error = function(e) NULL)
  if (!is.null(A)) out <- rbind(out, row("QTree", A, 0 * A, tm(t0)))
  sc <- scalings_threshold(d$X)
  for (nm in names(sc$dags)) out <- rbind(out, row(paste0("Scalings_", nm), sc$dags[[nm]], 0 * sc$dags[[nm]], sc$time))
  out
}
outfile <- file.path(root, "results/exp_revision_departures_main.csv"); res <- NULL
for (ci in seq_len(nrow(cells))) {
  rr <- mclapply(seq_len(reps), one, cell = cells[ci, , drop = FALSE], mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " failed: ", conditionMessage(attr(rr[[which(bad)[1]]], "condition")))
  res <- rbind(res, do.call(rbind, rr[!bad])); write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] departures cell %d/%d done", format(Sys.time(), "%H:%M"), ci, nrow(cells)))
}
