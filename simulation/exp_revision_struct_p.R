#!/usr/bin/env Rscript
# ==============================================================================
# Table 1 extension: SBM and BA1-out at p in {50, 200} (p = 100 is in exp_revision_struct.R), n = 1000, sigma = 0.2:
#   near-tree : BA(1) tree plus round(f * p) random edges along the order, f in {0, 0.05, 0.10, 0.20}
#   SBM       : 5 communities of 20 nodes, within-community edges 10x as likely, 2 edges per node on average
#   BA1-out   : BA(1) with reversed edges (hubs have many children; out-tree)
# Methods: S3ME (run_s3me), GES, EASE (orders the S3ME candidate set), GKL, QTree.
# Target: minimal max-linear DAG. Usage: Rscript exp_revision_struct.R <reps> <cores>
# ==============================================================================
suppressPackageStartupMessages({ library(parallel); library(igraph); library(pcalg); library(causalXtreme) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/s3me.R"))
source(file.path(root, "R/eval_revision.R")); source(file.path(root, "R/baselines.R"))
args <- commandArgs(TRUE)
reps  <- if (length(args) >= 1) as.integer(args[1]) else 50
cores <- if (length(args) >= 2) as.integer(args[2]) else 4

cells <- expand.grid(structure = c("SBM", "BA1-out"), p = c(50, 200), stringsAsFactors = FALSE)
cells$graph <- ifelse(cells$structure == "SBM", "SBM", "BA"); cells$m <- ifelse(cells$structure == "SBM", 2, 1)
cells$hub <- ifelse(cells$structure == "SBM", "in", "out"); cells$extra <- 0
cells$sigma <- 0.2; cells$n <- 1000

one <- function(rep, cell) {
  seed <- 130000 + 1000 * match(paste(cell$structure, cell$p), paste(cells$structure, cells$p)) + rep
  d <- generate_data(n = cell$n, p = cell$p, graph = cell$graph, edges_per_step = cell$m, conf_targets = 0,
                     noise_sd = cell$sigma, extra_frac = cell$extra, hub_direction = cell$hub, seed = seed)
  Tg <- minimal_dag(d$W)
  graphs <- list()
  row <- function(meth, A, U, secs) {
    graphs[[meth]] <<- list(A = A * 1, U = U * 1)
    data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A, U)), secs = secs)
  }
  r <- run_s3me(d$X)
  out <- row("S3ME", r$dag, 0 * r$dag, r$time)
  t0 <- Sys.time()
  ord <- tryCatch(ease(dat = d$X, k = floor(cell$n^0.4), both_tails = FALSE), error = function(e) NULL)
  if (!is.null(ord))
    out <- rbind(out, row("EASE", orient_by_order(r$skel_bin > 0, ord), 0 * r$dag,
                          as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  t0 <- Sys.time()
  g <- tryCatch(ges(new("GaussL0penObsScore", data = log(d$X))), error = function(e) NULL)
  if (!is.null(g)) {
    M <- as(g$essgraph, "matrix") > 0
    out <- rbind(out, row("GES", (M & !t(M)) * 1, (M & t(M)) * 1, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  t0 <- Sys.time()
  out <- rbind(out, row("GKL", gkl(d$X), 0 * r$dag, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  t0 <- Sys.time()
  Aq <- tryCatch(qtree(d$X), error = function(e) NULL)
  if (!is.null(Aq)) out <- rbind(out, row("QTree", Aq, 0 * r$dag, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  gdir <- file.path(root, "results", "graphs", "struct_p"); dir.create(gdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(cell = cell, rep = rep, target = Tg * 1, graphs = graphs),
          file.path(gdir, sprintf("%s_p%d_rep%02d.rds", cell$structure, cell$p, rep)))
  out
}

outfile <- file.path(root, "results", "exp_revision_struct_p.csv"); res <- NULL
for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, ]
  rr <- mclapply(seq_len(reps), one, cell = cell, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " replicates failed: ", conditionMessage(attr(rr[[which(bad)[1]]], "condition")))
  res <- rbind(res, do.call(rbind, rr[!bad])); write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] struct cell %d/%d done (%s p=%d)", format(Sys.time(), "%H:%M"), ci, nrow(cells), cell$structure, cell$p))
}
writeLines(capture.output(sessionInfo()), file.path(root, "results", "exp_revision_struct_p_sessionInfo.txt"))
