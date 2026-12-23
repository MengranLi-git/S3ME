#!/usr/bin/env Rscript
# Table S7 and the Section D.5 diagnostics (2026-11-12), on the exact-model p = 50 data of the main
# design with n in {1000, ..., 20000} (same seeds; the n = 1000 cells coincide with the exact-model cells).
# Per replicate: S3ME metrics with transitive / non-transitive recall and extra edges; for ER(2) and
# n in {1000, 5000, 20000}, the classification of missed transitive and extra edges and a sweep of the
# constant c in tau_n = c / (1 + log u_n)^2.
suppressPackageStartupMessages({ library(parallel); library(igraph) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
for (f in c("R/generators.R", "R/s3me.R", "R/eval_revision.R", "simulation/common_exact_data.R")) source(file.path(root, f))
args <- commandArgs(TRUE); reps <- as.integer(args[1]); cores <- as.integer(args[2])
cells <- expand.grid(graph = c("ER2", "BA1"), n = c(1000, 2000, 5000, 10000, 20000), stringsAsFactors = FALSE)
cs <- c(0.5, 1, 1.5, 2, 3)
if (length(args) >= 3) cells <- cells[as.integer(strsplit(args[3], ",")[[1]]), , drop = FALSE]   # optional cell subset
transitive <- function(Tg) { R <- .closure(Tg > 0); TR <- Tg * 0
  for (j in which(colSums(Tg) > 1)) for (i in which(Tg[, j] > 0))
    if (any(R[i, setdiff(which(Tg[, j] > 0), i)])) TR[i, j] <- 1
  TR }
one <- function(rep, cell) {
  d <- main_data(cell$graph, rep, n = cell$n); Tg <- target_of(d); TR <- transitive(Tg)
  tt <- tail_transform(d$X); Zc <- tt$Zc; K <- nrow(Zc); p <- ncol(Zc)
  sc <- smooth_screen_fast(Zc); cand <- sc$cand
  base <- function(cc) {
    t0 <- Sys.time(); A <- greedy_path_dag_fast(Zc, cand, cc / (1 + log(tt$u))^2)$adj
    m <- metrics(Tg, A)
    list(A = A, df = data.frame(cell, rep = rep, c = cc, tau = cc / (1 + log(tt$u))^2, K = K, t(m),
         rec_nontrans = sum(A & Tg & !TR) / sum(Tg & !TR), n_trans = sum(TR),
         rec_trans = if (sum(TR)) sum(A & TR) / sum(TR) else NA,
         extra_edges = sum(A > 0 & Tg == 0 & t(Tg) == 0),
         secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  b <- base(0.5); out <- b$df; edges <- NULL
  if (cell$graph == "ER2" && cell$n %in% c(1000, 5000, 20000)) {
    for (cc in cs[-1]) out <- rbind(out, base(cc)$df)
    A <- b$A; Wg <- d$W > 0; Anc <- .closure(Wg); RA <- .closure(A)
    rows <- .node_rows(Zc, cand); n_r <- lengths(rows)
    f <- function(j, pa) node_score(Zc, j, pa, rows[[j]], 0, 0.05)
    for (e in which(TR > 0 & A == 0, arr.ind = TRUE) |> split(seq_len(sum(TR > 0 & A == 0)))) {
      i <- e[1]; j <- e[2]; pa <- which(A[, j] > 0)
      edges <- rbind(edges, data.frame(kind = "missed_trans", i, j, in_cand = cand[i, j], cycle = RA[j, i],
        gain = if (cand[i, j]) 2 * (f(j, pa) - f(j, c(pa, i))) / n_r[j] else NA))
    }
    for (e in which(A > 0 & Tg == 0 & t(Tg) == 0, arr.ind = TRUE) |> split(seq_len(sum(A > 0 & Tg == 0 & t(Tg) == 0)))) {
      i <- e[1]; j <- e[2]; pa <- which(A[, j] > 0)
      type <- if (Wg[i, j]) "dominated_gen_edge" else if (Anc[i, j]) "true_ancestor" else if (Anc[j, i]) "true_descendant" else "unrelated"
      edges <- rbind(edges, data.frame(kind = paste0("extra_", type), i, j, in_cand = TRUE, cycle = FALSE,
        gain = 2 * (f(j, setdiff(pa, i)) - f(j, pa)) / n_r[j]))
    }
    if (!is.null(edges)) edges <- data.frame(cell, rep = rep, pen_rate = (log(K) + 20 * log(p)) / K,
                                             tau = 0.5 / (1 + log(tt$u))^2, edges)
  }
  list(out = out, edges = edges)
}
R1 <- R2 <- NULL
for (ci in seq_len(nrow(cells))) {
  rr <- mclapply(seq_len(reps), one, cell = cells[ci, , drop = FALSE], mc.cores = cores, mc.preschedule = FALSE)
  ok <- vapply(rr, function(x) is.list(x) && !inherits(x, "try-error"), TRUE)
  if (any(!ok)) message("cell ", ci, ": ", sum(!ok), " failed")
  R1 <- rbind(R1, do.call(rbind, lapply(rr[ok], `[[`, "out"))); R2 <- rbind(R2, do.call(rbind, lapply(rr[ok], `[[`, "edges")))
  write.csv(R1, file.path(root, "results/exp_revision_ncurve_main.csv"), row.names = FALSE)
  if (!is.null(R2)) write.csv(R2, file.path(root, "results/exp_revision_ncurve_main_edges.csv"), row.names = FALSE)
  message(sprintf("[%s] ncurve cell %d/%d done", format(Sys.time(), "%H:%M"), ci, nrow(cells)))
}
