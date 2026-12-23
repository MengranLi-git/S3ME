#!/usr/bin/env Rscript
# ==============================================================================
# Additional experiments of the revised manuscript.
#
#   scale    : p in {500, 1000}, ER(2) and BA(1), sigma = 0.2, n = 1000; S3ME and GES; running time
#   ncurve   : exact recovery as n grows; p = 50, ER(2) and BA(1), sigma = 0,
#              n in {1000, 2000, 5000, 10000, 20000}; recall of transitive edges, extra edges
#   ablation : superseded on 2026-11-13 by exp_revision_ablation_main.R (data of Table 1); kept for the record.
#   scoregap : (data of Table 1) greedy versus the target graph under the same objective; p in {50, 100, 200}, ER(2) and BA(1)
#   assume   : (data of Table S4, sigma = 0) how often the conditions of Assumptions 3 and 4 hold on the screened candidate sets
#   exact8   : exhaustive search over all DAGs in the candidate class versus greedy, p = 8, BA(1)
# Usage: Rscript exp_revision_extra.R <set> <reps> <cores>
# ==============================================================================

suppressPackageStartupMessages({ library(parallel); library(igraph); library(pcalg); library(causalXtreme) })
root <- "/home/ubuntu/.openclaw/projects/S3ME"
source(file.path(root, "R/generators.R")); source(file.path(root, "R/s3me.R"))
source(file.path(root, "R/eval_revision.R")); source(file.path(root, "simulation/common_exact_data.R"))

args  <- commandArgs(TRUE)
set   <- args[1]
reps  <- if (length(args) >= 2) as.integer(args[2]) else 20
cores <- if (length(args) >= 3) as.integer(args[3]) else 4
G2 <- c("ER2", "BA1")

cells <- switch(set,
  scale    = expand.grid(graph = G2, p = 500, stringsAsFactors = FALSE),
  ncurve   = expand.grid(graph = G2, n = c(1000, 2000, 5000, 10000, 20000), stringsAsFactors = FALSE),
  ablation = expand.grid(graph = G2, n = c(1000, 5000), stringsAsFactors = FALSE),
  scoregap = expand.grid(graph = G2, p = c(50, 100, 200), stringsAsFactors = FALSE),
  assume   = expand.grid(graph = c("ER1", "ER2", "BA1", "BA2"), p = c(50, 100), stringsAsFactors = FALSE),
  exact8   = expand.grid(graph = "BA1", n = c(1000, 5000), stringsAsFactors = FALSE))

gen <- function(cell, rep, sigma) {
  # scoregap and assume use the data of Table 1 / Table S4 (2026-11-13); the other sets keep their own seeds
  if (set %in% c("scoregap", "assume")) return(main_data(cell$graph, rep, n = 1000, sigma = sigma, p = cell$p))
  m <- as.integer(substr(cell$graph, 3, 3)); gr <- substr(cell$graph, 1, 2)
  p <- if (!is.null(cell$p)) cell$p else if (set == "exact8") 8 else 50
  n <- if (!is.null(cell$n)) cell$n else 1000
  seed <- 90000 + 10000 * match(set, c("scale", "ncurve", "ablation", "scoregap", "assume", "exact8")) +
          1000 * match(cell$graph, c("ER1", "ER2", "BA1", "BA2")) + rep
  generate_data(n = n, p = p, graph = gr, edges_per_step = m, conf_targets = 0, noise_sd = sigma, seed = seed)
}
tau_of <- function(tt) 0.5 / (1 + log(tt$u))^2
transitive <- function(Tg) {                       # edges i -> j with i an ancestor of another parent of j
  R <- .closure(Tg > 0); TR <- Tg * 0
  for (j in which(colSums(Tg) > 1)) for (i in which(Tg[, j] > 0))
    if (any(R[i, setdiff(which(Tg[, j] > 0), i)])) TR[i, j] <- 1
  TR
}
row <- function(cell, rep, meth, Tg, A, U = 0 * A, secs = NA, extra = list()) {
  df <- data.frame(cell, rep = rep, method = meth, t(metrics(Tg, A, U)), secs = secs)
  for (nm in names(extra)) df[[nm]] <- extra[[nm]]
  df
}

# ---- assumption check helpers ------------------------------------------------
maxpath_B <- function(W) { p <- nrow(W); G <- (W > 0)
  ord <- as.integer(topo_sort(graph_from_adjacency_matrix(G * 1), mode = "out")); B <- diag(p)
  for (j in ord) for (i in which(G[, j])) B[, j] <- pmax(B[, j], B[, i] * W[i, j]); B }
assume_check <- function(W, cand, q = 0.05) {
  B <- maxpath_B(W); p <- nrow(W); sig <- colSums(B); Am <- sweep(B, 2, sig, "/")
  anc <- B > 0; diag(anc) <- FALSE
  a3a <- a3b <- a4a <- c(); node_ok <- c()
  for (j in seq_len(p)) {
    Nj <- which(cand[j, ]); if (!length(Nj)) next
    om <- apply(Am[, c(Nj, j), drop = FALSE], 1, max); w <- om / sum(om)
    An_j <- c(which(anc[, j]), j); sink <- all(anc[Nj, j]); ok <- TRUE
    for (m in Nj) {
      if (!anc[m, j]) { v <- sum(w[setdiff(c(which(anc[, m]), m), An_j)]) > q; a3a <- c(a3a, v); ok <- ok && v }
      else { K <- which(B[, m] > 0 & abs(B[, j] - B[, m] * B[m, j]) < 1e-12); v <- sum(w[K]) > q
             a4a <- c(a4a, v); if (sink) { a3b <- c(a3b, v); ok <- ok && v } }
    }
    node_ok <- c(node_ok, ok)
  }
  list(A3a = mean(a3a), A3b = if (length(a3b)) mean(a3b) else NA, A4a = mean(a4a), nodes_A3 = mean(node_ok))
}

# ---- exhaustive search for p = 8 -----------------------------------------------
exact_search <- function(Zc, cand, tau, gamma = 10, q0 = 0.05) {
  p <- ncol(Zc); K <- nrow(Zc); ed <- which(cand & upper.tri(cand), arr.ind = TRUE); E <- nrow(ed)
  rows <- .node_rows(Zc, cand); n_r <- lengths(rows)
  pen <- 0.5 * (log(K) + 2 * gamma * log(p)) * n_r / K; xp <- pmax(0, 0.5 * tau * n_r - pen)
  cache <- new.env(hash = TRUE)
  nsc <- function(j, pa) { key <- paste(j, paste(pa, collapse = ",")); v <- cache[[key]]
    if (is.null(v)) { v <- node_score(Zc, j, pa, rows[[j]], pen[j], q0); assign(key, v, envir = cache) }; v }
  best <- Inf; bestA <- NULL
  codes <- as.matrix(expand.grid(rep(list(0:2), E)))          # 0 absent, 1 i -> j, 2 j -> i
  for (r in seq_len(nrow(codes))) {
    A <- matrix(0, p, p)
    for (e in seq_len(E)) if (codes[r, e] == 1) A[ed[e, 1], ed[e, 2]] <- 1 else if (codes[r, e] == 2) A[ed[e, 2], ed[e, 1]] <- 1
    if (!is_dag(graph_from_adjacency_matrix(A))) next
    Rc <- .closure(A); SC <- (A > 0) & ((A %*% Rc) > 0)
    s <- sum(vapply(seq_len(p), function(j) nsc(j, which(A[, j] > 0)), 0)) + sum(xp[col(SC)[SC]])
    if (s < best) { best <- s; bestA <- A }
  }
  list(adj = bestA, score = best, n_graphs = nrow(codes))
}

one <- function(rep, cell) {
  if (set == "scale") {
    d <- gen(cell, rep, 0.2); Tg <- minimal_dag(d$W)
    r <- run_s3me(d$X)
    t0 <- Sys.time(); g <- tryCatch(ges(new("GaussL0penObsScore", data = log(d$X))), error = function(e) NULL)
    tg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    out <- row(cell, rep, "S3ME", Tg, r$dag, secs = r$time)
    if (!is.null(g)) { M <- as(g$essgraph, "matrix") > 0
      out <- rbind(out, row(cell, rep, "GES", Tg, (M & !t(M)) * 1, (M & t(M)) * 1, tg)) }
    return(out)
  }
  if (set == "ncurve") {
    d <- gen(cell, rep, 0); Tg <- minimal_dag(d$W); TR <- transitive(Tg)
    r <- run_s3me(d$X); A <- r$dag
    return(row(cell, rep, "S3ME", Tg, A, secs = r$time,
               extra = list(n_trans = sum(TR), rec_trans = if (sum(TR)) sum(A & TR) / sum(TR) else NA,
                    extra_edges = sum(A > 0 & Tg == 0 & t(Tg) == 0), tau = r$settings$tau)))
  }
  if (set == "ablation") {
    sig <- if (cell$n == 1000) 0.2 else 0
    d <- gen(cell, rep, sig); Tg <- minimal_dag(d$W)
    tt <- tail_transform(d$X); Zc <- tt$Zc; tau <- tau_of(tt)
    sc <- smooth_screen(Zc); out <- NULL
    if (cell$n == 1000) {
      t0 <- Sys.time(); A <- greedy_path_dag(Zc, sc$cand, tau)$adj
      out <- rbind(out, row(cell, rep, "full", Tg, A, secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))))
      A <- greedy_path_dag(Zc, sc$cand, tau, event = "global")$adj
      out <- rbind(out, row(cell, rep, "global_event", Tg, A))
      source(file.path(root, "R/skeleton.R"), local = TRUE)
      sk <- run_skeleton(Zc, NULL, deg_cap = 10)$skel_bin > 0; diag(sk) <- FALSE; sk <- sk | t(sk)
      A <- greedy_path_dag(Zc, sk, tau)$adj
      out <- rbind(out, row(cell, rep, "lasso_screen", Tg, A))
      ord <- tryCatch(ease(dat = d$X, k = floor(cell$n^0.4), both_tails = FALSE), error = function(e) NULL)
      if (!is.null(ord)) out <- rbind(out, row(cell, rep, "ease_order", Tg, orient_by_order(sc$cand, ord)))
    } else {
      A <- greedy_path_dag(Zc, sc$cand, tau)$adj; out <- rbind(out, row(cell, rep, "full", Tg, A))
      A <- greedy_path_dag(Zc, sc$cand, 0)$adj;   out <- rbind(out, row(cell, rep, "no_path_penalty", Tg, A))
    }
    return(out)
  }
  if (set == "scoregap") {
    d <- gen(cell, rep, 0.2); Tg <- minimal_dag(d$W)
    tt <- tail_transform(d$X); Zc <- tt$Zc; tau <- tau_of(tt); sc <- smooth_screen_fast(Zc)
    g <- greedy_path_dag_fast(Zc, sc$cand, tau)                # same implementation as run_s3me()
    Tc <- Tg * sc$cand                                     # target restricted to the candidate class
    st <- score_graph(Zc, sc$cand, Tc, tau)
    return(row(cell, rep, "S3ME", Tg, g$adj, extra = list(score_greedy = g$score, score_target = st,
               greedy_le_target = g$score <= st + 1e-8, target_in_class = mean(Tg[Tg > 0] == Tc[Tg > 0]))))
  }
  if (set == "assume") {
    d <- gen(cell, rep, 0); tt <- tail_transform(d$X); sc <- smooth_screen_fast(tt$Zc)
    a <- assume_check(d$W, sc$cand)
    return(data.frame(cell, rep = rep, a))
  }
  if (set == "exact8") {
    d <- gen(cell, rep, 0); Tg <- minimal_dag(d$W)
    tt <- tail_transform(d$X); Zc <- tt$Zc; tau <- tau_of(tt); sc <- smooth_screen(Zc)
    if (sum(sc$cand) / 2 > 11) return(NULL)                 # keep the enumeration below 3^11 graphs
    g <- greedy_path_dag(Zc, sc$cand, tau); ex <- exact_search(Zc, sc$cand, tau)
    return(row(cell, rep, "S3ME", Tg, g$adj, extra = list(cand_edges = sum(sc$cand) / 2,
               score_greedy = g$score, score_exact = ex$score, greedy_optimal = abs(g$score - ex$score) < 1e-8,
               same_graph = identical(g$adj * 1, ex$adj * 1))))
  }
}

dir.create(file.path(root, "results"), showWarnings = FALSE)
outfile <- file.path(root, "results", sprintf("exp_revision_%s.csv", set)); res <- NULL
for (ci in seq_len(nrow(cells))) {
  cell <- cells[ci, , drop = FALSE]
  rr <- mclapply(seq_len(reps), one, cell = cell, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(rr, function(x) !is.null(x) && !is.data.frame(x), TRUE)
  if (any(bad)) message("cell ", ci, ": ", sum(bad), " replicates failed: ", conditionMessage(attr(rr[[which(bad)[1]]], "condition")))
  res <- rbind(res, do.call(rbind, rr[vapply(rr, is.data.frame, TRUE)]))
  write.csv(res, outfile, row.names = FALSE)
  message(sprintf("[%s] %s cell %d/%d done", format(Sys.time(), "%H:%M"), set, ci, nrow(cells)))
}
writeLines(capture.output(sessionInfo()), file.path(root, "results", sprintf("exp_revision_%s_sessionInfo.txt", set)))
