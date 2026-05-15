#!/usr/bin/env Rscript

# ==============================================================================
# Experiment 1: Main Simulation
#
# Claim: Extremal asymmetry provides identifiable causal direction even under
# confounding, exploited via a two-stage screening-refinement procedure.
#
# Methods:
#   S3ME_skeleton : Layer 1 — nodewise extremal LASSO skeleton (screening)
#   S3ME          : Layer 2 — greedy BIC orientation+pruning on S3ME skeleton
#   EASE          : Layer 2 — EASE orientation on S3ME skeleton (ablation)
#   FGES          : End-to-end baseline — standard Gaussian BIC, independent run
#
# Evaluation design:
#   Layer 1 (S3ME_skeleton): skeleton metrics only
#   Layer 2 (S3ME, EASE):
#     - orient_mask = NULL => directed metrics on TRUE skeleton edges only
#     - pruning analysis for S3ME (what did greedy delete?)
#   FGES (end-to-end):
#     - orient_mask = full TRUE matrix => combined skeleton+orientation penalty
#     - shows degradation of Gaussian methods on heavy-tailed extremal data
#
# NOTE on comparability:
#   S3ME and EASE share the same skeleton input; their Layer 2 metrics reflect
#   orientation quality conditional on that skeleton.
#   FGES runs independently; its metrics reflect full end-to-end performance.
#   Direct S3ME vs FGES comparison on DAG metrics is intentionally included to
#   demonstrate feasibility and performance advantage of the extremal approach.
#
# Settings:
#   n = 1000, p in {20, 50, 100, 200}, m in {1, 2}
#   BA graph, conf_s = 0.2p, n_reps = 50
# ==============================================================================


library(parallel)
library(rcausal)   # for FGES

set.seed(42)

source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")
source("R/ease_wrapper.R")
source("R/performance.R")

cat("=== Experiment 1: S3ME vs EASE vs FGES ===\n")
cat(sprintf("Cores: %d\n", detectCores()))

# ── Parameters ────────────────────────────────────────────────────────────────
n_exp     <- 1000
p_values  <- c(20, 50, 100, 200)
m_values  <- c(1, 2)
C_map     <- c("20" = 0.5, "50" = 1, "100" = 1.5, "200" = 2)
gamma_map <- c("20" = 10, "50" = 10, "100" = 10, "200" = 20)
conf_frac <- 0.2
n_reps    <- 50

skeleton_methods    <- "S3ME_skeleton"
layer2_methods      <- c("S3ME", "EASE")
endtoend_methods    <- "FGES"
all_methods         <- c(skeleton_methods, layer2_methods, endtoend_methods)

cat(sprintf("n = %d, p: %s, m: %s\n",
            n_exp,
            paste(p_values, collapse = ", "),
            paste(m_values, collapse = ", ")))
cat(sprintf("n_reps = %d\n", n_reps))
cat("Layer 1: S3ME_skeleton\n")
cat("Layer 2 (shared S3ME skeleton): S3ME, EASE\n")
cat("End-to-end (independent): FGES\n\n")

# ── FGES wrapper ──────────────────────────────────────────────────────────────
# Uses tetradrunner("fges") with sem-bic score (standard Gaussian BIC).
# Returns a p x p adjacency matrix parsed from edge strings.
# Undirected edges (---) are symmetrised; directed edges (-->) are as-is.
# FGES outputs a CPDAG so some edges may remain undirected.

.fges_edges_to_adj <- function(edges, node_names) {
  p   <- length(node_names)
  adj <- matrix(0L, p, p, dimnames = list(node_names, node_names))
  for (e in edges) {
    e <- trimws(e)
    if (grepl("-->", e)) {
      parts <- strsplit(e, "\\s*-->\\s*")[[1]]
      i <- which(node_names == trimws(parts[1]))
      j <- which(node_names == trimws(parts[2]))
      if (length(i) == 1L && length(j) == 1L) adj[i, j] <- 1L
    } else if (grepl("<--", e)) {
      parts <- strsplit(e, "\\s*<--\\s*")[[1]]
      i <- which(node_names == trimws(parts[1]))
      j <- which(node_names == trimws(parts[2]))
      if (length(i) == 1L && length(j) == 1L) adj[j, i] <- 1L
    } else if (grepl("---", e)) {
      # Undirected edge in CPDAG: symmetrise
      parts <- strsplit(e, "\\s*---\\s*")[[1]]
      i <- which(node_names == trimws(parts[1]))
      j <- which(node_names == trimws(parts[2]))
      if (length(i) == 1L && length(j) == 1L) {
        adj[i, j] <- 1L
        adj[j, i] <- 1L
      }
    }
  }
  adj
}

run_fges <- function(X, penalty_discount = 1.0) {
  tryCatch({
    t0  <- Sys.time()
    df  <- as.data.frame(X)
    fit <- tetradrunner(
      algoId              = "fges",
      df                  = df,
      scoreId             = "sem-bic",
      dataType            = "continuous",
      penaltydiscount     = penalty_discount,
      faithfulnessAssumed = TRUE,
      verbose             = FALSE
    )
    dag <- .fges_edges_to_adj(fit$edges, fit$nodes)
    list(dag  = dag,
         time = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }, error = function(e) {
    list(dag = NULL, time = NA, error = e$message)
  })
}

# ── NA result helper ─────────────────────────────────────────────────────────
na_result <- function(error = NA) list(
  runtime     = NA,
  skeleton    = list(precision = NA, recall = NA, F1 = NA, SHD = NA),
  directed    = list(precision = NA, recall = NA, F1 = NA,
                     orientation_accuracy = NA, SHD = NA),
  confounding = list(FP = NA, FP_frac = NA),
  pruning     = list(n_deleted = NA, true_del_frac = NA,
                     conf_del_frac = NA, pruning_precision = NA),
  error       = error
)

# ── Track A: S3ME + EASE (parallel-safe, no JVM) ─────────────────────────────
run_rep_s3me_ease <- function(rep_idx, p_val, C_val, gamma_val, m_val, conf_frac) {

  set.seed(1000 + rep_idx)

  data_obj <- generate_data(
    n = n_exp, p = p_val, graph = "BA", edges_per_step = m_val,
    conf_targets = round(conf_frac * p_val), seed = 1000 + rep_idx
  )
  X        <- data_obj$X
  true_adj <- data_obj$true_dag
  conf_adj <- data_obj$conf_adj

  q_conf     <- 1 - (n_exp^0.7) / n_exp
  tail_obj   <- preprocess_tail(X, q_conf = q_conf)
  k_exc      <- max(nrow(tail_obj$Z), 1)
  lambda_val <- C_val * sqrt(log(p_val) / k_exc)

  results_rep <- list()

  # Layer 1: S3ME skeleton
  skel_S3ME      <- NULL
  skel_time_S3ME <- NA
  tryCatch({
    t0          <- Sys.time()
    skel_result <- run_skeleton(tail_obj$Z, S = tail_obj$S,
                                deg_cap = 10, lambda = lambda_val)
    skel_S3ME      <- skel_result$skel_bin
    skel_time_S3ME <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  }, error = function(e) {
    warning(sprintf("Rep %d: S3ME skeleton failed - %s", rep_idx, e$message))
  })

  if (!is.null(skel_S3ME)) {
    skel_sym  <- (skel_S3ME | t(skel_S3ME)) * 1
    eval_skel <- evaluate_graph(true_adj, skel_sym, conf_adj, orient_mask = NULL)
    results_rep[["S3ME_skeleton"]] <- list(
      runtime     = skel_time_S3ME,
      skeleton    = eval_skel$skeleton,
      confounding = eval_skel$confounding,
      note        = "skeleton only"
    )
  } else {
    results_rep[["S3ME_skeleton"]] <- na_result("S3ME skeleton failed")
  }

  # Layer 2: S3ME greedy
  if (is.null(skel_S3ME)) {
    results_rep[["S3ME"]] <- na_result("S3ME skeleton unavailable")
    results_rep[["EASE"]] <- na_result("S3ME skeleton unavailable")
  } else {
    tryCatch({
      t0  <- Sys.time()
      res <- greedy_tail_dag(
        Z = tail_obj$Z, S = tail_obj$S, W = NULL,
        cand = (skel_S3ME == 1), score_type = "bic",
        gamma = gamma_val, indeg_cap = 10, verbose = FALSE
      )
      dag_s3me  <- res$adj * 1
      eval_s3me <- evaluate_graph(true_adj, dag_s3me, conf_adj,
                                  orient_mask = NULL, skel_input = skel_S3ME)
      results_rep[["S3ME"]] <- list(
        runtime     = as.numeric(difftime(Sys.time(), t0, units = "secs")),
        skeleton    = eval_s3me$skeleton,
        directed    = eval_s3me$directed,
        confounding = eval_s3me$confounding,
        pruning     = eval_s3me$pruning,
        summary     = eval_s3me$summary
      )
    }, error = function(e) {
      results_rep[["S3ME"]] <<- na_result(e$message)
    })

    # Layer 2: EASE
    tryCatch({
      t0       <- Sys.time()
      fit_ease <- run_ease(X, k = floor(n_exp^0.7), both_tails = TRUE,
                           skeleton = skel_S3ME)
      eval_ease <- evaluate_graph(true_adj, fit_ease$dag, conf_adj,
                                  orient_mask = NULL)
      results_rep[["EASE"]] <- list(
        runtime     = as.numeric(difftime(Sys.time(), t0, units = "secs")),
        skeleton    = eval_ease$skeleton,
        directed    = eval_ease$directed,
        confounding = eval_ease$confounding,
        pruning     = list(n_deleted=NA, true_del_frac=NA,
                           conf_del_frac=NA, pruning_precision=NA),
        summary     = eval_ease$summary
      )
    }, error = function(e) {
      results_rep[["EASE"]] <<- na_result(e$message)
    })
  }

  rm(X, data_obj, tail_obj)
  gc()
  results_rep
}

# ── Track B: FGES (serial, JVM-safe) ─────────────────────────────────────────
run_rep_fges <- function(rep_idx, p_val, m_val, conf_frac) {

  set.seed(1000 + rep_idx)

  data_obj <- generate_data(
    n = n_exp, p = p_val, graph = "BA", edges_per_step = m_val,
    conf_targets = round(conf_frac * p_val), seed = 1000 + rep_idx
  )
  X        <- data_obj$X
  true_adj <- data_obj$true_dag
  conf_adj <- data_obj$conf_adj

  orient_mask_full        <- matrix(TRUE, p_val, p_val)
  diag(orient_mask_full)  <- FALSE

  result_fges <- tryCatch({
    fit_fges <- run_fges(X, penalty_discount = 1.0)
    if (!is.null(fit_fges$dag)) {
      eval_fges <- evaluate_graph(true_adj, fit_fges$dag, conf_adj,
                                  orient_mask = orient_mask_full)
      list(
        runtime     = fit_fges$time,
        skeleton    = eval_fges$skeleton,
        directed    = eval_fges$directed,
        confounding = eval_fges$confounding,
        pruning     = list(n_deleted=NA, true_del_frac=NA,
                           conf_del_frac=NA, pruning_precision=NA),
        summary     = eval_fges$summary
      )
    } else {
      na_result(fit_fges$error)
    }
  }, error = function(e) na_result(e$message))

  rm(X, data_obj)
  gc()
  list(FGES = result_fges)
}

# ── Helper: safe scalar extractor ────────────────────────────────────────────
get_scalar <- function(x, ...) {
  v <- x
  for (key in list(...)) v <- v[[key]]
  if (is.null(v) || length(v) == 0) NA_real_ else v
}

# ── Per-block summary printer ─────────────────────────────────────────────────
summarise_p <- function(results_p, p_val, m_val, C_val, gamma_val) {
  cat(sprintf("\n--- p=%d, m=%d, C=%.1f, gamma=%d ---\n",
              p_val, m_val, C_val, gamma_val))

  cat("  [Layer 1: Skeleton]\n")
  for (method in skeleton_methods) {
    prec <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "precision"))
    rec  <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "recall"))
    f1   <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "F1"))
    shd  <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "SHD"))
    cfp  <- sapply(results_p, function(x) get_scalar(x, method, "confounding", "FP_frac"))
    cfr  <- ifelse(is.na(cfp), NA, 1 - cfp)
    cat(sprintf(
      "  %s: P=%.3f (%.3f), R=%.3f (%.3f), F1=%.3f (%.3f), SHD=%.1f (%.1f), CFR=%.3f\n",
      method,
      mean(prec, na.rm=TRUE), sd(prec, na.rm=TRUE),
      mean(rec,  na.rm=TRUE), sd(rec,  na.rm=TRUE),
      mean(f1,   na.rm=TRUE), sd(f1,   na.rm=TRUE),
      mean(shd,  na.rm=TRUE), sd(shd,  na.rm=TRUE),
      mean(cfr,  na.rm=TRUE)
    ))
  }

  cat("  [Layer 2: Orientation (shared S3ME skeleton)]\n")
  for (method in layer2_methods) {
    oa   <- sapply(results_p, function(x) get_scalar(x, method, "directed", "orientation_accuracy"))
    f1   <- sapply(results_p, function(x) get_scalar(x, method, "directed", "F1"))
    shd  <- sapply(results_p, function(x) get_scalar(x, method, "directed", "SHD"))
    cfp  <- sapply(results_p, function(x) get_scalar(x, method, "confounding", "FP_frac"))
    cfr  <- ifelse(is.na(cfp), NA, 1 - cfp)

    pruning_str <- ""
    if (method == "S3ME") {
      n_del  <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "n_deleted"))
      pp     <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "pruning_precision"))
      t_frac <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "true_del_frac"))
      c_frac <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "conf_del_frac"))
      pruning_str <- sprintf(
        ", Del=%.1f, PrunPrec=%.3f, TrueDel%%=%.3f, ConfDel%%=%.3f",
        mean(n_del,  na.rm=TRUE),
        mean(pp,     na.rm=TRUE),
        mean(t_frac, na.rm=TRUE),
        mean(c_frac, na.rm=TRUE)
      )
    }

    cat(sprintf(
      "  %s: OrientAcc=%.3f (%.3f), F1=%.3f (%.3f), SHD=%.1f (%.1f), CFR=%.3f%s\n",
      method,
      mean(oa,  na.rm=TRUE), sd(oa,  na.rm=TRUE),
      mean(f1,  na.rm=TRUE), sd(f1,  na.rm=TRUE),
      mean(shd, na.rm=TRUE), sd(shd, na.rm=TRUE),
      mean(cfr, na.rm=TRUE),
      pruning_str
    ))
  }

  cat("  [End-to-end: FGES (Gaussian BIC, independent run)]\n")
  for (method in endtoend_methods) {
    prec <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "precision"))
    rec  <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "recall"))
    f1s  <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "F1"))
    shd  <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "SHD"))
    rt   <- sapply(results_p, function(x) get_scalar(x, method, "runtime"))
    n_err <- sum(sapply(results_p, function(x) !is.null(x[[method]]$error)))
    cat(sprintf(
      "  %s: P=%.3f (%.3f), R=%.3f (%.3f), F1=%.3f (%.3f), SHD=%.1f (%.1f), Runtime=%.2f, Errors=%d/%d\n",
      method,
      mean(prec, na.rm=TRUE), sd(prec, na.rm=TRUE),
      mean(rec,  na.rm=TRUE), sd(rec,  na.rm=TRUE),
      mean(f1s,  na.rm=TRUE), sd(f1s,  na.rm=TRUE),
      mean(shd,  na.rm=TRUE), sd(shd,  na.rm=TRUE),
      mean(rt,   na.rm=TRUE),
      n_err, length(results_p)
    ))
  }
}

# ── Main loop (dual-track) ────────────────────────────────────────────────────
# Track A: S3ME + EASE run in parallel (mclapply, no JVM)
# Track B: FGES runs serially (lapply, JVM-safe)
# Results merged per rep before storage.
results    <- list()
start_time <- Sys.time()

for (p_val in p_values) {
  for (m_val in m_values) {
    C_val     <- C_map[as.character(p_val)]
    gamma_val <- gamma_map[as.character(p_val)]
    key       <- sprintf("p%d_m%d_C%.1f_gamma%d", p_val, m_val, C_val, gamma_val)

    cat(sprintf("\n%s\n", paste(rep("=", 60), collapse = "")))
    cat(sprintf("p=%d, edges_per_step=%d, C=%.1f, gamma=%d, conf_targets=%d — %d reps\n",
                p_val, m_val, C_val, gamma_val,
                round(conf_frac * p_val), n_reps))

    # Track A: parallel
    cat("  Running S3ME + EASE in parallel...\n")
    results_s3me_ease <- mclapply(
      1:n_reps,
      function(rep_idx) run_rep_s3me_ease(rep_idx, p_val, C_val, gamma_val,
                                          m_val, conf_frac),
      mc.cores       = 14,
      mc.preschedule = TRUE
    )

    # Track B: serial (JVM-safe)
    cat("  Running FGES serially...\n")
    results_fges <- lapply(
      1:n_reps,
      function(rep_idx) {
        if (rep_idx %% 10 == 0)
          cat(sprintf("    FGES rep %d/%d\n", rep_idx, n_reps))
        run_rep_fges(rep_idx, p_val, m_val, conf_frac)
      }
    )

    # Merge: each rep gets S3ME/EASE results + FGES result
    results_p <- lapply(1:n_reps, function(i)
      c(results_s3me_ease[[i]], results_fges[[i]])
    )

    results[[key]] <- results_p
    summarise_p(results_p, p_val, m_val, C_val, gamma_val)
    gc()
  }
}

# Save
saveRDS(results, "simulation/output/experiment1_main.rds")
cat("\n\nResults saved to output/experiment1_main.rds\n")

# ── Final summary table ───────────────────────────────────────────────────────
cat("\n", paste(rep("=", 80), collapse=""), "\n")
cat("FINAL SUMMARY TABLE\n")
cat(paste(rep("=", 80), collapse=""), "\n\n")

for (p_val in p_values) {
  for (m_val in m_values) {
    C_val     <- C_map[as.character(p_val)]
    gamma_val <- gamma_map[as.character(p_val)]
    key       <- sprintf("p%d_m%d_C%.1f_gamma%d", p_val, m_val, C_val, gamma_val)
    cat(sprintf("\np=%d, edges_per_step=%d:\n", p_val, m_val))

    # Skeleton
    cat("  [Skeleton]\n")
    method <- "S3ME_skeleton"
    prec <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "precision"))
    rec  <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "recall"))
    f1   <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "F1"))
    shd  <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "SHD"))
    cat(sprintf("  %-20s P=%.3f(%.3f) R=%.3f(%.3f) F1=%.3f(%.3f) SHD=%.1f(%.1f)\n",
                method,
                mean(prec,na.rm=T), sd(prec,na.rm=T),
                mean(rec, na.rm=T), sd(rec, na.rm=T),
                mean(f1,  na.rm=T), sd(f1,  na.rm=T),
                mean(shd, na.rm=T), sd(shd, na.rm=T)))

    # Layer 2
    cat("  [Orientation — shared skeleton]\n")
    for (method in layer2_methods) {
      oa  <- sapply(results[[key]], function(x) get_scalar(x, method, "directed", "orientation_accuracy"))
      f1  <- sapply(results[[key]], function(x) get_scalar(x, method, "directed", "F1"))
      shd <- sapply(results[[key]], function(x) get_scalar(x, method, "directed", "SHD"))
      cfp <- sapply(results[[key]], function(x) get_scalar(x, method, "confounding", "FP_frac"))
      cfr <- ifelse(is.na(cfp), NA, 1 - cfp)
      pp  <- sapply(results[[key]], function(x) get_scalar(x, method, "pruning", "pruning_precision"))
      cat(sprintf("  %-20s OA=%.3f(%.3f) F1=%.3f(%.3f) SHD=%.1f(%.1f) CFR=%.3f PrunPrec=%.3f\n",
                  method,
                  mean(oa,  na.rm=T), sd(oa,  na.rm=T),
                  mean(f1,  na.rm=T), sd(f1,  na.rm=T),
                  mean(shd, na.rm=T), sd(shd, na.rm=T),
                  mean(cfr, na.rm=T),
                  mean(pp,  na.rm=T)))
    }

    # FGES
    cat("  [End-to-end — FGES]\n")
    method <- "FGES"
    prec <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "precision"))
    rec  <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "recall"))
    f1   <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "F1"))
    shd  <- sapply(results[[key]], function(x) get_scalar(x, method, "skeleton", "SHD"))
    rt   <- sapply(results[[key]], function(x) get_scalar(x, method, "runtime"))
    n_err <- sum(sapply(results[[key]], function(x) !is.null(x[[method]]$error)))
    cat(sprintf("  %-20s P=%.3f(%.3f) R=%.3f(%.3f) F1=%.3f(%.3f) SHD=%.1f(%.1f) RT=%.1fs Err=%d/%d\n",
                method,
                mean(prec,na.rm=T), sd(prec,na.rm=T),
                mean(rec, na.rm=T), sd(rec, na.rm=T),
                mean(f1,  na.rm=T), sd(f1,  na.rm=T),
                mean(shd, na.rm=T), sd(shd, na.rm=T),
                mean(rt,  na.rm=T),
                n_err, length(results[[key]])))
  }
}

cat(sprintf("\nTotal time: %.2f min\n",
            as.numeric(difftime(Sys.time(), start_time, units="mins"))))
cat("Done.\n")
