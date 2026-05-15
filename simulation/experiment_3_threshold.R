#!/usr/bin/env Rscript

# ==============================================================================
# Experiment 3: Threshold Sensitivity Analysis
#
# Goal: Assess how sensitive S3ME performance is to the choice of exceedance
# threshold, parameterised as q_conf = 1 - n^{-beta} for varying beta.
#
# Settings: n=1000, p=50, m=1, conf_s=0.2p=10, q=1 latent confounder
# Threshold: beta in {0.1, 0.2, 0.3, 0.4, 0.5}
#   beta=0.3 is the default used in Experiments 1 and 2
# Methods:  S3ME_skeleton (skeleton only), S3ME (full two-stage)
# Metrics:  Precision, Recall, F1, SHD (skeleton and DAG levels)
# Reps:     50 Monte Carlo replicates
# ==============================================================================


library(parallel)

set.seed(42)

source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")
source("R/performance.R")

cat("=== Experiment 3: Threshold Sensitivity ===\n\n")

# ── Parameters ────────────────────────────────────────────────────────────────
n_val       <- 1000
p_val       <- 50
m_val       <- 1
conf_frac   <- 0.2          # conf_s = 0.2 * p = 10
n_latent_val  <- 1            # number of latent confounders
C_val       <- 1.0          # lambda scaling (matches Exp 1 at p=50)
gamma_val   <- 10
n_reps      <- 50

beta_values <- c(0.5, 0.6, 0.7, 0.8, 0.9)

conf_targets_val <- round(conf_frac * p_val)

cat(sprintf("n=%d, p=%d, edges_per_step=%d, conf_targets=%d, n_latent=%d\n",
            n_val, p_val, m_val, conf_targets_val, n_latent_val))
cat(sprintf("C=%.1f, gamma=%d, n_reps=%d\n", C_val, gamma_val, n_reps))
cat(sprintf("beta values: %s\n", paste(beta_values, collapse=", ")))
cat(sprintf("=> q_conf: %s\n\n",
            paste(sprintf("%.4f", 1 - n_val^beta_values / n_val), collapse=", ")))

# ── NA result helper ──────────────────────────────────────────────────────────
na_result <- function(error = NA) list(
  runtime     = NA,
  skeleton    = list(precision=NA, recall=NA, F1=NA, SHD=NA),
  directed    = list(precision=NA, recall=NA, F1=NA,
                     orientation_accuracy=NA, SHD=NA),
  confounding = list(FP=NA, FP_frac=NA),
  k_exc       = NA,
  error       = error
)

# ── Single replication ────────────────────────────────────────────────────────
run_single_rep <- function(rep_idx, beta_val) {

  set.seed(100 + rep_idx)

  data_obj <- generate_data(
    n      = n_val,
    p      = p_val,
    graph  = "BA",
    edges_per_step = m_val,
    n_latent       = n_latent_val,
    conf_targets   = conf_targets_val,
    seed   = 100 + rep_idx
  )
  X        <- data_obj$X
  true_adj <- data_obj$true_dag
  conf_adj <- data_obj$conf_adj

  q_conf     <- 1 - n_val^beta_val / n_val
  tail_obj   <- preprocess_tail(X, q_conf=q_conf, P=data_obj$U)
  k_exc      <- max(nrow(tail_obj$Z), 1)
  lambda_val <- C_val * sqrt(log(p_val) / k_exc)

  results_rep <- list(k_exc=k_exc)

  # ── S3ME skeleton ─────────────────────────────────────────────────────────
  skel_S3ME <- NULL
  tryCatch({
    t0          <- Sys.time()
    skel_result <- run_skeleton(tail_obj$Z, S=tail_obj$S,
                                deg_cap=10, lambda=lambda_val)
    skel_S3ME   <- skel_result$skel_bin
    skel_sym    <- (skel_S3ME | t(skel_S3ME)) * 1
    eval_skel   <- evaluate_graph(true_adj, skel_sym, conf_adj, orient_mask=NULL)

    results_rep[["S3ME_skeleton"]] <- list(
      runtime     = as.numeric(difftime(Sys.time(), t0, units="secs")),
      skeleton    = eval_skel$skeleton,
      confounding = eval_skel$confounding
    )
  }, error = function(e) {
    results_rep[["S3ME_skeleton"]] <<- na_result(e$message)
  })

  # ── S3ME full (greedy orientation + pruning) ──────────────────────────────
  if (is.null(skel_S3ME)) {
    results_rep[["S3ME"]] <- na_result("S3ME skeleton unavailable")
  } else {
    tryCatch({
      t0  <- Sys.time()
      res <- greedy_tail_dag(
        Z=tail_obj$Z, S=tail_obj$S, W=NULL,
        cand=(skel_S3ME==1), score_type="bic",
        gamma=gamma_val, indeg_cap=10, verbose=FALSE
      )
      dag_s3me  <- res$adj * 1
      eval_s3me <- evaluate_graph(true_adj, dag_s3me, conf_adj,
                                  orient_mask=NULL, skel_input=skel_S3ME)
      results_rep[["S3ME"]] <- list(
        runtime     = as.numeric(difftime(Sys.time(), t0, units="secs")),
        skeleton    = eval_s3me$skeleton,
        directed    = eval_s3me$directed,
        confounding = eval_s3me$confounding,
        pruning     = eval_s3me$pruning
      )
    }, error = function(e) {
      results_rep[["S3ME"]] <<- na_result(e$message)
    })
  }

  rm(X, data_obj, tail_obj)
  gc()
  results_rep
}

# ── Helper: safe scalar extractor ────────────────────────────────────────────
get_scalar <- function(x, ...) {
  v <- x
  for (key in list(...)) v <- v[[key]]
  if (is.null(v) || length(v) == 0) NA_real_ else v
}

# ── Per-beta summary ──────────────────────────────────────────────────────────
summarise_beta <- function(results_b, beta_val) {
  q_val  <- 1 - n_val^beta_val / n_val
  k_vals <- sapply(results_b, function(x) x$k_exc)
  cat(sprintf("\nbeta=%.1f  (q_conf=%.4f, mean k_exc=%.0f):\n",
              beta_val, q_val, mean(k_vals, na.rm=TRUE)))

  cat("  [Skeleton — S3ME_skeleton]\n")
  prec <- sapply(results_b, function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "precision"))
  rec  <- sapply(results_b, function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "recall"))
  f1   <- sapply(results_b, function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "F1"))
  shd  <- sapply(results_b, function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "SHD"))
  cat(sprintf("  P=%.3f(%.3f), R=%.3f(%.3f), F1=%.3f(%.3f), SHD=%.1f(%.1f)\n",
              mean(prec,na.rm=T), sd(prec,na.rm=T),
              mean(rec, na.rm=T), sd(rec, na.rm=T),
              mean(f1,  na.rm=T), sd(f1,  na.rm=T),
              mean(shd, na.rm=T), sd(shd, na.rm=T)))

  cat("  [DAG — S3ME]\n")
  prec <- sapply(results_b, function(x) get_scalar(x, "S3ME", "directed", "precision"))
  rec  <- sapply(results_b, function(x) get_scalar(x, "S3ME", "directed", "recall"))
  f1   <- sapply(results_b, function(x) get_scalar(x, "S3ME", "directed", "F1"))
  shd  <- sapply(results_b, function(x) get_scalar(x, "S3ME", "directed", "SHD"))
  cat(sprintf("  P=%.3f(%.3f), R=%.3f(%.3f), F1=%.3f(%.3f), SHD=%.1f(%.1f)\n",
              mean(prec,na.rm=T), sd(prec,na.rm=T),
              mean(rec, na.rm=T), sd(rec, na.rm=T),
              mean(f1,  na.rm=T), sd(f1,  na.rm=T),
              mean(shd, na.rm=T), sd(shd, na.rm=T)))
}

# ── Main loop ─────────────────────────────────────────────────────────────────
results_exp3 <- list()
start_time   <- Sys.time()

for (beta_val in beta_values) {
  key <- sprintf("beta%.1f", beta_val)

  cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
  cat(sprintf("beta=%.1f (q_conf=%.4f) — %d reps in parallel\n",
              beta_val, 1 - n_val^beta_val / n_val, n_reps))

  results_b <- mclapply(
    1:n_reps,
    function(rep_idx) run_single_rep(rep_idx, beta_val),
    mc.cores=14, mc.preschedule=TRUE
  )

  results_exp3[[key]] <- results_b
  summarise_beta(results_b, beta_val)
  gc()
}

saveRDS(results_exp3, "simulation/output/exp3_threshold.rds")
cat("\n\nResults saved to output/exp3_threshold.rds\n")

# ── Final summary table ───────────────────────────────────────────────────────
cat("\n", paste(rep("=", 80), collapse=""), "\n")
cat("FINAL SUMMARY — Threshold Sensitivity (S3ME, p=50, n=1000)\n")
cat(paste(rep("=", 80), collapse=""), "\n\n")

cat(sprintf("%-6s  %-8s  %-8s  %-14s  %-14s  %-14s  %-10s\n",
            "beta", "q_conf", "k_exc", "Precision", "Recall", "F1", "SHD"))
cat(paste(rep("-", 80), collapse=""), "\n")

for (beta_val in beta_values) {
  key    <- sprintf("beta%.1f", beta_val)
  q_val  <- 1 - n_val^beta_val / n_val
  k_vals <- sapply(results_exp3[[key]], function(x) x$k_exc)

  cat(sprintf("%-6s  [Skeleton]\n", sprintf("%.1f", beta_val)))
  prec <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "precision"))
  rec  <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "recall"))
  f1   <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "F1"))
  shd  <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME_skeleton", "skeleton", "SHD"))
  cat(sprintf("%-6s  %-8.4f  %-8.0f  %-14s  %-14s  %-14s  %-10s\n",
              "", q_val, mean(k_vals,na.rm=T),
              sprintf("%.3f(%.3f)", mean(prec,na.rm=T), sd(prec,na.rm=T)),
              sprintf("%.3f(%.3f)", mean(rec, na.rm=T), sd(rec, na.rm=T)),
              sprintf("%.3f(%.3f)", mean(f1,  na.rm=T), sd(f1,  na.rm=T)),
              sprintf("%.1f(%.1f)", mean(shd, na.rm=T), sd(shd, na.rm=T))))

  cat(sprintf("%-6s  [DAG]\n", ""))
  prec <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME", "directed", "precision"))
  rec  <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME", "directed", "recall"))
  f1   <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME", "directed", "F1"))
  shd  <- sapply(results_exp3[[key]], function(x) get_scalar(x, "S3ME", "directed", "SHD"))
  cat(sprintf("%-6s  %-8s  %-8s  %-14s  %-14s  %-14s  %-10s\n",
              "", "", "",
              sprintf("%.3f(%.3f)", mean(prec,na.rm=T), sd(prec,na.rm=T)),
              sprintf("%.3f(%.3f)", mean(rec, na.rm=T), sd(rec, na.rm=T)),
              sprintf("%.3f(%.3f)", mean(f1,  na.rm=T), sd(f1,  na.rm=T)),
              sprintf("%.1f(%.1f)", mean(shd, na.rm=T), sd(shd, na.rm=T))))
  cat("\n")
}

cat(sprintf("Total time: %.2f min\n",
            as.numeric(difftime(Sys.time(), start_time, units="mins"))))
cat("Experiment 3 complete!\n")
