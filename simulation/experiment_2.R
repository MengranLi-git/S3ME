#!/usr/bin/env Rscript

# ==============================================================================
# Experiment 2 Phase 3: Confounding Robustness — Full Run
#
# Claim: S3ME's two-stage design (S_t proxy screening + greedy BIC refinement)
# provides cooperative robustness to confounding. Ablation (S3ME_no_proxy)
# isolates the contribution of S_t.
#
# Settings: n=1000, p=100, C=1.5, gamma=10, m in {1,2}
# conf_s in {0, 0.2p, 0.5p, 1.0p}, n_reps=50
# Methods: S3ME_skeleton, S3ME, S3ME_no_proxy, EASE
# ==============================================================================


library(parallel)

set.seed(42)

source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")
source("R/performance.R")
source("R/ease_wrapper.R")

cat("=== Experiment 2 Phase 3: Confounding Robustness ===\n\n")

# ── Parameters ────────────────────────────────────────────────────────────────
n_exp2      <- 1000
p_exp2      <- 100
m_values    <- c(1)
conf_levels <- c(0, 0.2, 0.5, 1.0)
n_reps      <- 50
C_val       <- 1.5
gamma_val   <- 10

skeleton_methods <- "S3ME_skeleton"
layer2_methods   <- c("S3ME", "S3ME_no_proxy", "EASE")

cat(sprintf("n=%d, p=%d, C=%.1f, gamma=%d\n", n_exp2, p_exp2, C_val, gamma_val))
cat(sprintf("conf_levels: %s of p => conf_targets in {%s}\n",
            paste(conf_levels, collapse=", "),
            paste(round(conf_levels * p_exp2), collapse=", ")))
cat(sprintf("m_values: %s\n", paste(m_values, collapse=", ")))
cat(sprintf("n_reps=%d\n", n_reps))
cat("Methods: S3ME_skeleton, S3ME, S3ME_no_proxy (ablation), EASE\n\n")

# ── NA result helper ──────────────────────────────────────────────────────────
na_result <- function(error = NA) list(
  runtime     = NA,
  skeleton    = list(precision=NA, recall=NA, F1=NA, SHD=NA),
  directed    = list(precision=NA, recall=NA, F1=NA,
                     orientation_accuracy=NA, SHD=NA),
  confounding = list(FP=NA, FP_frac=NA),
  pruning     = list(n_deleted=NA, true_deleted=NA, conf_deleted=NA,
                     other_deleted=NA, true_del_frac=NA,
                     conf_del_frac=NA, pruning_precision=NA),
  error       = error
)

# ── Single replication ────────────────────────────────────────────────────────
run_single_rep <- function(rep_idx, conf_targets_val, m_val) {

  set.seed(42 + rep_idx)

  data_obj <- generate_data(
    n=n_exp2, p=p_exp2, graph="BA", edges_per_step=m_val, n_latent=1,
    conf_targets=conf_targets_val, seed=42+rep_idx
  )
  X        <- data_obj$X
  true_adj <- data_obj$true_dag
  conf_adj <- data_obj$conf_adj

  q_conf     <- 1 - (n_exp2^0.7) / n_exp2
  tail_obj   <- preprocess_tail(X, q_conf=q_conf, P = data_obj$U)
  k_exc      <- max(nrow(tail_obj$Z), 1)
  lambda_val <- C_val * sqrt(log(p_exp2) / k_exc)

  results_rep <- list()

  # ── Layer 1: S3ME skeleton (with S_t proxy) ───────────────────────────────
  skel_S3ME      <- NULL
  skel_time_S3ME <- NA

  tryCatch({
    t0          <- Sys.time()
    skel_result <- run_skeleton(tail_obj$Z, S=tail_obj$S,
                                deg_cap=10, lambda=lambda_val)
    skel_S3ME      <- skel_result$skel_bin
    skel_time_S3ME <- as.numeric(difftime(Sys.time(), t0, units="secs"))
  }, error = function(e) {
    warning(sprintf("Rep %d: S3ME skeleton failed - %s", rep_idx, e$message))
  })

  if (!is.null(skel_S3ME)) {
    skel_sym  <- (skel_S3ME | t(skel_S3ME)) * 1
    eval_skel <- evaluate_graph(true_adj, skel_sym, conf_adj,
                            orient_mask = NULL)

    results_rep[["S3ME_skeleton"]] <- list(
      runtime     = skel_time_S3ME,
      skeleton    = eval_skel$skeleton,
      confounding = eval_skel$confounding,
      note        = "skeleton with S_t proxy"
    )
  } else {
    results_rep[["S3ME_skeleton"]] <- na_result("S3ME skeleton failed")
  }

  if (is.null(skel_S3ME)) {
    for (m in layer2_methods)
      results_rep[[m]] <- na_result("S3ME skeleton unavailable")
    rm(X, data_obj, tail_obj); gc()
    return(results_rep)
  }

  # ── S3ME greedy (with S_t proxy) ──────────────────────────────────────────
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

  # ── S3ME_no_proxy (ablation: no S_t, own skeleton + orientation) ──────────
  tryCatch({
    t0 <- Sys.time()

    skel_noproxy     <- run_skeleton(tail_obj$Z, S=NULL,
                                     deg_cap=10, lambda=lambda_val)$skel_bin
    skel_noproxy_sym <- (skel_noproxy | t(skel_noproxy)) * 1
    eval_skel_np     <- evaluate_graph(true_adj, skel_noproxy_sym, conf_adj,
                                       orient_mask=NULL)

    res_np <- greedy_tail_dag(
      Z=tail_obj$Z, S=NULL, W=NULL,
      cand=(skel_noproxy==1), score_type="bic",
      gamma=gamma_val, indeg_cap=10, verbose=FALSE
    )
    dag_noproxy  <- res_np$adj * 1

    orient_mask_full <- matrix(TRUE, p_exp2, p_exp2)
    diag(orient_mask_full) <- FALSE
    eval_noproxy <- evaluate_graph(true_adj, dag_noproxy, conf_adj,
                                   orient_mask=orient_mask_full, skel_input=skel_noproxy)

    results_rep[["S3ME_no_proxy"]] <- list(
      runtime       = as.numeric(difftime(Sys.time(), t0, units="secs")),
      skeleton      = eval_skel_np$skeleton,
      skeleton_conf = eval_skel_np$confounding,
      directed      = eval_noproxy$directed,
      confounding   = eval_noproxy$confounding,
      pruning       = eval_noproxy$pruning
    )
  }, error = function(e) {
    results_rep[["S3ME_no_proxy"]] <<- na_result(e$message)
  })

  # ── EASE (on S3ME skeleton) ────────────────────────────────────────────────
  tryCatch({
    t0       <- Sys.time()
    fit_ease <- run_ease(X, k=floor(n_exp2^0.7), both_tails=TRUE,
                         skeleton=skel_S3ME)
    orient_mask_full <- matrix(TRUE, p_exp2, p_exp2)
    diag(orient_mask_full) <- FALSE
    eval_ease <- evaluate_graph(true_adj, fit_ease$dag, conf_adj,
                                orient_mask=orient_mask_full)
    results_rep[["EASE"]] <- list(
      runtime     = as.numeric(difftime(Sys.time(), t0, units="secs")),
      skeleton    = eval_ease$skeleton,
      directed    = eval_ease$directed,
      confounding = eval_ease$confounding,
      pruning     = na_result()$pruning
    )
  }, error = function(e) {
    results_rep[["EASE"]] <<- na_result(e$message)
  })

  rm(X, data_obj, tail_obj)
  gc()
  results_rep
}

# ── Helper ────────────────────────────────────────────────────────────────────
get_scalar <- function(x, ...) {
  v <- x
  for (key in list(...)) v <- v[[key]]
  if (is.null(v) || length(v) == 0) NA_real_ else v
}

# ── Per-block summary ─────────────────────────────────────────────────────────
summarise_block <- function(results_p, conf_frac, m_val) {
  conf_targets_val <- round(conf_frac * p_exp2)
  cat(sprintf("\nconf_targets=%.1fp (%d), edges_per_step=%d:\n", conf_frac, conf_targets_val, m_val))

  cat("  [Layer 1: S3ME_skeleton]\n")
  method  <- "S3ME_skeleton"
  prec    <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "precision"))
  rec     <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "recall"))
  f1      <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "F1"))
  shd     <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "SHD"))
  cfp     <- sapply(results_p, function(x) get_scalar(x, method, "confounding", "FP"))
  cfr_raw <- sapply(results_p, function(x) get_scalar(x, method, "confounding", "FP_frac"))
  cfr     <- ifelse(is.na(cfr_raw), NA, 1 - cfr_raw)
  cat(sprintf(
    "  %s: P=%.3f(%.3f), R=%.3f(%.3f), F1=%.3f(%.3f), SHD=%.1f(%.1f), ConfFP=%.1f(%.1f), CFR=%.3f(%.3f)\n",
    method,
    mean(prec,na.rm=T), sd(prec,na.rm=T),
    mean(rec, na.rm=T), sd(rec, na.rm=T),
    mean(f1,  na.rm=T), sd(f1,  na.rm=T),
    mean(shd, na.rm=T), sd(shd, na.rm=T),
    mean(cfp, na.rm=T), sd(cfp, na.rm=T),
    mean(cfr, na.rm=T), sd(cfr, na.rm=T)
  ))

  cat("  [Layer 1 ablation: S3ME_no_proxy skeleton]\n")
  method  <- "S3ME_no_proxy"
  prec    <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "precision"))
  rec     <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "recall"))
  f1      <- sapply(results_p, function(x) get_scalar(x, method, "skeleton", "F1"))
  cfp     <- sapply(results_p, function(x) get_scalar(x, method, "skeleton_conf", "FP"))
  cfr_raw <- sapply(results_p, function(x) get_scalar(x, method, "skeleton_conf", "FP_frac"))
  cfr     <- ifelse(is.na(cfr_raw), NA, 1 - cfr_raw)
  cat(sprintf(
    "  %s(skel): P=%.3f(%.3f), R=%.3f(%.3f), F1=%.3f(%.3f), ConfFP=%.1f(%.1f), CFR=%.3f(%.3f)\n",
    method,
    mean(prec,na.rm=T), sd(prec,na.rm=T),
    mean(rec, na.rm=T), sd(rec, na.rm=T),
    mean(f1,  na.rm=T), sd(f1,  na.rm=T),
    mean(cfp, na.rm=T), sd(cfp, na.rm=T),
    mean(cfr, na.rm=T), sd(cfr, na.rm=T)
  ))

  cat("  [Layer 2: Orientation]\n")
  for (method in layer2_methods) {
    oa      <- sapply(results_p, function(x) get_scalar(x, method, "directed", "orientation_accuracy"))
    f1      <- sapply(results_p, function(x) get_scalar(x, method, "directed", "F1"))
    shd     <- sapply(results_p, function(x) get_scalar(x, method, "directed", "SHD"))
    cfp     <- sapply(results_p, function(x) get_scalar(x, method, "confounding", "FP"))
    cfr_raw <- sapply(results_p, function(x) get_scalar(x, method, "confounding", "FP_frac"))
    cfr     <- ifelse(is.na(cfr_raw), NA, 1 - cfr_raw)

    pruning_str <- ""
    if (method %in% c("S3ME", "S3ME_no_proxy")) {
      n_del  <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "n_deleted"))
      pp     <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "pruning_precision"))
      t_frac <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "true_del_frac"))
      c_frac <- sapply(results_p, function(x) get_scalar(x, method, "pruning", "conf_del_frac"))
      pruning_str <- sprintf(
        ", Del=%.1f, PrunPrec=%.3f, TrueDel%%=%.3f, ConfDel%%=%.3f",
        mean(n_del, na.rm=T), mean(pp,    na.rm=T),
        mean(t_frac,na.rm=T), mean(c_frac,na.rm=T)
      )
    }
    cat(sprintf(
      "  %s: OA=%.3f(%.3f), F1=%.3f(%.3f), SHD=%.1f(%.1f), ConfFP=%.1f(%.1f), CFR=%.3f(%.3f)%s\n",
      method,
      mean(oa, na.rm=T), sd(oa, na.rm=T),
      mean(f1, na.rm=T), sd(f1, na.rm=T),
      mean(shd,na.rm=T), sd(shd,na.rm=T),
      mean(cfp,na.rm=T), sd(cfp,na.rm=T),
      mean(cfr,na.rm=T), sd(cfr,na.rm=T),
      pruning_str
    ))
  }
}

# ── Main loop ─────────────────────────────────────────────────────────────────
results_exp2 <- list()
start_time   <- Sys.time()

for (conf_frac in conf_levels) {
  for (m_val in m_values) {
    conf_targets_val <- round(conf_frac * p_exp2)
    key        <- sprintf("conf%.1f_m%d", conf_frac, m_val)

    cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
    cat(sprintf("conf_targets=%.1fp (%d), edges_per_step=%d — %d reps in parallel\n",
                conf_frac, conf_targets_val, m_val, n_reps))

    results_p <- mclapply(
      1:n_reps,
      function(rep_idx) run_single_rep(rep_idx, conf_targets_val, m_val),
      mc.cores=14, mc.preschedule=TRUE
    )

    results_exp2[[key]] <- results_p
    summarise_block(results_p, conf_frac, m_val)
    gc()
  }
}

saveRDS(results_exp2, "simulation/output/exp2_phase3.rds")
cat("\n\nResults saved to output/exp2_phase3.rds\n")

# ── Final summary table ───────────────────────────────────────────────────────
cat("\n", paste(rep("=", 90), collapse=""), "\n")
cat("FINAL SUMMARY — Two-Stage Confounding Robustness\n")
cat(paste(rep("=", 90), collapse=""), "\n\n")

for (m_val in m_values) {
  cat(sprintf("\nm=%d:\n", m_val))
  cat(sprintf("%-8s %-20s %-14s %-14s %-12s %-10s %-10s  PP\n",
              "conf_s","Method","OA","F1_dag","SHD_dag","ConfFP","CFR"))
  cat(paste(rep("-", 90), collapse=""), "\n")

  for (conf_frac in conf_levels) {
    key <- sprintf("conf%.1f_m%d", conf_frac, m_val)

    # Skeleton row
    method  <- "S3ME_skeleton"
    f1      <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "skeleton", "F1"))
    cfp     <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "confounding", "FP"))
    cfr_raw <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "confounding", "FP_frac"))
    cfr     <- ifelse(is.na(cfr_raw), NA, 1 - cfr_raw)
    cat(sprintf("%-8s %-20s %-14s %-14s %-12s %-10s %-10s  —\n",
                sprintf("%.1fp", conf_frac), method, "—",
                sprintf("%.3f(%.3f)", mean(f1, na.rm=T), sd(f1, na.rm=T)),
                "—",
                sprintf("%.1f(%.1f)", mean(cfp,na.rm=T), sd(cfp,na.rm=T)),
                sprintf("%.3f(%.3f)", mean(cfr,na.rm=T), sd(cfr,na.rm=T))))

    for (method in layer2_methods) {
      oa      <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "directed", "orientation_accuracy"))
      f1      <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "directed", "F1"))
      shd     <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "directed", "SHD"))
      cfp     <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "confounding", "FP"))
      cfr_raw <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "confounding", "FP_frac"))
      cfr     <- ifelse(is.na(cfr_raw), NA, 1 - cfr_raw)
      pp      <- sapply(results_exp2[[key]], function(x) get_scalar(x, method, "pruning", "pruning_precision"))
      cat(sprintf("%-8s %-20s %-14s %-14s %-12s %-10s %-10s  %.3f\n",
                  "", method,
                  sprintf("%.3f(%.3f)", mean(oa, na.rm=T), sd(oa, na.rm=T)),
                  sprintf("%.3f(%.3f)", mean(f1, na.rm=T), sd(f1, na.rm=T)),
                  sprintf("%.1f(%.1f)",  mean(shd,na.rm=T), sd(shd,na.rm=T)),
                  sprintf("%.1f(%.1f)",  mean(cfp,na.rm=T), sd(cfp,na.rm=T)),
                  sprintf("%.3f(%.3f)", mean(cfr,na.rm=T), sd(cfr,na.rm=T)),
                  mean(pp, na.rm=T)))
    }
    cat("\n")
  }
}

cat(sprintf("Total time: %.2f min\n",
            as.numeric(difftime(Sys.time(), start_time, units="mins"))))
cat("Experiment 2 Phase 3 complete!\n")
