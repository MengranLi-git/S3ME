#!/usr/bin/env Rscript

# ==============================================================================
# Robustness Check: Graph Type (BA vs ER), S3ME only
#
# Goal:
#   Keep all settings fixed and only change graph type.
#   Compare robustness on BA vs ER with matched sparsity.
#
# Fixed settings:
#   n = 1000, p = 50, m = 1, conf_targets = 0.2p (=10), n_reps = 50
#   C = 1.0, gamma = 10
#
# Methods:
#   S3ME only (skeleton + greedy orientation)
#
# Report metrics:
#   Precision, Recall, F1, SHD (for skeleton and DAG stages)
# ==============================================================================


suppressPackageStartupMessages({
  library(parallel)
})

# --- Resolve project root robustly (so source paths always work) ---
args_full <- commandArgs(trailingOnly = FALSE)
file_arg  <- grep("^--file=", args_full, value = TRUE)
if (length(file_arg) > 0) {
  script_path  <- normalizePath(sub("^--file=", "", file_arg[1]))
  project_root <- normalizePath(file.path(dirname(script_path), "..", ".."))
  setwd(project_root)
}

source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/performance.R")

set.seed(20260414)

cat("=== robust_graph: BA vs ER (S3ME only) ===\n")
cat(sprintf("Working directory: %s\n", getwd()))

# --- Parameters ---
get_env_num <- function(name, default) {
  x <- Sys.getenv(name, unset = "")
  if (x == "") return(default)
  as.numeric(x)
}

n_exp      <- get_env_num("ROBUST_GRAPH_N", 1000)
p_exp      <- get_env_num("ROBUST_GRAPH_P", 50)
m_exp      <- get_env_num("ROBUST_GRAPH_M", 1)
conf_frac  <- get_env_num("ROBUST_GRAPH_CONF_FRAC", 0.2)
conf_targets_exp <- round(conf_frac * p_exp)
n_reps     <- as.integer(get_env_num("ROBUST_GRAPH_REPS", 50))
C_val      <- get_env_num("ROBUST_GRAPH_C", 1.0)
gamma_val  <- get_env_num("ROBUST_GRAPH_GAMMA", 10)
deg_cap    <- as.integer(get_env_num("ROBUST_GRAPH_DEG_CAP", 10))
indeg_cap  <- as.integer(get_env_num("ROBUST_GRAPH_INDEG_CAP", 10))
graph_types <- c("BA", "ER")

# ER sparsity aligned to BA by expected edge count:
# E_edges(BA) ~ m * p, E_edges(ER) = p_edge * p*(p-1)/2
# => p_edge = 2m/(p-1)
er_edge_prob_aligned <- 2 * m_exp / (p_exp - 1)

n_cores <- max(1, min(14, detectCores() - 1))

cat(sprintf("n=%d, p=%d, edges_per_step=%d, conf_targets=%d, reps=%d\n",
            n_exp, p_exp, m_exp, conf_targets_exp, n_reps))
cat(sprintf("C=%.2f, gamma=%.1f, deg_cap=%d, indeg_cap=%d\n",
            C_val, gamma_val, deg_cap, indeg_cap))
cat(sprintf("ER aligned edge probability = 2m/(p-1) = %.5f\n", er_edge_prob_aligned))
cat(sprintf("Using %d cores\n\n", n_cores))

na_stage_row <- function(graph_type, rep_idx, stage, err_msg = NA_character_) {
  data.frame(
    graph       = graph_type,
    rep         = rep_idx,
    stage       = stage,
    precision   = NA_real_,
    recall      = NA_real_,
    F1          = NA_real_,
    SHD         = NA_real_,
    runtime_sec = NA_real_,
    error       = err_msg,
    stringsAsFactors = FALSE
  )
}

run_single_rep <- function(rep_idx, graph_type) {
  seed_i <- if (graph_type == "BA") 100000 + rep_idx else 200000 + rep_idx

  tryCatch({
    data_obj <- generate_data(
      n      = n_exp,
      p      = p_exp,
      graph  = graph_type,
      edges_per_step = m_exp,
      conf_targets   = conf_targets_exp,
      seed   = seed_i
    )

    X        <- data_obj$X
    true_adj <- data_obj$true_dag
    conf_adj <- data_obj$conf_adj

    q_conf     <- 1 - (n_exp^0.7) / n_exp
    tail_obj   <- preprocess_tail(X, q_conf = q_conf)
    k_exc      <- max(nrow(tail_obj$Z), 1)
    lambda_val <- C_val * sqrt(log(p_exp) / k_exc)

    t0 <- Sys.time()

    # Layer 1: skeleton
    skel_result <- run_skeleton(
      Z       = tail_obj$Z,
      S       = tail_obj$S,
      deg_cap = deg_cap,
      lambda  = lambda_val
    )
    skel_bin <- skel_result$skel_bin
    skel_sym <- (skel_bin | t(skel_bin)) * 1

    eval_skel <- evaluate_graph(
      true_adj    = true_adj,
      est_adj     = skel_sym,
      conf_adj    = conf_adj,
      orient_mask = NULL
    )

    # Layer 2: orientation on the estimated skeleton
    dag_fit <- greedy_tail_dag(
      Z          = tail_obj$Z,
      S          = tail_obj$S,
      W          = NULL,
      cand       = (skel_bin == 1),
      score_type = "bic",
      gamma      = gamma_val,
      indeg_cap  = indeg_cap,
      verbose    = FALSE
    )

    dag_hat <- dag_fit$adj * 1

    eval_dag <- evaluate_graph(
      true_adj    = true_adj,
      est_adj     = dag_hat,
      conf_adj    = conf_adj,
      orient_mask = NULL,
      skel_input  = skel_bin
    )

    total_runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

    out <- rbind(
      data.frame(
        graph       = graph_type,
        rep         = rep_idx,
        stage       = "skeleton",
        precision   = eval_skel$skeleton$precision,
        recall      = eval_skel$skeleton$recall,
        F1          = eval_skel$skeleton$F1,
        SHD         = eval_skel$skeleton$SHD,
        runtime_sec = total_runtime,
        error       = NA_character_,
        stringsAsFactors = FALSE
      ),
      data.frame(
        graph       = graph_type,
        rep         = rep_idx,
        stage       = "dag",
        precision   = eval_dag$directed$precision,
        recall      = eval_dag$directed$recall,
        F1          = eval_dag$directed$F1,
        SHD         = eval_dag$directed$SHD,
        runtime_sec = total_runtime,
        error       = NA_character_,
        stringsAsFactors = FALSE
      )
    )

    rm(data_obj, X, true_adj, conf_adj, tail_obj, skel_result, skel_bin, skel_sym,
       eval_skel, dag_fit, dag_hat, eval_dag)
    gc()

    out
  }, error = function(e) {
    msg <- e$message
    warning(sprintf("[%s][rep %d] failed: %s", graph_type, rep_idx, msg))
    rbind(
      na_stage_row(graph_type, rep_idx, "skeleton", msg),
      na_stage_row(graph_type, rep_idx, "dag", msg)
    )
  })
}

all_rows <- list()
start_time <- Sys.time()

for (g in graph_types) {
  cat(sprintf("Running graph=%s ...\n", g))

  res_g <- mclapply(
    X           = 1:n_reps,
    FUN         = function(i) run_single_rep(i, g),
    mc.cores    = n_cores,
    mc.preschedule = TRUE
  )

  all_rows[[g]] <- do.call(rbind, res_g)

  # quick console summary per graph
  tmp <- all_rows[[g]]
  for (st in c("skeleton", "dag")) {
    tmp_st <- tmp[tmp$stage == st, ]
    cat(sprintf("  [%s][%s] F1=%.3f, P=%.3f, R=%.3f, SHD=%.2f\n",
                g, st,
                mean(tmp_st$F1, na.rm = TRUE),
                mean(tmp_st$precision, na.rm = TRUE),
                mean(tmp_st$recall, na.rm = TRUE),
                mean(tmp_st$SHD, na.rm = TRUE)))
  }
  cat("\n")
}

raw_df <- do.call(rbind, all_rows)

ok_df <- raw_df[is.na(raw_df$error), , drop = FALSE]

summarise_metric <- function(x) c(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))

summary_df <- do.call(rbind, lapply(split(ok_df, list(ok_df$graph, ok_df$stage), drop = TRUE), function(df_sub) {
  data.frame(
    graph          = df_sub$graph[1],
    stage          = df_sub$stage[1],
    n_success      = sum(is.na(df_sub$error)),
    precision_mean = mean(df_sub$precision, na.rm = TRUE),
    precision_sd   = sd(df_sub$precision, na.rm = TRUE),
    recall_mean    = mean(df_sub$recall, na.rm = TRUE),
    recall_sd      = sd(df_sub$recall, na.rm = TRUE),
    F1_mean        = mean(df_sub$F1, na.rm = TRUE),
    F1_sd          = sd(df_sub$F1, na.rm = TRUE),
    SHD_mean       = mean(df_sub$SHD, na.rm = TRUE),
    SHD_sd         = sd(df_sub$SHD, na.rm = TRUE),
    runtime_mean   = mean(df_sub$runtime_sec, na.rm = TRUE),
    runtime_sd     = sd(df_sub$runtime_sec, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

summary_df <- summary_df[order(summary_df$stage, summary_df$graph), ]

out_obj <- list(
  meta = list(
    experiment      = "robust_graph",
    date_utc        = format(Sys.time(), tz = "UTC", usetz = TRUE),
    n               = n_exp,
    p               = p_exp,
    m               = m_exp,
    conf_targets    = conf_targets_exp,
    conf_frac       = conf_frac,
    n_reps          = n_reps,
    C               = C_val,
    gamma           = gamma_val,
    deg_cap         = deg_cap,
    indeg_cap       = indeg_cap,
    graph_types     = graph_types,
    er_edge_prob_aligned = er_edge_prob_aligned,
    eval_note       = "DAG metrics use orient_mask=NULL (orientation on true skeleton support)."
  ),
  raw = raw_df,
  summary = summary_df
)

saveRDS(out_obj, "simulation/output/robust_graph.rds")
write.csv(raw_df, "simulation/output/robust_graph_raw.csv", row.names = FALSE)
write.csv(summary_df, "simulation/output/robust_graph_summary.csv", row.names = FALSE)

cat("=== FINAL SUMMARY (mean ± sd) ===\n")
for (i in seq_len(nrow(summary_df))) {
  rr <- summary_df[i, ]
  cat(sprintf(
    "%s | %-8s : P=%.3f(%.3f), R=%.3f(%.3f), F1=%.3f(%.3f), SHD=%.2f(%.2f), n=%d\n",
    rr$graph, rr$stage,
    rr$precision_mean, rr$precision_sd,
    rr$recall_mean, rr$recall_sd,
    rr$F1_mean, rr$F1_sd,
    rr$SHD_mean, rr$SHD_sd,
    rr$n_success
  ))
}

cat(sprintf("\nTotal elapsed: %.2f min\n",
            as.numeric(difftime(Sys.time(), start_time, units = "mins"))))
cat("Saved:\n")
cat("  - run_app/output/robust_graph.rds\n")
cat("  - run_app/output/robust_graph_raw.csv\n")
cat("  - run_app/output/robust_graph_summary.csv\n")
cat("Done.\n")
