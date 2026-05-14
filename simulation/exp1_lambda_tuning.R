#!/usr/bin/env Rscript

# ==============================================================================
# Experiment 1 Part 1: Lambda (C) Parameter Tuning
#
# Purpose: Select optimal C for each (n, p, m) by maximising skeleton F1
#
# Design:
#   - n = 1000 (fixed)
#   - p in {20, 50, 100, 200}
#   - C grid per p (see below)
#   - m in {1, 2} (BA graph)
#   - conf_s = 0.2 * p
#   - n_reps = 20
#   - Evaluate skeleton only (C controls skeleton sparsity)
#   - Select C with highest mean skeleton F1
# ==============================================================================


library(parallel)

set.seed(42)

source("R/generators.R")
source("R/skeleton.R")
source("R/orientation.R")
source("R/methods.R")
source("R/performance.R")

cat("=== Lambda (C) Tuning: select by skeleton F1 ===\n\n")

# ── Parameters ────────────────────────────────────────────────────────────────
n_exp      <- 1000
p_values   <- c(20, 50, 100, 200)
m_values   <- c(1, 2)
conf_frac  <- 0.0
n_reps     <- 20

# C grids — intentionally start from small values to capture the optimum
C_grids <- list(
  "20"  = c(0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5),
  "50"  = c(0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0),
  "100" = c(0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0),
  "200" = c(0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0)
)

# ── Single rep for one (p, C, m) ──────────────────────────────────────────────
run_one <- function(rep_idx, p_val, C_val, m_val) {
  conf_s_val <- round(conf_frac * p_val)

  set.seed(10000 + rep_idx * 1000 + p_val * 10 + m_val)

  data_obj <- generate_data(
    n      = n_exp, p = p_val, graph = "BA", m = m_val,
    conf_s = conf_s_val,
    seed   = 10000 + rep_idx * 1000 + p_val * 10 + m_val
  )
  X        <- data_obj$X
  true_adj <- data_obj$true_dag
  conf_adj <- data_obj$conf_adj

  # Tail preprocessing
  q_conf     <- 1 - (n_exp^0.7) / n_exp
  tail_obj   <- preprocess_tail(X, q_conf = q_conf)
  k_exc      <- max(nrow(tail_obj$Z), 1)
  lambda_val <- C_val * sqrt(log(p_val) / k_exc)

  # Skeleton only (C tunes skeleton sparsity)
  skel_result <- tryCatch(
    run_skeleton(tail_obj$Z, S = tail_obj$S, deg_cap = 10, lambda = lambda_val),
    error = function(e) NULL
  )

  if (is.null(skel_result)) {
    return(data.frame(p = p_val, m = m_val, C = C_val, rep = rep_idx,
                      lambda = lambda_val, k_exc = k_exc,
                      precision = NA, recall = NA, F1 = NA, SHD = NA,
                      avg_degree = NA))
  }

  skel_bin <- skel_result$skel_bin
  skel_sym <- (skel_bin | t(skel_bin)) * 1
  diag(skel_sym) <- 0

  eval_res   <- evaluate_graph(true_adj, skel_sym, conf_adj, orient_mask = NULL)
  avg_degree <- 2 * sum(skel_sym[upper.tri(skel_sym)]) / p_val

  data.frame(
    p          = p_val,
    m          = m_val,
    C          = C_val,
    rep        = rep_idx,
    lambda     = lambda_val,
    k_exc      = k_exc,
    precision  = eval_res$skeleton$precision,
    recall     = eval_res$skeleton$recall,
    F1         = eval_res$skeleton$F1,
    SHD        = eval_res$skeleton$SHD,
    avg_degree = avg_degree
  )
}

# ── Main loop ─────────────────────────────────────────────────────────────────
all_rows   <- list()
start_time <- Sys.time()

for (p_val in p_values) {
  C_values <- C_grids[[as.character(p_val)]]

  for (m_val in m_values) {
    cat(sprintf("\n%s\n", paste(rep("=", 60), collapse = "")))
    cat(sprintf("p = %d, m = %d, conf_s = %d\n",
                p_val, m_val, round(conf_frac * p_val)))
    cat(sprintf("C grid: %s\n", paste(C_values, collapse = ", ")))

    for (C_val in C_values) {
      rows <- mclapply(
        1:n_reps,
        function(rep_idx) run_one(rep_idx, p_val, C_val, m_val),
        mc.cores       = 14,
        mc.preschedule = TRUE
      )
      rows_df <- do.call(rbind, rows)
      all_rows <- c(all_rows, list(rows_df))

      cat(sprintf(
        "  C = %.2f | lambda ~ %.4f | k_exc ~ %d | Prec = %.3f (%.3f) | Rec = %.3f (%.3f) | F1 = %.3f (%.3f) | AvgDeg = %.2f\n",
        C_val,
        mean(rows_df$lambda,     na.rm = TRUE),
        round(mean(rows_df$k_exc, na.rm = TRUE)),
        mean(rows_df$precision,  na.rm = TRUE),
        sd(rows_df$precision,    na.rm = TRUE),
        mean(rows_df$recall,     na.rm = TRUE),
        sd(rows_df$recall,       na.rm = TRUE),
        mean(rows_df$F1,         na.rm = TRUE),
        sd(rows_df$F1,           na.rm = TRUE),
        mean(rows_df$avg_degree, na.rm = TRUE)
      ))
    }
  }
}

# ── Combine and save ──────────────────────────────────────────────────────────
results_df <- do.call(rbind, all_rows)
saveRDS(results_df, "output/lambda_tuning_raw.rds")
write.csv(results_df, "output/lambda_tuning_raw.csv", row.names = FALSE)

# ── Summary: mean ± sd per (p, m, C) ─────────────────────────────────────────
summary_rows <- list()
for (p_val in p_values) {
  for (m_val in m_values) {
    for (C_val in C_grids[[as.character(p_val)]]) {
      sub <- results_df[results_df$p == p_val &
                        results_df$m == m_val &
                        results_df$C == C_val, ]
      summary_rows <- c(summary_rows, list(data.frame(
        p             = p_val,
        m             = m_val,
        C             = C_val,
        lambda_mean   = mean(sub$lambda,     na.rm = TRUE),
        k_exc_mean    = mean(sub$k_exc,      na.rm = TRUE),
        precision_mean = mean(sub$precision, na.rm = TRUE),
        precision_sd  = sd(sub$precision,    na.rm = TRUE),
        recall_mean   = mean(sub$recall,     na.rm = TRUE),
        recall_sd     = sd(sub$recall,       na.rm = TRUE),
        F1_mean       = mean(sub$F1,         na.rm = TRUE),
        F1_sd         = sd(sub$F1,           na.rm = TRUE),
        SHD_mean      = mean(sub$SHD,        na.rm = TRUE),
        SHD_sd        = sd(sub$SHD,          na.rm = TRUE),
        avg_degree    = mean(sub$avg_degree, na.rm = TRUE)
      )))
    }
  }
}
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, "output/lambda_tuning_summary.csv", row.names = FALSE)

# ── Optimal C per (p, m): highest mean skeleton F1 ───────────────────────────
cat("\n", paste(rep("=", 70), collapse = ""), "\n")
cat("OPTIMAL C SELECTION — highest mean skeleton F1\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat(sprintf("%-6s %-4s %-6s %-8s %-16s %-16s %-16s %-10s\n",
            "p", "m", "C*", "AvgDeg", "Precision", "Recall", "F1", "SHD"))
cat(paste(rep("-", 70), collapse = ""), "\n")

optimal_C <- list()
for (p_val in p_values) {
  for (m_val in m_values) {
    sub <- summary_df[summary_df$p == p_val & summary_df$m == m_val, ]
    best_idx <- which.max(sub$F1_mean)
    best     <- sub[best_idx, ]
    key      <- sprintf("p%d_m%d", p_val, m_val)
    optimal_C[[key]] <- best$C

    cat(sprintf("%-6d %-4d %-6.2f %-8.2f %-16s %-16s %-16s %-10s\n",
                p_val, m_val, best$C, best$avg_degree,
                sprintf("%.3f (%.3f)", best$precision_mean, best$precision_sd),
                sprintf("%.3f (%.3f)", best$recall_mean,    best$recall_sd),
                sprintf("%.3f (%.3f)", best$F1_mean,        best$F1_sd),
                sprintf("%.2f (%.2f)", best$SHD_mean,       best$SHD_sd)))
  }
}

# ── Full P/R/F1 curve per (p, m) for diagnostics ─────────────────────────────
cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("FULL C CURVES (for diagnostics — check P/R trade-off)\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

for (p_val in p_values) {
  for (m_val in m_values) {
    cat(sprintf("\np = %d, m = %d:\n", p_val, m_val))
    cat(sprintf("  %-6s %-8s %-12s %-12s %-12s\n",
                "C", "AvgDeg", "Precision", "Recall", "F1"))
    sub <- summary_df[summary_df$p == p_val & summary_df$m == m_val, ]
    sub <- sub[order(sub$C), ]
    for (i in seq_len(nrow(sub))) {
      cat(sprintf("  %-6.2f %-8.2f %-12s %-12s %-12s%s\n",
                  sub$C[i], sub$avg_degree[i],
                  sprintf("%.3f", sub$precision_mean[i]),
                  sprintf("%.3f", sub$recall_mean[i]),
                  sprintf("%.3f", sub$F1_mean[i]),
                  if (sub$C[i] == optimal_C[[sprintf("p%d_m%d", p_val, m_val)]]) " <-- optimal" else ""))
    }
  }
}

cat("\n")
cat(sprintf("Total time: %.2f min\n",
            as.numeric(difftime(Sys.time(), start_time, units = "mins"))))
cat("Files saved:\n")
cat("  output/lambda_tuning_raw.rds\n")
cat("  output/lambda_tuning_raw.csv\n")
cat("  output/lambda_tuning_summary.csv\n")
cat("Done.\n")