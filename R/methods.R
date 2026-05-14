# ==============================================================================
# Method Implementation: S3ME
#
# Function:
#   run_s3me(X, S, ...) — proposed method (skeleton + greedy orientation)
#
# Returns:
#   list(skel_bin, dag, time)
#
# Dependencies:
#   source("R/skeleton.R")
#   source("R/orientation.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(glmnet)
  library(igraph)
})

# ==============================================================================
# S3ME (Proposed)
# Skeleton: nodewise extremal LASSO with proxy S (unpenalized)
# Orientation: greedy tail DAG (max-linear BIC)
# ==============================================================================
run_s3me <- function(X, S = NULL,
                     deg_cap    = 10,      # max degree in skeleton
                     indeg_cap  = 10,      # max in-degree in orientation
                     score_type = "bic",
                     verbose    = FALSE,
                     P = NULL,  # proxy matrix (optional)
                     ...) {
  start_time <- Sys.time()

  n <- nrow(X)
  p <- ncol(X)

  # --- Tail preprocessing (using preprocess_tail) ---
  # q_conf = 1 - n^0.7 / n
  q_conf <- 1 - (n^0.7) / n

  tail_obj  <- preprocess_tail(X, q_conf = q_conf, P = P)
  Z         <- tail_obj$Z
  S_mat     <- if (!is.null(tail_obj$S)) tail_obj$S else S

  k_exc <- nrow(Z)

  if (k_exc < 10) {
    warning("run_s3me: fewer than 10 tail observations, returning empty graph.")
    return(list(skel_bin = matrix(0, p, p), dag = matrix(0, p, p), time = 0))
  }

  # --- Skeleton ---
  # Uses run_skeleton() from R/skeleton.R
  skel_result <- run_skeleton(Z, S = S_mat, deg_cap = deg_cap, ...)
  skel_bin    <- skel_result$skel_bin

  # --- Orientation ---
  # Uses greedy_tail_dag() from R/orientation.R
  res <- greedy_tail_dag(
    Z          = Z,
    S          = S_mat,
    W          = NULL,
    cand       = (skel_bin == 1),
    score_type = score_type,
    indeg_cap  = indeg_cap,
    verbose    = verbose,
    ...
  )

  list(
    skel_bin = skel_bin,
    dag      = res$adj * 1,
    time     = as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  )
}
