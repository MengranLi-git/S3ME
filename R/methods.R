# ==============================================================================
# Method Implementations: Extremal Causal Discovery
#
# Functions:
#   run_s3me(X, S, ...)      — proposed method (skeleton + greedy orientation)
#   run_eglasso(X, ...)      — Engelke et al. EGlasso baseline
#   run_emst(X, ...)         — Engelke & Volgushev EMST baseline
#
# Each function returns:
#   list(skel_bin, dag, time)
#
# Dependencies:
#   source("R/skeleton.R")
#   source("R/orientation.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(glmnet)
  library(igraph)
  # library(graphicalExtremes)  # Commented out: not needed for run_s3me
})

# ==============================================================================
# Method 1: S3ME (Proposed)
# Skeleton: nodewise extremal LASSO with proxy S (unpenalized)
# Orientation: greedy tail DAG (WLS + BIC)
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

# ==============================================================================
# Method 2: EGlasso (Engelke et al.)
# Undirected skeleton only, no orientation
# ==============================================================================
run_eglasso <- function(X, q_thresh = 0.85, n_lambda = 20, ...) {
  start_time  <- Sys.time()
  p           <- ncol(X)
  lambda_seq  <- exp(seq(log(0.01), log(0.8), length.out = n_lambda))
  
  fit <- tryCatch({
    graphicalExtremes::eglearn(data = X, p = q_thresh,
                               rholist = lambda_seq, reg_method = "glasso", ...)
  }, error = function(e) {
    warning("run_eglasso: ", e$message)
    NULL
  })
  
  if (is.null(fit) || length(fit$graph) == 0) {
    return(list(skel_bin = matrix(0, p, p), dag = matrix(0, p, p),
                time = as.numeric(difftime(Sys.time(), start_time, units = "secs"))))
  }
  
  idx <- which.min(fit$bic)
  if (length(idx) == 0 || is.na(idx)) idx <- ceiling(n_lambda / 2)
  if (idx > length(fit$graph))         idx <- length(fit$graph)
  
  skel_bin <- as.matrix(fit$graph[[idx]]) * 1
  
  list(
    skel_bin = skel_bin,
    dag      = matrix(0, p, p),
    time     = as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  )
}

# ==============================================================================
# Method 3: EMST (Engelke & Volgushev)
# Undirected skeleton only, no orientation
# ==============================================================================
run_emst <- function(X, q_thresh = 0.85, ...) {
  start_time <- Sys.time()
  p          <- ncol(X)
  
  fit <- tryCatch({
    graphicalExtremes::emst(data = X, p = q_thresh, ...)
  }, error = function(e) {
    warning("run_emst: ", e$message)
    NULL
  })
  
  if (is.null(fit)) {
    return(list(skel_bin = matrix(0, p, p), dag = matrix(0, p, p),
                time = as.numeric(difftime(Sys.time(), start_time, units = "secs"))))
  }
  
  skel_bin <- as.matrix(igraph::as_adjacency_matrix(fit$graph)) * 1
  
  list(
    skel_bin = skel_bin,
    dag      = matrix(0, p, p),
    time     = as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  )
}