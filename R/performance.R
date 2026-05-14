# ==============================================================================
# Graph Evaluation Metrics
#
# Core:
#   evaluate_graph(true_adj, est_adj, conf_adj, orient_mask, skel_input)
# Helpers:
#   flatten_eval(eval_obj, method, stage, time, ...)
# ==============================================================================

#' Evaluate estimated graph against ground truth
#'
#' @param true_adj    p x p true DAG adjacency matrix
#' @param est_adj     p x p estimated adjacency matrix (DAG or skeleton-as-adj)
#' @param conf_adj    q x p confounder-to-node matrix (optional)
#' @param orient_mask p x p logical mask controlling which positions are included
#'                    in the directed evaluation:
#'                    - NULL (default): uses (true_adj | t(true_adj)), i.e. the
#'                      true skeleton. Directed metrics then measure orientation
#'                      quality in isolation — skeleton errors do NOT propagate
#'                      into FP_dag / FN_dag. This is the recommended setting
#'                      for comparing methods fairly.
#'                    - all-TRUE matrix: evaluates every (i,j) pair, so skeleton
#'                      false positives are counted as directed FPs.
#'                    NOTE: Never mix orient_mask choices when comparing methods.
#' @param skel_input  p x p binary skeleton matrix fed into the orientation step
#'                    (optional). If provided, enables pruning analysis:
#'                    - pruning$n_deleted       : edges in skel_input but not in est_dag
#'                    - pruning$true_deleted    : deleted edges that were true edges
#'                    - pruning$conf_deleted    : deleted edges that were confounding FPs
#'                    - pruning$other_deleted   : deleted edges that were other spurious
#'                    - pruning$true_del_frac   : true_deleted / n_deleted
#'                    - pruning$conf_del_frac   : conf_deleted / n_deleted
#'                    - pruning$pruning_precision: (n_deleted - true_deleted) / n_deleted
#'                      i.e. fraction of deleted edges that were spurious (higher = better)
#'
#' @return list(skeleton, directed, confounding, pruning, counts, summary)
evaluate_graph <- function(true_adj,
                           est_adj,
                           conf_adj    = NULL,
                           orient_mask = NULL,
                           skel_input  = NULL,
                           eps         = 1e-12) {

  # --- helpers ---
  to_logical_mat <- function(A) {
    A <- as.matrix(A)
    storage.mode(A) <- "numeric"
    A != 0
  }
  sym_skel         <- function(A) { A <- to_logical_mat(A); (A | t(A)) }
  diag0            <- function(A) { diag(A) <- FALSE; A }
  safe_div         <- function(a, b) ifelse(b > 0, a / b, NA_real_)
  count_undirected <- function(M) sum(M[upper.tri(M)])

  # --- sanitize ---
  true_adj <- diag0(to_logical_mat(true_adj))
  est_adj  <- diag0(to_logical_mat(est_adj))
  p <- nrow(true_adj)
  if (!all(dim(true_adj) == dim(est_adj)))
    stop("true_adj and est_adj must have same dimensions.")

  # --- skeleton metrics ---
  true_skel <- diag0(sym_skel(true_adj))
  est_skel  <- diag0(sym_skel(est_adj))

  TP_u <- count_undirected(true_skel & est_skel)
  FP_u <- count_undirected((!true_skel) & est_skel)
  FN_u <- count_undirected(true_skel & (!est_skel))

  prec_u   <- safe_div(TP_u, TP_u + FP_u)
  rec_u    <- safe_div(TP_u, TP_u + FN_u)
  f1_u     <- ifelse(is.na(prec_u) | is.na(rec_u) | (prec_u + rec_u) == 0,
                     NA_real_, 2 * prec_u * rec_u / (prec_u + rec_u))
  SHD_skel <- FP_u + FN_u

  # --- directed metrics ---
  if (is.null(orient_mask)) {
    orient_mask <- (true_adj | t(true_adj))
  } else {
    orient_mask <- diag0(to_logical_mat(orient_mask))
  }

  true_dir <- true_adj & orient_mask
  est_dir  <- est_adj  & orient_mask

  TP_d <- sum(true_dir & est_dir)
  FP_d <- sum((!true_dir) & est_dir)
  FN_d <- sum(true_dir & (!est_dir))

  prec_d     <- safe_div(TP_d, TP_d + FP_d)
  rec_d      <- safe_div(TP_d, TP_d + FN_d)
  f1_d       <- ifelse(is.na(prec_d) | is.na(rec_d) | (prec_d + rec_d) == 0,
                       NA_real_, 2 * prec_d * rec_d / (prec_d + rec_d))
  orient_acc <- safe_div(TP_d, sum(true_dir))
  SHD_dir    <- FP_d + FN_d

  # --- confounding-induced FP ---
  confounding_FP_u      <- NA_real_
  confounding_FP_u_frac <- NA_real_
  share_U_mat           <- NULL

  if (!is.null(conf_adj)) {
    conf_adj    <- to_logical_mat(conf_adj)
    if (ncol(conf_adj) != p) stop("conf_adj must have p columns.")
    share_U_mat            <- (t(conf_adj) %*% conf_adj) > 0
    diag(share_U_mat)      <- FALSE
    conf_false_u           <- est_skel & (!true_skel) & share_U_mat
    confounding_FP_u       <- count_undirected(conf_false_u)
    confounding_FP_u_frac  <- safe_div(confounding_FP_u, FP_u)
  }

  # --- pruning analysis ---
  # Compares skel_input (skeleton fed to orientation) vs est_skel (DAG skeleton).
  # Deleted edges = in skel_input but not in est_skel.
  # Classifies deleted edges as: true edges / confounding spurious / other spurious.
  # pruning_precision = fraction of deleted edges that were spurious (not true).
  # High pruning_precision means the algorithm is deleting the right edges.
  pruning <- list(
    n_deleted          = NA_real_,
    true_deleted       = NA_real_,
    conf_deleted       = NA_real_,
    other_deleted      = NA_real_,
    true_del_frac      = NA_real_,
    conf_del_frac      = NA_real_,
    pruning_precision  = NA_real_
  )

  if (!is.null(skel_input)) {
    skel_in   <- diag0(sym_skel(to_logical_mat(skel_input)))
    deleted   <- skel_in & (!est_skel)
    n_deleted <- count_undirected(deleted)

    true_deleted <- count_undirected(deleted & true_skel)

    conf_deleted <- if (!is.null(share_U_mat)) {
      conf_spur_in <- skel_in & (!true_skel) & share_U_mat
      count_undirected(deleted & conf_spur_in)
    } else {
      NA_real_
    }

    other_deleted <- if (!is.na(conf_deleted)) {
      n_deleted - true_deleted - conf_deleted
    } else {
      n_deleted - true_deleted
    }

    pruning <- list(
      n_deleted         = n_deleted,
      true_deleted      = true_deleted,
      conf_deleted      = conf_deleted,
      other_deleted     = other_deleted,
      true_del_frac     = safe_div(true_deleted,  n_deleted),
      conf_del_frac     = safe_div(conf_deleted,  n_deleted),
      pruning_precision = safe_div(n_deleted - true_deleted, n_deleted)
    )
  }

  # --- summary data.frame ---
  summary <- data.frame(
    metric = c(
      "TP_skeleton", "FP_skeleton", "FN_skeleton",
      "precision_skeleton", "recall_skeleton", "F1_skeleton", "SHD_skeleton",
      "TP_dag", "FP_dag", "FN_dag",
      "precision_dag", "recall_dag", "F1_dag",
      "orientation_accuracy", "SHD_dag",
      "confounding_FP_skeleton", "confounding_FP_frac",
      "pruning_n_deleted", "pruning_true_frac",
      "pruning_conf_frac", "pruning_precision"
    ),
    value = c(
      TP_u, FP_u, FN_u,
      prec_u, rec_u, f1_u, SHD_skel,
      TP_d, FP_d, FN_d,
      prec_d, rec_d, f1_d,
      orient_acc, SHD_dir,
      confounding_FP_u, confounding_FP_u_frac,
      pruning$n_deleted, pruning$true_del_frac,
      pruning$conf_del_frac, pruning$pruning_precision
    )
  )

  list(
    skeleton    = list(precision = prec_u, recall = rec_u,
                       F1 = f1_u, SHD = SHD_skel),
    directed    = list(precision = prec_d, recall = rec_d, F1 = f1_d,
                       orientation_accuracy = orient_acc, SHD = SHD_dir),
    confounding = list(FP = confounding_FP_u, FP_frac = confounding_FP_u_frac),
    pruning     = pruning,
    counts      = list(TP_skel = TP_u, FP_skel = FP_u, FN_skel = FN_u,
                       TP_dag  = TP_d, FP_dag  = FP_d, FN_dag  = FN_d),
    summary     = summary
  )
}


#' Flatten evaluate_graph output into one-row data.frame
flatten_eval <- function(eval_obj, method, stage, time,
                         n = NA_integer_, p = NA_integer_, m = NA_integer_,
                         conf_s = NA_integer_, run_id = NA_integer_,
                         s_filter = NULL) {
  df <- data.frame(
    method               = method,
    stage                = stage,
    n                    = n,
    p                    = p,
    m                    = m,
    conf_s               = conf_s,
    run_id               = run_id,
    precision_skeleton   = eval_obj$skeleton$precision,
    recall_skeleton      = eval_obj$skeleton$recall,
    F1_skeleton          = eval_obj$skeleton$F1,
    SHD_skeleton         = eval_obj$skeleton$SHD,
    precision_dag        = eval_obj$directed$precision,
    recall_dag           = eval_obj$directed$recall,
    F1_dag               = eval_obj$directed$F1,
    orientation_accuracy = eval_obj$directed$orientation_accuracy,
    SHD_dag              = eval_obj$directed$SHD,
    time                 = time,
    pruning_n_deleted    = eval_obj$pruning$n_deleted,
    pruning_true_frac    = eval_obj$pruning$true_del_frac,
    pruning_conf_frac    = eval_obj$pruning$conf_del_frac,
    pruning_precision    = eval_obj$pruning$pruning_precision,
    stringsAsFactors     = FALSE
  )

  if (!is.null(s_filter)) {
    df$total_filtered_by_s <- s_filter$total
    df$spurious_filtered   <- s_filter$spurious
    df$true_filtered       <- s_filter$true_filtered
    df$filter_precision    <- s_filter$precision
  } else {
    df$total_filtered_by_s <- NA
    df$spurious_filtered   <- NA
    df$true_filtered       <- NA
    df$filter_precision    <- NA
  }

  df
}
