#!/usr/bin/env Rscript

# ==============================================================================
# EASE (Extremal PC) Wrapper
#
# EASE returns causal ordering. If skeleton is provided, orient skeleton edges
# based on ordering. Otherwise, return fully-connected Super-DAG.
# ==============================================================================

library(causalXtreme)

run_ease <- function(X, k = floor(nrow(X)^0.4), both_tails = TRUE, skeleton = NULL, ...) {
  start_time <- Sys.time()

  n <- nrow(X)
  p <- ncol(X)

  # Run EASE
  ordering <- tryCatch({
    ease(dat = X, k = k, both_tails = both_tails, ...)
  }, error = function(e) {
    warning("run_ease: ", e$message)
    return(NULL)
  })

  if (is.null(ordering)) {
    return(list(
      skel_bin = matrix(0, p, p),
      dag = matrix(0, p, p),
      time = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
      error = "EASE failed"
    ))
  }

  # Get position of each node in ordering
  pos <- match(1:p, ordering)  # position of each node in ordering

  # Build DAG based on skeleton or Super-DAG
  dag <- matrix(0, p, p)

  if (!is.null(skeleton)) {
    # Orient skeleton edges based on ordering
    # For each undirected edge (i, j) in skeleton:
    #   if pos[i] < pos[j], add i -> j
    #   else add j -> i
    for (i in 1:(p-1)) {
      for (j in (i+1):p) {
        if (skeleton[i, j] == 1 || skeleton[j, i] == 1) {
          if (pos[i] < pos[j]) {
            dag[i, j] <- 1  # i -> j
          } else {
            dag[j, i] <- 1  # j -> i
          }
        }
      }
    }
    skel_bin <- skeleton
  } else {
    # Super-DAG: if pos[j] < pos[i], add edge j -> i
    for (i in 1:p) {
      for (j in 1:p) {
        if (i != j && pos[j] < pos[i]) {
          dag[j, i] <- 1  # j -> i
        }
      }
    }
    # Skeleton is undirected version
    skel_bin <- pmax(dag, t(dag))
  }

  list(
    skel_bin = skel_bin,
    dag = dag,
    time = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
    ordering = ordering
  )
}
