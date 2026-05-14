#!/usr/bin/env Rscript

# ==============================================================================
# CSD (Causal discovery via Scalings in DAG) - Krali Method
# Based on: https://github.com/MarioKrali/Causal-analysis-of-extreme-risk-in-a-network-of-industry-portfolios
#
# NOTE on ordering direction:
#   causord_eps_a returns I in leaf->root order (last element = root).
#   We reverse it to get root->leaf, so ordering[1] = root, ordering[end] = leaf.
#   Edges point from lower position (closer to root) to higher position (closer to leaf).
# ==============================================================================

library(matrixStats)

# Standardise to Fréchet margins (data: rows = dimensions, cols = observations)
margins_to_frechet <- function(x) {
  n <- dim(x)[2]
  d <- dim(x)[1]
  m <- matrix(0, nrow = d, ncol = n)
  for (i in 1:d) {
    m2   <- ecdf(x[i, ])
    m[i, ] <- (-log(pmin(n/(n+1) * m2(x[i, ]))))^(-1/2)
  }
  return(m)
}

# Computes squared angular components
omega_A <- function(x, k) {
  c_sum <- colSums(rbind(x, 0)^2)
  I <- which(c_sum >= sort(c_sum, TRUE)[k])
  w <- apply(rbind(x, 0)[, I], 2, function(x) x^2/sum(x^2))
  return(w)
}

# Computes scaling of maximum M_I
sigma_M_I <- function(x, I, k) {
  y <- omega_A(x[I, ], k)
  m <- ifelse(min(I) < 0, length(y[,1]) - 1, length(I))
  p <- m * mean(apply(rbind(y, -1), 2, function(x) max(x)))
  return(p)
}

# Max-weighted path pruning
mwp_gr_eps <- function(P_orig, eps) {
  P <- P_orig
  d <- dim(P)[1]
  midpath <- rep(0, d)
  for (m in 1:d) {
    for (i in c(1:d)[-m]) {
      midpath <- rep(0, d)
      for (k in c(1:d)[-c(i, m)]) {
        midpath[k] <- ifelse((P_orig[i, k] * P_orig[k, m]) > 0,
                            P_orig[i, k] * P_orig[k, m] / P_orig[k, k], 0)
      }
      if ((max(midpath, na.rm = TRUE) + eps) >= P_orig[i, m]) {
        P[i, m] <- 0
      } else {
        P[i, m] <- P_orig[i, m]
      }
    }
  }
  return(P)
}

# Computes omega for causal ordering
omega_caus_order <- function(x, k) {
  y  <- colSums(x^2)
  so <- sort(y, TRUE)[k]
  ind <- which(y >= so)
  w  <- (abs(x)^2 / y[col(x)])[, ind]
  return(w)
}

# Computes scaling sigma_M
sigma_M <- function(x, k) {
  y <- omega_caus_order(x, k)
  p <- 2 * sum(colMaxs(y)) / k
  return(p)
}

# Pairwise sigma difference
pair_sigma_diff <- function(z, a, k) {
  v <- sigma_M(rbind(z), k)
  q <- (1 + a^2)/2 * sigma_M(c(a, 1) * z, k) - v - (a^2 - 1)
  return(q)
}

# Sigma difference for partial rescaling
sigma_i_aj_aI_diff <- function(x, ijI, k, a) {
  y      <- rbind(x[ijI[1], ], a * x[ijI[-1], ])
  d      <- dim(y)[1]
  dim_jI <- length(ijI) - 1
  dim_i  <- d - dim_jI
  y      <- omega_caus_order(y, k)
  y3     <- rbind(y[1, ], y[-1, ] / a^2)
  mass   <- (dim_i + a^2 * dim_jI)
  p      <- mass * sum(colMaxs(y)) / k
  ycm    <- colMaxs(y3[-1, , drop = FALSE])
  pdif   <- p - mass * sum(colMaxs(rbind(y3[1, ], ycm))) / k - (a^2 - 1) * (mass) * sum(ycm) / k
  return(pdif)
}

# Main causal ordering algorithm
# Returns I in leaf->root order (original code convention)
causord_eps_a <- function(x, a, k, eps) {
  d    <- dim(x)[1]
  Delta <- matrix(0, d, d)
  generations <- list()

  for (i in 1:d) {
    for (j in 1:d) {
      Delta[j, i] <- pair_sigma_diff(x[c(i, j), ], a, k)
      Delta[i, i] <- Inf
    }
  }

  Delta_col_Min <- apply(Delta, 2, function(x) min(x))
  id <- which(abs(Delta_col_Min - max(Delta_col_Min)) <= abs(eps * max(Delta_col_Min)))

  if (length(id) > 1) {
    id <- id[sort(Delta_col_Min[id], decreasing = FALSE, index.return = TRUE)$ix]
  }

  generations[[1]] <- id
  g <- 2

  while (sum(id > 0) <= (d - 2)) {
    id1   <- id
    Delta <- matrix(0, d, d)
    for (i in c(1:d)[-id]) {
      for (j in c(1:d)[-id]) {
        Delta[i, j] <- sigma_i_aj_aI_diff(x, c(i, j, id), k, a)
      }
      Delta[i, i] <- Inf
    }
    Delta[id, ] <- Inf
    Delta[, id] <- Inf

    Delta_col_Min2 <- apply(Delta, 2, function(x) min(x))
    Delta_col_Min3 <- apply(Delta[c(1:d)[-id], c(1:d)[-id], drop = FALSE], 2, function(x) min(x))

    id <- which(abs(Delta_col_Min2 - max(Delta_col_Min3)) <= eps * abs(max(Delta_col_Min3)))

    if (length(id) > 1) {
      id <- c(id[sort(Delta_col_Min2[id], decreasing = FALSE, index.return = TRUE)$ix], id1)
    } else {
      id <- c(id, id1)
    }
    generations[[g]] <- id[-which(id %in% id1)]
    g <- g + 1
  }
  generations[[g]] <- c(1:d)[-which(c(1:d) %in% id)]

  # Original code convention: leaf->root (last element is root)
  id <- c(c(1:d)[-which(c(1:d) %in% id)], id)

  output <- list(id, generations)
  names(output) <- c("I", "generations")
  return(output)
}

# Wrapper function for our experiment framework
run_csd <- function(X, k = floor(nrow(X)^0.7), a = 1, eps = 0.1, skeleton = NULL, ...) {
  start_time <- Sys.time()

  n <- nrow(X)
  p <- ncol(X)

  tryCatch({
    # Transpose X to match expected format (rows = dimensions, cols = observations)
    X_frechet <- margins_to_frechet(t(X))

    # Compute causal ordering (returns leaf->root order)
    caus_order <- causord_eps_a(X_frechet, a = a, k = k, eps = eps)

    # Reverse to root->leaf: ordering[1] = root, ordering[p] = leaf
    # Edges point from lower position (root-side) to higher position (leaf-side)
    ordering <- rev(caus_order$I)

    # pos[i] = position of node i in root->leaf ordering
    # smaller pos = closer to root = ancestor
    pos <- match(1:p, ordering)

    dag <- matrix(0, p, p)

    if (!is.null(skeleton)) {
      # Orient skeleton edges using causal ordering:
      # node with smaller pos is the ancestor => edge points from it to the other
      for (i in 1:(p-1)) {
        for (j in (i+1):p) {
          if (skeleton[i, j] == 1 || skeleton[j, i] == 1) {
            if (pos[i] < pos[j]) {
              dag[i, j] <- 1  # i is ancestor -> i -> j
            } else {
              dag[j, i] <- 1  # j is ancestor -> j -> i
            }
          }
        }
      }
      skel_bin <- skeleton

    } else {
      # Super-DAG: fully-connected DAG based on ordering
      # ordering[i] -> ordering[j] for all i < j (root to leaf)
      for (i in 1:(length(ordering) - 1)) {
        for (j in (i + 1):length(ordering)) {
          dag[ordering[i], ordering[j]] <- 1  # ancestor -> descendant
        }
      }
      skel_bin <- (dag + t(dag)) > 0
    }

    runtime <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

    list(
      skel_bin = skel_bin * 1,
      dag      = dag * 1,
      time     = runtime,
      ordering = ordering   # now in root->leaf order
    )

  }, error = function(e) {
    warning("run_csd: ", e$message)
    return(list(
      skel_bin = matrix(0, p, p),
      dag      = matrix(0, p, p),
      time     = 0,
      error    = e$message
    ))
  })
}