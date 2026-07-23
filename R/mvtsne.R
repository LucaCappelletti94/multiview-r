# MV-tSNE by log-linear opinion pooling of per-view t-SNE affinities.
#
# Corrected port matching the fixed Python multiview package: the reference
# weighted views by maximizing (not minimizing) their divergence from the pool,
# so the noisiest view dominated, and whitening flattened the variances the
# affinity kernel needs. Fixed with inverse-divergence weights and plain PCA.



#' Multiview tSNE using an expert opinion pooling on the input probability matrices
#'
#' Given a list of input views and other parameters, \code{mvtsne} computes a neighbouring probability matrix
#' for each input view, combines them into a single consensus matrix with a weighted log-linear opinion pool
#' (views far from the consensus are down-weighted), and applies the pooled probability matrix as input to the
#' standard tSNE procedure, where the probability matrix of the output space is fit to the pooled probability
#' matrix using Kullback-Liebler divergence.
#'
#' @param X A list of R matrices or "dist" objects, where each matrix/dist is one of the views of the dataset.
#' @param k The desired dimension of the resulting embedding.
#' @param initial_dims Number of dimensions to use in the reduction method.
#' @param perplexity This perplexity parameter is roughly equivalent to the optimal number of neighbours.
#' @param max_iter Maximum number of iterations to perform.
#' @param min_cost The minimum cost value (error) to stop iterations.
#' @param epoch_callback A callback function to be called after each epoch (which is a number of iterations controlled
#'                       parameter \code{epoch}, see next).
#' @param whiten A boolean value indicating whether feature matrices are pre-reduced to \code{initial_dims}
#'               components with PCA before computing affinities.
#' @param epoch The number of iterations between update messages.
#'
#' @return A list with two elements: \code{embedding} with the k-dimensional embedding of the input samples, and
#'         \code{weights} with the weights associated to each input data view.
#'
#' @note All input views must have the same number of samples (rows).
#'
#' @examples
#' m1 <- iris[, 1:2]
#' m2 <- iris[, 3:4]
#' mvtsne(list(m1, m2), k = 2)
#'
#' @export
mvtsne <- function(X, k = 2, initial_dims = 30, perplexity = 30, max_iter = 1000, min_cost = 0, epoch_callback = NULL, whiten = TRUE, epoch = 100)
{
    pooling   <- find.pooling(X, initial_dims = initial_dims, perplexity = perplexity, whiten = whiten)

    embedding <- tsne.p(pooling$P, k = k, max_iter = max_iter, min_cost = min_cost,
                        epoch_callback = epoch_callback, epoch = epoch)

    return(list(embedding = embedding, weights = pooling$weights))
}



# Normalized weighted geometric pool of the n x n x nviews stack, in log space.
log.linear.pool <- function(P, weights, eps = 2^(-52))
{
  nviews     <- dim(P)[3]
  log.pooled <- matrix(0, dim(P)[1], dim(P)[2])
  for (i in 1:nviews)
    log.pooled <- log.pooled + weights[i] * log(P[, , i])
  log.pooled <- log.pooled - max(log.pooled)
  pooled     <- exp(log.pooled)
  pooled     <- pooled / sum(pooled)
  pmax(pooled, eps)
}


# Pooled affinity matrix and per-view weights: each view becomes a symmetric
# normalized affinity, weighted inversely to its total KL divergence from the rest.
find.pooling <- function(X, initial_dims = 30, perplexity = 30, whiten = TRUE)
{
  nviews <- length(X)
  eps    <- 2^(-52) # typical machine precision

  # Symmetric normalized affinity of each view, stacked as n x n x nviews.
  P <- NULL
  for (i in 1:nviews)
  {
    if (inherits(X[[i]], "dist")) {
      cond <- .x2p(X[[i]], perplexity, 1e-05, is.distance = TRUE)$P
    } else {
      Xi <- as.matrix(X[[i]])
      if (whiten)
        Xi <- .pca(Xi, n.comp = min(initial_dims, ncol(Xi)))
      cond <- .x2p(Xi, perplexity, 1e-05)$P
    }
    joint <- cond + t(cond)
    joint <- joint / sum(joint)
    joint[joint < eps] <- eps
    if (is.null(P)) {
      n <- nrow(joint)
      P <- array(0, dim = c(n, n, nviews))
    }
    P[, , i] <- joint
  }

  # Pairwise symmetric KL divergence between views.
  kl.ps <- matrix(0, nrow = nviews, ncol = nviews)
  if (nviews > 1)
    for (i in 1:(nviews - 1))
      for (j in (i + 1):nviews) {
        d <- 0.5 * (sum(P[, , i] * log(P[, , i] / P[, , j])) +
                    sum(P[, , j] * log(P[, , j] / P[, , i])))
        kl.ps[i, j] <- d
        kl.ps[j, i] <- d
      }

  # Weight each view inversely to its divergence from the rest (uniform when
  # the views agree or there is only one).
  spread <- rowSums(kl.ps)
  if (nviews == 1 || all(spread <= eps)) {
    weights <- rep(1, nviews)
  } else {
    weights <- 1 / (spread + eps)
  }
  weights <- weights / sum(weights)

  pooled <- log.linear.pool(P, weights, eps)

  # Divergence of each view from the pooled matrix (diagnostic).
  kl.central <- sapply(1:nviews, function(i) sum(P[, , i] * log(P[, , i] / pooled)))

  return(list(P = pooled, weights = weights, kl.interps = kl.ps, kl.central = kl.central))
}


# tSNE on affinity matrix P: minimizes KL(P || Q) with a Student-t Q by gradient
# descent with adaptive gains, momentum and early exaggeration. P normalized internally.
tsne.p <- function(P, k = 2, max_iter = 1000, min_cost = 0, epoch_callback = NULL, epoch = 100,
                   eta = 500, initial_momentum = 0.5, final_momentum = 0.8, mom_switch_iter = 250,
                   min_gain = 0.01, exaggeration = 4, exaggeration_iter = 100)
{
  P   <- as.matrix(P)
  n   <- nrow(P)
  eps <- 2^(-52) # typical machine precision

  diag(P) <- 0
  P <- P + t(P)
  P <- P / sum(P)
  P[P < eps] <- eps
  P <- P * exaggeration # early exaggeration

  ydata <- matrix(rnorm(n * k), n, k) * 1e-4
  incs  <- matrix(0, n, k)
  gains <- matrix(1, n, k)

  for (iter in 1:max_iter) {
    sum_ydata <- rowSums(ydata^2)
    num <- 1 / (1 + outer(sum_ydata, sum_ydata, "+") - 2 * (ydata %*% t(ydata)))
    diag(num) <- 0
    if (any(is.nan(num))) message("NaN in grad. descent")
    Q <- num / sum(num)
    Q[Q < eps] <- eps

    # KL gradient: 4 * (diag(rowsum(L)) - L) %*% Y, with L = (P - Q) * num.
    L     <- (P - Q) * num
    grads <- 4 * ((diag(rowSums(L)) - L) %*% ydata)

    gains <- ifelse(sign(grads) != sign(incs), gains + 0.2, gains * 0.8)
    gains[gains < min_gain] <- min_gain

    momentum <- if (iter < mom_switch_iter) initial_momentum else final_momentum
    incs  <- momentum * incs - eta * (gains * grads)
    ydata <- ydata + incs
    ydata <- sweep(ydata, 2, colMeans(ydata))

    if (iter == exaggeration_iter) P <- P / exaggeration

    if (!is.null(epoch_callback) && iter %% epoch == 0) epoch_callback(ydata)

    if (min_cost > 0 && iter %% epoch == 0) {
      # Normalize so the cost is a proper KL even during exaggeration.
      P.norm <- P / sum(P)
      cost   <- sum(P.norm * log(P.norm / Q))
      if (cost < min_cost) break
    }
  }

  ydata
}
