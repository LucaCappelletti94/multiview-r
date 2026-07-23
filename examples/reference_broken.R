# Original (broken) mvtsne reference, verbatim from the pre-fix package bar one
# R 4.x shim (inherits() for class(x) == "dist"). Kept only to reproduce the
# regression in the before/after comparison. Entry point: mvtsne.broken().

.Hbeta.ref <- function(D, beta) {
  P <- exp(-D * beta)
  sumP <- sum(P)
  if (sumP == 0) {
    H <- 0
    P <- D * 0
  } else {
    H <- log(sumP) + beta * sum(D %*% P) / sumP
    P <- P / sumP
  }
  list(H = H, P = P)
}

.x2p.ref <- function(X, perplexity = 15, tol = 1e-5) {
  if (inherits(X, "dist")) {          # shim: was class(X) == "dist"
    D <- X
    n <- attr(D, "Size")
  } else {
    D <- dist(X)
    n <- attr(D, "Size")
  }
  D <- as.matrix(D)
  P <- matrix(0, n, n)
  beta <- rep(1, n)
  logU <- log(perplexity)
  for (i in 1:n) {
    betamin <- -Inf
    betamax <- Inf
    Di <- D[i, -i]
    hbeta <- .Hbeta.ref(Di, beta[i])
    H <- hbeta$H
    thisP <- hbeta$P
    Hdiff <- H - logU
    tries <- 0
    while (abs(Hdiff) > tol && tries < 50) {
      if (Hdiff > 0) {
        betamin <- beta[i]
        if (is.infinite(betamax)) beta[i] <- beta[i] * 2
        else beta[i] <- (beta[i] + betamax) / 2
      } else {
        betamax <- beta[i]
        if (is.infinite(betamin)) beta[i] <- beta[i] / 2
        else beta[i] <- (beta[i] + betamin) / 2
      }
      hbeta <- .Hbeta.ref(Di, beta[i])
      H <- hbeta$H
      thisP <- hbeta$P
      Hdiff <- H - logU
      tries <- tries + 1
    }
    P[i, -i] <- thisP
  }
  list(P = P, beta = beta)
}

.whiten.ref <- function(X, row.norm = FALSE, n.comp = ncol(X)) {
  n.comp
  n <- nrow(X)
  p <- ncol(X)
  X <- scale(X, scale = FALSE)
  X <- if (row.norm) t(scale(X, scale = row.norm)) else t(X)
  V <- X %*% t(X) / n
  s <- La.svd(V)
  D <- diag(c(1 / sqrt(s$d)))
  K <- D %*% t(s$u)
  K <- matrix(K[1:n.comp, ], n.comp, p)
  t(K %*% X)
}

find.pooling.ref <- function(X, initial_dims = 30, perplexity = 30, whiten = TRUE) {
  nviews <- length(X)
  eps <- 2^(-52)

  for (i in 1:nviews) {
    if (inherits(X[[i]], "dist")) {
      n <- attr(X[[i]], "Size")
    } else {
      X[[i]] <- as.matrix(X[[i]])
      X[[i]] <- X[[i]] - min(X[[i]])
      X[[i]] <- X[[i]] / max(X[[i]])
      initial_dims <- min(initial_dims, ncol(X[[i]]))
      if (whiten) X[[i]] <- .whiten.ref(as.matrix(X[[i]]), n.comp = initial_dims)
      n <- nrow(X[[i]])
    }
  }

  P <- array(0, dim = c(n, n, nviews))
  for (i in 1:nviews) {
    P[, , i] <- .x2p.ref(X[[i]], perplexity, 1e-05)$P
    P[, , i] <- 0.5 * (P[, , i] + t(P[, , i]))
    P[, , i][P[, , i] < eps] <- eps
    P[, , i] <- P[, , i] / sum(P[, , i])
  }

  log.linear.pooling <- function(P, weights) {
    P.exp.w <- sweep(P, 3, weights, FUN = "^")
    pooled <- apply(P.exp.w, c(1, 2), prod)
    reg.const <- 1 / sum(pooled)
    pooled <- pooled * reg.const
    list(pooled = pooled, reg.const = reg.const)
  }

  objective.log.linear <- function(weights) {
    pooling <- log.linear.pooling(P, weights)
    kls <- apply(P, 3, function(q.i) entropy::KL.plugin(pooling$pooled, q.i))
    payoff <- sum(kls * weights)
    penalty <- abs(1 - sum(weights))
    goal <- payoff + penalty
    return(-goal)
  }

  gradient.log.linear <- function(weights) {
    pooling <- log.linear.pooling(P, weights)
    log.pooling <- log(pooling$pooled)
    sapply(1:nviews, function(v) sum(weights[v] * log.pooling / P[, , v]))
  }

  opt <- stats::optim(runif(nviews), objective.log.linear, gradient.log.linear,
                      method = "L-BFGS-B", lower = rep(0, nviews), upper = rep(1, nviews))

  pooled.log <- log.linear.pooling(P, opt$par)$pooled

  list(P = pooled.log, weights = opt$par)
}

tsne.p.ref <- function(P, k = 2, max_iter = 1000, min_cost = 0, epoch = 100) {
  n <- nrow(P)
  momentum <- 0.5
  final_momentum <- 0.8
  mom_switch_iter <- 250
  epsilon <- 500
  min_gain <- 0.01
  initial_P_gain <- 4
  eps <- 2^(-52)

  ydata <- matrix(rnorm(k * n), n)
  P <- P * initial_P_gain
  grads <- matrix(0, nrow(ydata), ncol(ydata))
  incs <- matrix(0, nrow(ydata), ncol(ydata))
  gains <- matrix(1, nrow(ydata), ncol(ydata))

  for (iter in 1:max_iter) {
    sum_ydata <- apply(ydata^2, 1, sum)
    num <- 1 / (1 + sum_ydata + sweep(-2 * ydata %*% t(ydata), 2, -t(sum_ydata)))
    diag(num) <- 0
    Q <- num / sum(num)
    Q[Q < eps] <- eps
    stiffnesses <- 4 * (P - Q) * num
    for (i in 1:n) {
      grads[i, ] <- apply(sweep(-ydata, 2, -ydata[i, ]) * stiffnesses[, i], 2, sum)
    }
    gains <- ((gains + 0.2) * abs(sign(grads) != sign(incs)) +
              gains * 0.8 * abs(sign(grads) == sign(incs)))
    gains[gains < min_gain] <- min_gain
    incs <- momentum * incs - epsilon * (gains * grads)
    ydata <- ydata + incs
    ydata <- sweep(ydata, 2, apply(ydata, 2, mean))
    if (iter == mom_switch_iter) momentum <- final_momentum
    if (iter == 100) P <- P / 4
  }
  ydata
}

# Broken mvtsne: reference pipeline end to end.
mvtsne.broken <- function(X, k = 2, initial_dims = 30, perplexity = 30, max_iter = 1000, whiten = TRUE) {
  pooling <- find.pooling.ref(X, initial_dims = initial_dims, perplexity = perplexity, whiten = whiten)
  embedding <- tsne.p.ref(pooling$P, k = k, max_iter = max_iter)
  list(embedding = embedding, weights = pooling$weights)
}
