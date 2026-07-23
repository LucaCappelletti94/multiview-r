.Hbeta <-
function(D, beta){
	P = exp(-D * beta)
	sumP = sum(P)
	if (sumP == 0){
		H = 0
		P = D * 0
	} else {
		H = log(sumP) + beta * sum(D %*% P) /sumP
		P = P/sumP
	}
	r = {}
	r$H = H
	r$P = P
	r
}

.x2p <-
function(X, perplexity = 15, tol = 1e-5, is.distance = FALSE){
	if (is.distance || inherits(X, "dist")) {
		D = as.matrix(X)^2
	} else {
		D = as.matrix(dist(X))^2
	}
	n = nrow(D)
	P = matrix(0, n, n )
	beta = rep(1, n)
	logU = log(perplexity)

	for (i in 1:n){
		betamin = -Inf
		betamax = Inf
		Di = D[i, -i]
		hbeta = .Hbeta(Di, beta[i])
		H = hbeta$H;
		thisP = hbeta$P
		Hdiff = H - logU;
		tries = 0;

		while(abs(Hdiff) > tol && tries < 50){
			if (Hdiff > 0){
				betamin = beta[i]
				if (is.infinite(betamax)) beta[i] = beta[i] * 2
				else beta[i] = (beta[i] + betamax)/2
			} else{
				betamax = beta[i]
				if (is.infinite(betamin))  beta[i] = beta[i]/ 2
				else beta[i] = ( beta[i] + betamin) / 2
			}

			hbeta = .Hbeta(Di, beta[i])
			H = hbeta$H
			thisP = hbeta$P
			Hdiff = H - logU
			tries = tries + 1
		}
			P[i,-i]  = thisP
	}

	list(P = P, beta = beta)
}

# Mean-centered PCA onto the first n.comp components. Unlike whitening it keeps
# the component variances the affinity kernel needs.
.pca <-
function(X, n.comp = ncol(X))
{
	X <- as.matrix(X)
	n.comp <- min(n.comp, ncol(X))
	X <- scale(X, center = TRUE, scale = FALSE)
	s <- svd(X, nu = 0, nv = n.comp)
	X %*% s$v
}

