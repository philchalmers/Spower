# Reference power values for the validation tests. Nothing in this file calls
# Spower: the values come from noncentral distributions, numerical integration,
# or complete enumeration of the sample space.

# The simulated power should be within z Monte Carlo standard errors of ref
expect_power <- function(sim, ref, z = 3.5){
	est <- sim$power
	se <- sqrt(ref * (1 - ref) / sim$REPLICATIONS)
	expect_true(abs(est - ref) <= z * se,
				label = sprintf('simulated power %.4f within %.4f of reference %.4f',
								est, z * se, ref))
}

# F-test with fixed noncentrality
ref_F <- function(df1, df2, ncp, sig.level = .05)
	pf(qf(sig.level, df1, df2, lower.tail=FALSE), df1, df2, ncp=ncp,
	   lower.tail=FALSE)

# Omnibus F-test with k multivariate normal predictors. Conditional on X
# the noncentrality is f2 times a chi-squared variate with n-1 df
ref_R2_random <- function(n, k, R2, sig.level = .05){
	f2 <- R2 / (1 - R2)
	integrate(\(u) ref_F(k, n-k-1, f2*u, sig.level) * dchisq(u, n-1),
			  qchisq(1e-10, n-1), qchisq(1 - 1e-10, n-1), rel.tol=1e-8)$value
}

# P(R <= q) for the sample correlation of bivariate normal data
pcorr <- function(q, n, rho){
	tq <- q * sqrt((n-2) / (1 - q^2))
	delta <- rho / sqrt(1 - rho^2)
	integrate(\(u) suppressWarnings(pt(tq, n-2, ncp=delta*sqrt(u))) *
			  	dchisq(u, n-1),
			  qchisq(1e-10, n-1), qchisq(1 - 1e-10, n-1), rel.tol=1e-8)$value
}

# Test of H0: rho = 0 using the t statistic
ref_r <- function(n, r, alternative = 'two.sided', sig.level = .05){
	tc <- qt(sig.level / ifelse(alternative == 'two.sided', 2, 1), n-2,
			 lower.tail=FALSE)
	rc <- tc / sqrt(n - 2 + tc^2)
	upper <- 1 - pcorr(rc, n, r)
	lower <- pcorr(-rc, n, r)
	switch(alternative, greater=upper, less=lower, two.sided=upper + lower)
}

# Test of H0: rho = rho0 using Fisher's z
ref_r_fisher <- function(n, r, rho0, alternative = 'two.sided', sig.level = .05){
	zc <- qnorm(sig.level / ifelse(alternative == 'two.sided', 2, 1),
				lower.tail=FALSE) / sqrt(n - 3)
	upper <- 1 - pcorr(tanh(atanh(rho0) + zc), n, r)
	lower <- pcorr(tanh(atanh(rho0) - zc), n, r)
	switch(alternative, greater=upper, less=lower, two.sided=upper + lower)
}

# Exact distribution of the rank sums of k independent samples with arbitrary
# continuous distributions. The ordered observations are integrated out one at a
# time, collecting arrangements which share the same counts and rank sums.
#   ns     sample sizes
#   cdfs   list of distribution functions
#   lim    range containing (effectively) all of the probability
#   score  scores assigned to the ranks 1, ..., sum(ns)
#   keep   (optional) function of the running counts; paths returning FALSE
#          are dropped, so that sum(prob) is the probability of never leaving
# Returns the group score sums and their probabilities.
rank_dist <- function(ns, cdfs, lim, score = seq_len(sum(ns)), keep = NULL,
					  ngrid = 2001){
	k <- length(ns)
	# grid with equal increments in the average distribution function
	x <- seq(lim[1], lim[2], length.out=50001)
	avg <- rowMeans(sapply(cdfs, \(f) f(x)))
	pick <- !duplicated(avg)
	x <- approx(avg[pick], x[pick], seq(0, 1, length.out=ngrid), rule=2)$y
	dF <- lapply(cdfs, \(f) diff(f(x)) / 2)
	states <- matrix(0, 1, 2*k)	# counts, score sums
	A <- matrix(1, ngrid, 1)
	for(j in seq_len(sum(ns))){
		newS <- newA <- list()
		for(g in seq_len(k)){
			S <- states
			S[,g] <- S[,g] + 1
			S[,k+g] <- S[,k+g] + score[j]
			ok <- S[,g] <= ns[g]
			if(!is.null(keep))
				ok <- ok & apply(S[, 1:k, drop=FALSE], 1, keep)
			newS[[g]] <- S[ok, , drop=FALSE]
			newA[[g]] <- (A[-1, ok, drop=FALSE] + A[-ngrid, ok, drop=FALSE]) * dF[[g]]
		}
		newS <- do.call(rbind, newS)
		if(!nrow(newS)) return(list(sums=newS[, k + 1:k, drop=FALSE], prob=numeric()))
		key <- do.call(paste, as.data.frame(newS))
		states <- newS[!duplicated(key), , drop=FALSE]
		inc <- rowsum(t(do.call(cbind, newA)), key, reorder=FALSE)
		A <- rbind(0, apply(inc, 1, cumsum))	# cumulative trapezoid rule
	}
	list(sums=states[, k + 1:k, drop=FALSE],
		 prob=unname(A[ngrid,]) * prod(factorial(ns)))
}

# Exact distribution of the Wilcoxon signed-rank statistic for a sample from
# an arbitrary continuous distribution
signrank_dist <- function(n, cdf, lim){
	p0 <- cdf(0)
	pos <- \(x) (cdf(x) - p0) / (1 - p0)
	neg <- \(x) (p0 - cdf(-x)) / p0
	prob <- numeric(n*(n+1)/2 + 1)
	for(m in 0:n){
		d <- rank_dist(c(m, n-m), list(pos, neg), lim=c(0, lim))
		i <- d$sums[,1] + 1
		prob[i] <- prob[i] + d$prob * dbinom(m, n, 1 - p0)
	}
	prob
}
# Probability that the order statistics of n uniforms satisfy
# lower[i] <= U_(i) <= upper[i] for all i (Steck, 1971)
steck <- function(lower, upper){
	n <- length(lower)
	M <- outer(1:n, 1:n, \(i, j) ifelse(j - i + 1 < 0, 0,
		pmax(upper[i] - lower[j], 0)^pmax(j - i + 1, 0) /
			factorial(pmax(j - i + 1, 0))))
	factorial(n) * det(M)
}

# Exact power of the two-sided one-sample KS test. F_of_Q0 is the true
# distribution function evaluated at the null quantile function
ref_ks1 <- function(n, F_of_Q0, sig.level = .05){
	# critical value from the exact null distribution
	null <- \(d) steck(pmax(1:n/n - d, 0), pmin((1:n - 1)/n + d, 1))
	crit <- uniroot(\(d) null(d) - (1 - sig.level), c(.5/n + 1e-6, 1),
					tol=1e-10)$root
	1 - steck(F_of_Q0(pmax(1:n/n - crit, 0)),
			  F_of_Q0(pmin((1:n - 1)/n + crit, 1)))
}

# Every multinomial table of n observations in k cells (one per row)
all_counts <- function(n, k){
	if(k == 1) return(matrix(n, 1, 1))
	do.call(rbind, lapply(0:n, \(i) cbind(i, all_counts(n-i, k-1))))
}

# Power of an exactly enumerated multinomial experiment
ref_multinom <- function(n, P, pfun, sig.level = .05){
	tabs <- all_counts(n, length(P))
	logp <- lgamma(n+1) - rowSums(lgamma(tabs + 1)) +
		as.vector(tabs %*% log(as.vector(P)))
	p <- pfun(tabs)
	sum(exp(logp)[!is.na(p) & p < sig.level])
}

# Exact power of the two-sample KS test
ref_ks2 <- function(ns, cdfs, lim, alternative = 'two.sided', sig.level = .05){
	below <- function(d, cdfs){	# P(D < d)
		inside <- function(m){
			diff <- m[1]/ns[1] - m[2]/ns[2]
			if(alternative == 'two.sided') diff <- abs(diff)
			diff < d - 1e-8
		}
		sum(rank_dist(ns, cdfs, lim=lim, keep=inside)$prob)
	}
	ds <- sort(unique(round(as.vector(
		outer(0:ns[1]/ns[1], 0:ns[2]/ns[2], '-')), 10)))
	# smallest attainable D with P(D >= d | H0) < sig.level
	for(d in ds[ds > 0])
		if(1 - below(d, cdfs[c(1,1)]) < sig.level) break
	1 - below(d, cdfs)
}

# Bivariate normal P(X > a, Y > b), and the asymptotic SE of the tetrachoric
# correlation from the delta method
ref_tetra <- function(tauX, tauY, r){
	upper <- \(r) integrate(\(x) dnorm(x) *
		pnorm((tauY - r*x) / sqrt(1 - r^2), lower.tail=FALSE),
		tauX, Inf, rel.tol=1e-10)$value
	p11 <- upper(r)
	px <- pnorm(tauX, lower.tail=FALSE)
	py <- pnorm(tauY, lower.tail=FALSE)
	P <- c(p11, px - p11, py - p11, 1 - px - py + p11)
	# correlation as a function of the four cell probabilities
	rfun <- function(P){
		a <- qnorm(P[1] + P[2], lower.tail=FALSE)
		b <- qnorm(P[1] + P[3], lower.tail=FALSE)
		f <- \(r) integrate(\(x) dnorm(x) *
			pnorm((b - r*x) / sqrt(1 - r^2), lower.tail=FALSE),
			a, Inf, rel.tol=1e-10)$value - P[1]
		uniroot(f, c(-.99, .99), tol=1e-12)$root
	}
	grad <- sapply(1:4, \(i){
		e <- replace(numeric(4), i, 1e-5)
		(rfun(P + e) - rfun(P - e)) / 2e-5
	})
	sqrt(sum(P * grad^2) - sum(P * grad)^2)	# multiply by 1/sqrt(n)
}

# Noncentrality of the F-test for the R2 increase, given the design matrix X
# where X1 carries R2 - R2_0 and X2 carries R2_0
ref_R2_ncp <- function(X, R2, R2_0 = 0, k.R2_0 = 0, R2.resid = 1 - R2){
	mu <- X[,1] * sqrt(R2 - R2_0) + X[,2] * sqrt(R2_0)
	X0 <- cbind(1, X[, seq_len(k.R2_0) + 1])
	sum(lm.fit(X0, mu)$residuals^2) / R2.resid
}
