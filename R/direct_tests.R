# Direct computation of p-values, without the overhead of the formula interfaces and
# htest objects. Each function gives the same p-value as the function named above it, and
# returns NA when that function should be used instead (e.g., missing values or too few
# observations), in which case its usual warnings and errors also apply

complete_numeric <- function(...)
	all(vapply(list(...), \(x) is.numeric(x) && is.null(dim(x)) && !anyNA(x), logical(1L)))

# stats::oneway.test(y ~ group, var.equal = TRUE)
p_oneway_F <- function(y, group){
	if(!complete_numeric(y) || anyNA(group)) return(NA_real_)
	group <- as.factor(group)
	g <- as.integer(group)
	k <- nlevels(group)
	n <- tabulate(g, k)
	if(k < 2L || any(n < 2L)) return(NA_real_)
	N <- length(y)
	means <- as.vector(rowsum(y, g)) / n
	SSB <- sum(n * (means - sum(y) / N)^2)
	SSW <- sum((y - means[g])^2)
	if(SSW <= 0) return(NA_real_)
	pf((SSB / (k - 1)) / (SSW / (N - k)), k - 1, N - k, lower.tail=FALSE)
}

# EnvStats::varGroupTest(y ~ group, test = 'Levene')
p_levene <- function(y, group){
	if(!complete_numeric(y) || anyNA(group)) return(NA_real_)
	group <- as.factor(group)
	g <- as.integer(group)
	n <- tabulate(g, nlevels(group))
	if(any(n < 2L)) return(NA_real_)
	means <- as.vector(rowsum(y, g)) / n
	p_oneway_F(abs(y - means[g]), group)
}

# stats::kruskal.test(dat), where dat is a list with the data from each group
p_kruskal <- function(dat){
	ns <- lengths(dat)
	if(!is.list(dat) || length(dat) < 2L || any(ns < 1L) ||
	   !do.call(complete_numeric, unname(dat))) return(NA_real_)
	x <- unlist(dat, use.names=FALSE)
	N <- length(x)
	r <- rank(x)
	sums <- as.vector(rowsum(r, rep(seq_along(dat), times=ns)))
	ties <- tabulate(match(x, unique(x)))
	H <- (12 * sum(sums^2 / ns) / (N * (N + 1)) - 3 * (N + 1)) /
		(1 - sum(ties^3 - ties) / (N^3 - N))
	pchisq(H, length(dat) - 1L, lower.tail=FALSE)
}

# car::lht(lm(y ~ x), paste('x =', beta0))
p_slope <- function(x, y, beta0 = 0){
	n <- length(y)
	if(!complete_numeric(x, y) || n < 3L) return(NA_real_)
	x <- x - mean(x)
	y <- y - mean(y)
	Sxx <- sum(x^2)
	b <- sum(x * y) / Sxx
	MSE <- sum((y - b * x)^2) / (n - 2)
	if(!isTRUE(Sxx > 0 && MSE > 0)) return(NA_real_)
	2 * pt(abs(b - beta0) / sqrt(MSE / Sxx), n - 2, lower.tail=FALSE)
}

# car::lht(mod, test)$`Pr`[2], for hypotheses defined by character vectors
p_lht <- function(mod, test){
	b <- coef(mod)
	df <- df.residual(mod)
	if(!is.character(test) || anyNA(b) || !isTRUE(is.finite(df) && df > 0) ||
	   deviance(mod) < sqrt(.Machine$double.eps)) return(NA_real_)
	L <- car::makeHypothesis(names(b), test)
	if(is.null(dim(L))) L <- t(L)
	rhs <- L[, ncol(L)]
	L <- L[, -ncol(L), drop=FALSE]
	value <- L %*% b - rhs
	SSH <- sum(value * solve(L %*% vcov(mod) %*% t(L), value))
	q <- nrow(L)
	if(inherits(mod, 'glm')) pchisq(SSH, q, lower.tail=FALSE)
	else pf(SSH / q, q, df, lower.tail=FALSE)
}

# stats::ansari.test(x, y)$p.value. The exact null distribution is slow to compute, and is
# evaluated in every call, though the p-value only depends on the sample sizes and the
# (discrete) statistic. Hence, the p-values are stored the first time they are needed
p_ansari <- function(x, y, exact = NULL, alternative = 'two.sided'){
	compute <- \() ansari.test(x, y, exact=exact, alternative=alternative)$p.value
	m <- length(x)
	n <- length(y)
	if(is.null(exact)) exact <- m < 50L && n < 50L
	if(!isTRUE(exact) || !complete_numeric(x, y) || m < 1L || n < 1L) return(compute())
	r <- rank(c(x, y))
	if(anyDuplicated(r)) return(compute())
	if(is.null(.SpowerEnv$ansari)) .SpowerEnv$ansari <- new.env(parent=emptyenv())
	statistic <- sum(pmin(r, m + n - r + 1)[seq_len(m)])
	key <- paste(m, n, statistic, alternative[1L])
	p <- .SpowerEnv$ansari[[key]]
	if(is.null(p)) p <- .SpowerEnv$ansari[[key]] <- compute()
	p
}

# p-value for a z statistic
p_z <- function(z, alternative)
	switch(alternative,
		   two.sided = 2 * pnorm(abs(z), lower.tail=FALSE),
		   greater = pnorm(z, lower.tail=FALSE),
		   less = pnorm(z))

# cocor::cocor() given the data from p_2r(), using the sample correlations
p_cocor <- function(dat, type, test, alternative){
	samples <- if(type == 'independent') dat else list(dat)
	if(!all(vapply(samples, \(x) do.call(complete_numeric, unname(as.list(x))), logical(1L))) ||
	   !(alternative %in% c('two.sided', 'greater', 'less')) || length(test) != 1L)
		return(NA_real_)
	n <- vapply(samples, nrow, integer(1L))
	R <- lapply(samples, cor)
	if(any(n < 4L) || anyNA(unlist(R))) return(NA_real_)
	if(type == 'independent'){
		r1 <- R[[1L]][1,2]
		r2 <- R[[2L]][1,2]
		if(test == 'fisher1925')
			return(p_z((atanh(r1) - atanh(r2)) / sqrt(sum(1 / (n - 3))), alternative))
		res <- cocor::cocor.indep.groups(r1, r2, n[1L], n[2L],
										 alternative=alternative, test=test)
	} else if(type == 'overlap'){
		R <- R[[1L]]
		if(test == 'steiger1980'){
			r <- (R[1,2] + R[1,3]) / 2
			covariance <- (R[2,3] * (1 - 2*r^2) - .5 * r^2 * (1 - 2*r^2 - R[2,3]^2)) /
				(1 - r^2)^2
			z <- sqrt(n - 3) * (atanh(R[1,2]) - atanh(R[1,3])) / sqrt(2 - 2*covariance)
			return(p_z(z, alternative))
		}
		res <- cocor::cocor.dep.groups.overlap(R[1,2], R[1,3], R[2,3], n,
											   alternative=alternative, test=test)
	} else {
		R <- R[[1L]]
		res <- cocor::cocor.dep.groups.nonoverlap(R[1,2], R[3,4], R[1,3], R[1,4],
												  R[2,3], R[2,4], n,
												  alternative=alternative, test=test)
	}
	p <- methods::slot(res, test)$p.value
	if(is.null(p)) NA_real_ else p
}
