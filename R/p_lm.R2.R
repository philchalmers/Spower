#' p-value from global linear regression model simulation
#'
#' p-values associated with linear regression model using fixed/random
#' independent variables. Focus is on the omnibus behavior of the
#' R^2 statistic.
#'
#' @param n sample size
#' @param R2 R-squared effect size
#' @param k number of IVs
#' @param R2_0 null hypothesis for R-squared
#' @param k.R2_0 number of IVs associated with the null hypothesis model. Must
#'   be at least 1 when \code{R2_0 > 0} and less than \code{k}. Only used when
#'   \code{fixed = TRUE}
#' @param R2.resid residual R-squared value, typically used when comparing
#'   nested models when fit sequentially (e.g., comparing model A vs B when
#'   model involves the structure A -> B -> C). Only used when \code{fixed = TRUE}
#' @param fixed logical; if FALSE then the data are random generated
#'   according to a joint multivariate normal distribution. In this case
#'   \code{R2_0} must be 0, and \code{k.R2_0}, \code{R2.resid},
#'   \code{gen_fun}, and \code{...} are not supported
#' @param gen_fun function used to generate the required data when
#'   \code{fixed = TRUE}. Object returned must be a \code{data.frame} with the
#'   dependent variable \code{y} in the first column followed by the \code{k}
#'   IVs. Default uses \code{\link{gen_lm.R2}}.
#'   User defined version of this function must include the argument \code{...}
#' @param return_analysis logical; return the analysis object for further
#'   extraction and customization? Returns the full \code{lm} model
#' @param ... additional arguments to be passed to \code{gen_fun}
#'   (e.g., \code{fixed.X = FALSE} for \code{\link{gen_lm.R2}})
#' @seealso \code{\link{p_glm}}
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @return a single p-value
#' @export
#' @examples
#'
#' # 5 fixed IVs, R^2 = .1, sample size of 95
#' p_lm.R2(n=95, R2=.1, k=5)
#'
#' # random model
#' p_lm.R2(n=95, R2=.1, k=5, fixed=FALSE)
#'
#' # return analysis model
#' p_lm.R2(n=95, R2=.1, k=5, return_analysis=TRUE)
#'
#' # nested test, H0: R2 = .3 for the model with 1 IV
#' p_lm.R2(n=100, R2=.4, R2_0=.3, k=5, k.R2_0=1)
#'
p_lm.R2 <- function(n, R2, k, R2_0 = 0, k.R2_0 = 0, R2.resid=1-R2, fixed=TRUE,
					gen_fun=gen_lm.R2, return_analysis = FALSE, ...){
	if(!fixed){
		if(!missing(k.R2_0) || !missing(R2.resid) || !missing(gen_fun))
			stop('k.R2_0, R2.resid, and gen_fun are not supported when fixed = FALSE',
				 call.=FALSE)
		if(...length())
			stop('Additional arguments (...) are not supported when fixed = FALSE',
				 call.=FALSE)
		return(p_lm.R2.random(n=n, R2=R2, k=k, R2_0=R2_0,
							  return_analysis=return_analysis))
	}
	stopifnot(R2 >= R2_0)
	if(k < 2)
		stop('k must be at least 2 when fixed = TRUE', call.=FALSE)
	if(R2_0 > 0 && k.R2_0 < 1)
		stop('k.R2_0 must be at least 1 when R2_0 > 0', call.=FALSE)
	if(k.R2_0 >= k)
		stop('k.R2_0 must be less than k', call.=FALSE)
	df <- gen_fun(n=n, k=k, R2=R2, R2_0=R2_0, k.R2_0=k.R2_0,
				  R2.resid=R2.resid, ...)
	if(!return_analysis){
		p <- p_nested_F(df, k.R2_0=if(R2_0 == 0) 0 else k.R2_0)
		if(!is.na(p)) return(p)
	}
	mod1 <- lm(y ~ ., df)
	if(return_analysis) return(mod1)
	mod0 <- if(R2_0 == 0) lm(y ~ 1, df)
	else lm(y ~ ., df[,c(1,3:(k.R2_0 + 2))])
	p <- anova(mod0, mod1)[2, "Pr(>F)"]
	p
}

p_lm.R2.random <- function(n, R2, k, R2_0 = 0, return_analysis = FALSE) {
	stopifnot("Non-zero R2_0 values not yet supported for random model" = R2_0 == 0)
	Sigma <- matrix(0, nrow = k + 1, ncol = k + 1)
	Sigma[1,2] <- Sigma[2,1] <- sqrt(R2)
	diag(Sigma) <- 1
	data <- SimDesign::rmvnorm(n, sigma = Sigma)
	y <- data[, 1]
	X <- data[, -1]
	if(return_analysis) return(lm(y ~ X))
	p_nested_F(data.frame(y, X), k.R2_0=0)
}

# F-test comparing the model with all IVs to the model with the first k.R2_0 of the
# nuisance IVs (columns 3, 4, ...), without the overhead of lm() and anova().
# Returns NA if lm() is required (non-numeric or missing data, redundant IVs)
p_nested_F <- function(df, k.R2_0){
	if(!all(vapply(df, \(x) is.numeric(x) && is.null(dim(x)), logical(1L))) ||
	   anyNA(df)) return(NA_real_)
	y <- df[[1L]]
	n <- length(y)
	X <- cbind(1, as.matrix(df[-1L]))
	df2 <- n - ncol(X)
	if(df2 < 1L) return(NA_real_)
	fit1 <- .lm.fit(X, y)
	if(fit1$rank < ncol(X)) return(NA_real_)
	fit0 <- .lm.fit(X[, c(1L, seq_len(k.R2_0) + 2L), drop=FALSE], y)
	RSS1 <- sum(fit1$residuals^2)
	RSS0 <- sum(fit0$residuals^2)
	df1 <- ncol(X) - 1L - k.R2_0
	pf(((RSS0 - RSS1) / df1) / (RSS1 / df2), df1, df2, lower.tail=FALSE)
}

if(FALSE){

	# correct (gives G*Power gives .6626)
	p_lm.R2(n=95, R2=.1, R2_0 = .0, k=5, fixed=FALSE) |> Spower()

	# Example 7.3b
	# G*power gives 0.3464 (broken)
	p_lm.R2(n=100, R2=.4, R2_0 = .3, k=5, fixed=FALSE) |>
		Spower()

	# Example 7.3c
	# G*power gives N=153 (broken)
	p_lm.R2(n=NA, R2=.05, R2_0 = .2, k=5, fixed=FALSE) |>
		Spower(power=.9, interval=c(50,300))


}

#' @rdname p_lm.R2
#' @param fixed.X logical; should the design matrix be fixed (default)? The
#'   fixed design is based on a balanced two-level factorial, adjusted so that the
#'   IVs are uncorrelated with mean 0 and variance 1 (using \code{n} in the
#'   denominator). This ensures that the noncentrality parameter is
#'   exactly \code{n * (R2 - R2_0) / R2.resid}. If \code{FALSE} rows of the
#'   factorial design are resampled with replacement for each data set
#' @export
gen_lm.R2 <- function(n, k, R2, R2_0 = 0, k.R2_0 = 0,
				   R2.resid=1-R2, fixed.X=TRUE, ...){
	X <- if(fixed.X) fixed_design(n, k) else {
		X <- factorial_design(n, k)
		vec <- 1:nrow(X)
		while(TRUE){
			Xtmp <- X[sample(vec, n, replace=TRUE), , drop=FALSE]
			if(all(apply(Xtmp, 2, var) > 0)) break
		}
		scale(Xtmp)
	}
	colnames(X) <- paste0('X', 1:k)
	R2s <- R2 - R2_0
	betas <- c(sqrt(R2s), sqrt(R2_0), rep(0, k-2))
	y <- colSums(betas * t(X)) + rnorm(n, 0, sqrt(R2.resid))
	data.frame(y, X)
}

# balanced two-level factorial with at least n rows, or n of its rows when larger
factorial_design <- function(n, k){
	lst <- vector('list', k)
	for(i in 1:k) lst[[i]] <- 0:1
	x <- expand.grid(lst)
	if(nrow(x) < n)
		x[rep(1:nrow(x), each=ceiling(n/nrow(x))), ]
	else
		x[floor(seq(1, nrow(x), length.out=n)),]
}

# The fixed design only depends on n and k, so the last one is stored to avoid
# rebuilding it in every replication
fixed_design <- function(n, k){
	last <- .SpowerEnv$fixed_design
	if(is.null(last) || last$n != n || last$k != k){
		last <- list(n=n, k=k,
					 X=orthogonal_design(factorial_design(n, k)[1:n, ]))
		.SpowerEnv$fixed_design <- last
	}
	last$X
}

# Centre and orthogonalise the columns of X, scaled so that colMeans(X^2) = 1.
# Columns which are already orthogonal are only rescaled
orthogonal_design <- function(X){
	n <- nrow(X)
	k <- ncol(X)
	X <- scale(as.matrix(X), scale=FALSE)
	if(n <= k) return(scale(X))	# model not estimable
	QR <- qr(X)
	if(QR$rank < k){
		# subset of the factorial design has redundant columns
		X <- contr.helmert(n)[, 1:k, drop=FALSE]
		QR <- qr(X)
	}
	Q <- qr.Q(QR)
	sweep(Q, 2, sign(diag(qr.R(QR))) * sqrt(n), '*')
}
