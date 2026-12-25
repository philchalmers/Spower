#' p-value from three-variable mediation analysis simulation
#'
#' Simple 3-variable mediation analysis simulation to test the hypothesis that
#' X -> Y is mediated by the relationship X -> M -> Y. Currently,
#' M and Y are assumed to be continuous variables with Gaussian errors, while
#' X may be continuous or dichotomous.
#'
#' @param n total sample size unless \code{dichotomous.X = TRUE}, in which the
#'   value represents the size per group
#' @param a regression coefficient for the path X -> M
#' @param b regression coefficient for the path M -> Y
#' @param cprime partial regression coefficient for the path X -> Y
#' @param dichotomous.X logical; should the X variable be generated as though it
#'  were dichotomous? If TRUE then \code{n} represents the sample size per group
#' @param method type of inferential method to use for the indirect
#'    effect \code{a*b}. Default \code{'wald'} uses the Wald
#'    (a.k.a., Sobel) test. Alternatively, \code{'boot'} uses a nonparametric
#'    percentile bootstrap of the two regressions, while \code{'MC'} uses the
#'    Monte Carlo method, drawing \code{a} and \code{b} from their asymptotic
#'    sampling distribution. For both, the returned p-value is
#'    \code{2 * min(P(ab <= 0), P(ab >= 0))} over the \code{R} draws, so
#'    \code{p < sig.level} when the percentile \code{1 - sig.level}
#'    confidence interval excludes 0. These methods are more powerful than the
#'    Wald test, but \code{'boot'} in particular is much slower.
#'    All three methods use the two regressions implied by the model, which give
#'    the same estimates and Wald test as \code{\link[lavaan]{sem}}
#' @param R number of bootstrap or Monte Carlo draws when
#'    \code{method = 'boot'} or \code{'MC'}. Ignored when \code{method = 'wald'}
#' @param gen_fun function used to generate the required data.
#'   Object returned must be a \code{data.frame} with the columns
#'   \code{"X"}, \code{"M"}, and \code{"Y"}. Default uses \code{\link{gen_mediation}}
#'   to generate conditionally Gaussian distributed samples.
#'   User defined version of this function must include the argument \code{...}
#' @param sd.X standard deviation for X
#' @param sd.M standard deviation for M
#' @param sd.Y standard deviation for Y
#' @param return_analysis logical; return the analysis object for further
#'   extraction and customization? Returns the model fitted with
#'   \code{\link[lavaan]{sem}}
#' @param ... additional arguments to be passed to \code{gen_fun}. Not used
#'   unless a customized \code{gen_fun} is defined
#'
#' @seealso \code{\link{gen_mediation}}
#' @importFrom lavaan sem lavInspect
#' @return a single p-value
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @examples
#'
#' # joint test H0: a*b = 0
#' p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39)
#' p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, dichotomous.X=TRUE)
#'
#' # Monte Carlo and bootstrap tests of a*b
#' p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, method='MC')
#' p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, method='boot')
#'
#' # return analysis model
#' p_mediation(50, a=sqrt(.35), b=sqrt(.35), cprime=.39, return_analysis=TRUE)
#'
#' # data generation properties
#' N <- 1000
#' dat <- gen_mediation(n = N, a = .8, b = -.7, cprime = .2,
#' 					 sd.X = 2, sd.Y = 3, sd.M = 2)
#' descript(dat) # specific SDs
#'
#' # two-step regression-based estimates (not used)
#' lm(M ~ X, data=dat) |> coef()       # a
#' lm(Y ~ M + X, data=dat) |> coef()   # b and cprime
#' lm(Y ~ X, data=dat) |> coef()       # c = cprime + a*b
#'
#' # same properties, but dichotomous X variable
#' dat <- gen_mediation(n = N, a = .8, b = -.7, cprime = .2,
#' 					 sd.X = 2, sd.Y = 3, sd.M = 2, dichotomous.X = TRUE)
#' descript(dat) # specific SDs
#'
#' # two-step regression-based estimates (not used)
#' lm(M ~ X, data=dat) |> coef()       # a
#' lm(Y ~ M + X, data=dat) |> coef()   # b and cprime
#' lm(Y ~ X, data=dat) |> coef()       # c = cprime + a*b
#'
#' \donttest{
#'
#'   # power to detect mediation
#'   p_mediation(n=50, a=sqrt(.35), b=sqrt(.35), cprime=.39) |>
#'     Spower(parallel=TRUE, ncores=2, replications=1000)
#'
#'   # sample size estimate for .95 power
#'   p_mediation(n=interval(50,200), a=sqrt(.35), b=sqrt(.35), cprime=.39) |>
#'     Spower(power=.95, parallel=TRUE, ncores=2)
#'
#' }
#'
#' @export
p_mediation <- function(n, a, b, cprime, dichotomous.X=FALSE, method = 'wald',
						sd.X=1, sd.Y=1, sd.M=1, R = 1000,
						gen_fun=gen_mediation, return_analysis = FALSE, ...){
	method <- match.arg(method, c('wald', 'boot', 'MC'))
	dat <- gen_fun(n, a=a, b=b, cprime=cprime,
				   sd.X=sd.X, sd.Y=sd.Y, sd.M=sd.M,
				   dichotomous.X=dichotomous.X, ...)
	if(return_analysis) return(mediation_sem(dat))
	dat <- dat[, c('X', 'M', 'Y')]
	if(anyNA(dat)) dat <- na.omit(dat)
	X1 <- cbind(1, dat$X)
	X2 <- cbind(1, dat$M, dat$X)
	N <- nrow(dat)
	if(method == 'boot'){
		ab <- vapply(seq_len(R), \(i){
			pick <- sample.int(N, N, replace=TRUE)
			a <- .lm.fit(X1[pick, , drop=FALSE], dat$M[pick])$coefficients[2L]
			b <- .lm.fit(X2[pick, , drop=FALSE], dat$Y[pick])$coefficients[2L]
			a * b
		}, numeric(1L))
		return(p_percentile(ab))
	}
	# The model is a just-identified path model, hence the two regressions give
	# the same ML estimates and SEs as lavaan::sem(). The estimates of a and b
	# are asymptotically independent
	a <- ols_slope(X1, dat$M)
	b <- ols_slope(X2, dat$Y)
	if(method == 'wald'){
		z <- a$est * b$est / sqrt(a$est^2 * b$se^2 + b$est^2 * a$se^2)
		p <- 2 * pnorm(abs(z), lower.tail=FALSE)   # joint test
	} else {
		p <- p_percentile(rnorm(R, a$est, a$se) * rnorm(R, b$est, b$se))
	}
	p
}

# mediation model fit with lavaan
mediation_sem <- function(dat){
	model <- '
	       # direct effect
             Y ~ c*X
           # mediator
             M ~ a*X
             Y ~ b*M
           # indirect effect (a*b)
             ab := a*b
         '
	fit <- lavaan::sem(model, data=dat)
	if(!lavaan::lavInspect(fit, 'converged'))
		stop('Model did not converge')
	fit
}

# estimate and ML standard error (n in the denominator) for the second column of X
ols_slope <- function(X, y){
	fit <- .lm.fit(X, y)
	k <- ncol(X)
	if(fit$rank < k)
		stop('Mediation model could not be estimated (collinear variables)',
			 call.=FALSE)
	XtXinv <- chol2inv(fit$qr[seq_len(k), seq_len(k), drop=FALSE])
	list(est = fit$coefficients[2L],
		 se = sqrt(sum(fit$residuals^2) / nrow(X) * XtXinv[2L, 2L]))
}

# two-sided percentile p-value for H0: theta = 0 given draws of theta
p_percentile <- function(draws)
	min(1, 2 * min(mean(draws <= 0), mean(draws >= 0)))

#' @rdname p_mediation
#' @export
gen_mediation <- function(n, a, b, cprime, dichotomous.X=FALSE,
						  sd.X=1, sd.Y=1, sd.M=1, ...){
	if(dichotomous.X){
		X <- rep(0:1, each=n)
		X <- X * sd.X / sqrt(.25)
		n <- n*2
	} else X <- rnorm(n, sd=sd.X)
	sigma2.eM <- sd.M^2 - a^2 * sd.X^2
	sigma2.eY <- sd.Y^2 - (b^2 * sd.M^2 + cprime^2 * sd.X^2 +
			2 * b * cprime * a * sd.X^2)
	if (sigma2.eM <= 0) stop("Residual variance of M <= 0")
	if (sigma2.eY <= 0) stop("Residual variance of Y <= 0")
	eM <- rnorm(n, 0, sqrt(sigma2.eM))
	eY <- rnorm(n, 0, sqrt(sigma2.eY))
	M  <- a*X + eM
	Y  <- b*M + cprime*X + eY
	dat <- data.frame(X = X, M = M, Y = Y)
	dat
}
