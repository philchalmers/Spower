#' p-value from (generalized) linear regression model simulations with fixed predictors
#'
#' p-values associated with (generalized) linear regression model.
#' Requires a pre-specified design matrix (\code{X}).
#'
#' @param formula formula passed to either \code{\link{lm}} or
#'   \code{\link{glm}}
#' @param X a data.frame containing the covariates
#' @param betas vector of slope coefficients that match the
#'   \code{model.matrix} version of \code{X}
#' @param test character vector specifying the test to pass to
#'   \code{\link[car]{lht}}. Can also be a list of character vectors
#'   to evaluate multiple tests
#' @param sigma residual standard deviation for linear model. Only
#'  used when \code{family = 'gaussian'}
#' @param family family of distributions to use (see \code{\link{family}}).
#'   Data generation is supported for \code{gaussian()}, \code{binomial()},
#'   \code{poisson()}, \code{Gamma()}, and \code{MASS::negative.binomial(theta)}
#'   (any link function). Negative binomial models are analysed with
#'   \code{\link[MASS]{glm.nb}}, which estimates \code{theta}, while the
#'   remaining families use \code{\link{glm}}. Other families may be used
#'   if the family object is given a \code{sample} element, which must be a
#'   function of the form \code{function(mus)} returning one draw for each
#'   conditional mean
#' @param dispersion dispersion parameter for \code{family = Gamma()},
#'   where the shape parameter is \code{1/dispersion} (hence, the
#'   coefficient of variation is \code{sqrt(dispersion)}). This matches the
#'   dispersion reported by \code{summary.glm()}
#' @param gen_fun function used to generate the required data.
#'   Object returned must be a \code{data.frame}. Default uses \code{\link{gen_glm}}.
#'   User defined version of this function must include the argument \code{...}
#' @param return_analysis logical; return the analysis object for further
#'   extraction and customization?
#' @param ... additional arguments to be passed to \code{gen_fun}. Not used
#'   unless a customized \code{gen_fun} is defined
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @seealso \code{\link{p_lm.R2}}
#' @return a single p-value
#' @importFrom car lht
#' @export
#' @examples
#'
#' X <- data.frame(G = factor(rep(c('control', 'treatment'), each=50)),
#'                 C = sample(50:100, 100, replace=TRUE))
#' head(X)
#'
#' # ANCOVA setup
#' p_glm(y ~ G + C, test="Gtreatment = 0",
#'   X=X, betas=c(10, .3, 1), sigma=1)
#'
#' # return analysis model
#' p_glm(y ~ G + C, test="Gtreatment = 0",
#'   X=X, betas=c(10, .3, 1), sigma=1, return_analysis=TRUE)
#'
#'
#' # ANCOVA setup with logistic regression
#' p_glm(y ~ G + C, test="Gtreatment = 0",
#'   X=X, betas=c(-2, .5, .01), family=binomial())
#'
#' # ANCOVA setup with poisson regression
#' p_glm(y ~ G + C, test="Gtreatment = 0",
#'   X=X, betas=c(-2, .5, .01), family=poisson())
#'
#' # ANCOVA setup with Gamma regression (log link, shape = 1/dispersion = 2)
#' p_glm(y ~ G + C, test="Gtreatment = 0",
#'   X=X, betas=c(1, .5, .01), family=Gamma(link='log'), dispersion=.5)
#'
#' # ANCOVA setup with negative binomial regression (theta = 2)
#' p_glm(y ~ G + C, test="Gtreatment = 0",
#'   X=X, betas=c(-2, .5, .01), family=MASS::negative.binomial(2))
#'
#' \donttest{
#'
#' # test whether two slopes differ given different samples.
#' #   To do this setup data as an MLR where a binary variable S
#' #   is used to reflect the second sample, and the interaction
#' #   effect evaluates the magnitude of the slope difference
#' gen_twogroup <- function(n, dbeta, sdx1, sdx2, sigma, n2_n1 = 1, ...){
#'   X1 <- rnorm(n, sd=sdx1)
#'   X2 <- rnorm(n*n2_n1, sd=sdx2)
#'   X <- c(X1, X2)
#'   N <- length(X)
#'   S <- c(rep(0, n), rep(1, N-n))
#'   y <- dbeta * X*S + rnorm(N, sd=sigma)
#'   dat <- data.frame(y, X, S)
#'   dat
#' }
#'
#' # prospective power using test that interaction effect is equal to 0
#' p_glm(formula=y~X*S, test="X:S = 0",
#' 	  n=100, sdx1=1, sdx2=2, dbeta=0.2,
#' 	  sigma=0.5, gen_fun=gen_twogroup) |> Spower(replications=1000)
#'
#' }
#'
#'
p_glm <- function(formula, X, betas, test, sigma = NULL,
				  family = gaussian(), dispersion = NULL,
				  gen_fun=gen_glm, return_analysis = FALSE, ...){
	family <- add.sample2family(family, dispersion=dispersion)
	X <- gen_fun(formula=formula, X=X, betas=betas, sigma=sigma,
				 family=family, dispersion=dispersion, ...)
	mod <- if(family$family == 'gaussian'){
		stopifnot(!is.null(sigma))
		lm(formula=formula, data=X)
	} else if(is.negbin(family)){
		eval(bquote(MASS::glm.nb(formula=formula, data=X,
								 link=.(as.name(family$link)))))
	} else {
		glm(formula=formula, data=X, family=family)
	}
	if(return_analysis) return(mod)
	if(!is.list(test))
		test <- list(test)
	ps <- sapply(test, \(tst){
		p <- p_lht(mod, tst)
		if(is.na(p)) car::lht(mod, tst)$`Pr`[2] else p
	})
	if(length(ps) > 1)
		names(ps) <- paste0('test_', 1:length(ps))
	ps
}

#' @rdname p_glm
#' @export
gen_glm <- function(formula, X, betas, sigma = NULL,
					family = gaussian(), dispersion = NULL, ...){
	family <- add.sample2family(family, dispersion=dispersion)
	ynm <- as.character(formula[2])
	X[ynm] <- 0
	Xf <- model.frame(formula=formula, data=X)
	Xd <- model.matrix(formula, data=Xf)
	stopifnot(ncol(Xd) == length(betas))
	yhat <- betas %*% t(Xd)
	N <- length(yhat)
	if(family$family == 'gaussian'){
		stopifnot(!is.null(sigma))
		y <- as.vector(yhat + rnorm(N, sd=sigma))
	} else {
		mus <- as.vector(family$linkinv(yhat))
		y <- family$sample(mus)
	}
	X[[ynm]] <- y
	X
}

is.negbin <- function(family)
	startsWith(family$family, 'Negative Binomial')

add.sample2family <- function(family, dispersion = NULL){
	if(is.function(family$sample) || family$family == 'gaussian')
		return(family)
	if(family$family == 'binomial'){
		family$sample <- function(mus)
			rbinom(length(mus), size=1, prob=mus)
	} else if(family$family == 'poisson'){
		family$sample <- function(mus)
			rpois(length(mus), lambda=mus)
	} else if(family$family == 'Gamma'){
		if(is.null(dispersion))
			stop('dispersion must be supplied for Gamma family', call.=FALSE)
		stopifnot(length(dispersion) == 1L, dispersion > 0)
		shape <- 1 / dispersion
		family$sample <- function(mus)
			rgamma(length(mus), shape=shape, rate=shape/mus)
	} else if(is.negbin(family)){
		theta <- get('.Theta', envir=environment(family$variance))
		family$sample <- function(mus)
			rnbinom(length(mus), size=theta, mu=mus)
	} else {
		stop(sprintf(paste0('family \'%s\' data generator not yet supported. ',
							'Add a sample element to the family object to use it'),
					 family$family), call.=FALSE)
	}
	family
}
