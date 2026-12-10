#' p-value from tetrachoric/polychoric or polyserial
#'
#' Generates correlated X-Y data and returns a p-value to assess the null
#' of no correlation in the population. The X-Y data are generated
#' assuming a multivariate normal distribution and subsequently discretized
#' for one or both of the variables.
#'
#' @param n sample size
#' @param r correlation prior to the discretization (recovered via the
#'   polyserial/polychoric estimates)
#' @param rho population coefficient to test against
#' @param tauX intercept parameters used for discretizing the X variable
#' @param tauY intercept parameters used for discretizing the Y variable. If
#'   missing a polyserial correlation will be estimated, otherwise a
#'   tetrachoric/polychoric correlation will be estimated
#' @param ML logical; use maximum-likelihood estimation?
#' @param alternative character vector passed to \code{alternative} analysis function
#'   (most commonly, \code{'two.sided', 'greater', 'less'})
#' @param score logical; should the SE be based at the null hypothesis (score test)
#'   or the ML estimate (Wald test)? The former is the canonical form for
#'   a priori power analyses. When \code{TRUE} the null SE is obtained by
#'   simulation (see \code{SE.H0} and \code{\link{SE_r.cat}})
#' @param SE.H0 (optional) standard error of the estimated correlation under the
#'   null hypothesis, used when \code{score = TRUE}. If \code{NULL} (default) it is
#'   computed by \code{\link{SE_r.cat}} as the standard deviation of
#'   \code{score.R} estimates generated at \code{r = rho}, using a fixed
#'   internal seed so that the caller's random number stream is unaffected
#'   and the value is identical across calls. The result is cached within the
#'   R session (per worker when running in parallel) and keyed on the
#'   generating arguments, so the simulation is performed only once per
#'   design condition
#' @param score.R number of replications used to estimate \code{SE.H0} when
#'   it is not supplied
#' @param gen_fun function used to generate the required
#'   continuous bivariate data (prior to truncation).
#'   Object returned must be a \code{matrix} with two columns.
#'   Default uses \code{\link{gen_r}} to generate conditionally
#'   dependent data from a bivariate normal distribution.
#'   User defined version of this function must include the argument \code{...}
#' @param return_analysis logical; return the analysis object for further
#'   extraction and customization?
#' @param ... additional arguments to be passed to \code{gen_fun}. Not used
#'   unless a customized \code{gen_fun} is defined
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#'
#' @seealso \code{\link{gen_r}}
#' @return a single p-value
#' @export
#' @examples
#'
#' # 100 observations, .5 correlation, tetrachoric estimate
#' p_r.cat(100, r=.5, tauX=0, tauY=1)
#'
#' # return analysis model
#' p_r.cat(100, r=.5, tauX=0, tauY=1, return_analysis=TRUE)
#'
#' # polyserial estimate (Y continuous)
#' p_r.cat(50, r=.5, tauX=0)
#'
#' \donttest{
#'
#' # score test (null SE simulated once, then cached)
#' p_r.cat(100, r=.5, tauX=0, tauY=1, score=TRUE)
#'
#' # null SE computed explicitly and supplied
#' SE0 <- SE_r.cat(100, rho=0, tauX=0, tauY=1)
#' p_r.cat(100, r=.5, tauX=0, tauY=1, score=TRUE, SE.H0=SE0)
#'
#' }
#'
p_r.cat <- function(n, r, tauX, rho=0, tauY = NULL,
					ML=TRUE, alternative = 'two.sided', score=FALSE,
					SE.H0 = NULL, score.R = 500,
					gen_fun=gen_r, return_analysis = FALSE, ...){
	alternative <- match.arg(alternative, c('two.sided', 'less', 'greater'))
	out <- r.cat_fit(n=n, r=r, tauX=tauX, tauY=tauY, ML=ML,
					 std.err=!score || return_analysis, gen_fun=gen_fun, ...)
	if(return_analysis) return(out)
	if(score){
		est <- if(is.list(out)) out$rho else out
		SE <- if(is.null(SE.H0)){
			SE_r.cat(n=n, rho=rho, tauX=tauX, tauY=tauY, ML=ML,
					 R=score.R, gen_fun=gen_fun, ...)
		} else SE.H0
	} else {
		est <- out$rho
		SE <- sqrt(out$var[1,1])
	}
	z <- unname((est - rho) / SE)
	p <- switch(alternative,
		two.sided = pnorm(abs(z), lower.tail=FALSE)*2,
		greater = pnorm(z, lower.tail=FALSE),
		less = pnorm(z, lower.tail=TRUE))
	p
}

#' @rdname p_r.cat
#' @param R number of replications used to compute the standard deviation of the
#'   estimates under the null hypothesis
#' @param seed seed used for the null-hypothesis simulation. The caller's random
#'   number state is restored afterwards
#' @param cache logical; store/reuse the result within the current R session?
#' @export
SE_r.cat <- function(n, rho, tauX, tauY = NULL, ML = TRUE, R = 500,
					 gen_fun = gen_r, seed = 1234, cache = TRUE, ...){
	key <- if(cache){
		paste0(deparse(list(n=n, rho=rho, tauX=tauX, tauY=tauY, ML=ML, R=R,
							gen_fun=gen_fun, seed=seed, dots=list(...))),
			   collapse='')
	} else NULL
	if(cache && !is.null(.SpowerEnv$SE_r.cat[[key]]))
		return(.SpowerEnv$SE_r.cat[[key]])
	old.seed <- if(exists('.Random.seed', envir=globalenv(), inherits=FALSE))
		get('.Random.seed', envir=globalenv(), inherits=FALSE) else NULL
	on.exit({
		if(is.null(old.seed)) rm('.Random.seed', envir=globalenv())
		else assign('.Random.seed', old.seed, envir=globalenv())
	}, add=TRUE)
	set.seed(seed, kind='Mersenne-Twister', normal.kind='Inversion',
			 sample.kind='Rejection')
	ests <- vapply(seq_len(R), \(i){
		tryCatch(suppressWarnings(as.numeric(
			r.cat_fit(n=n, r=rho, tauX=tauX, tauY=tauY, ML=ML,
					  std.err=FALSE, gen_fun=gen_fun, ...))),
			error=function(e) NA_real_)
	}, numeric(1L))
	if(mean(is.na(ests)) > .1)
		stop('More than 10% of the null-hypothesis estimates failed in SE_r.cat()',
			 call.=FALSE)
	SE <- sd(ests, na.rm=TRUE)
	if(cache){
		if(is.null(.SpowerEnv$SE_r.cat)) .SpowerEnv$SE_r.cat <- list()
		.SpowerEnv$SE_r.cat[[key]] <- SE
	}
	SE
}

r.cat_fit <- function(n, r, tauX, tauY, ML, std.err, gen_fun, ...){
	continuous.Y <- is.null(tauY)
	dat <- gen_fun(n=n, r=r, ...)
	datcut <- matrix(0, n, 2)
	for(i in length(tauX):1)
		datcut[dat[,1] > tauX[i], 1] <- i
	if(!continuous.Y){
		for(i in length(tauY):1)
			datcut[dat[,2] > tauY[i], 2] <- i
	} else datcut[,2] <- dat[,2]
	datcut <- as.data.frame(datcut)
	colnames(datcut) <- c('x', 'y')
	out <- if(continuous.Y){
		with(datcut, polycor::polyserial(y, x, ML=ML, std.err=std.err))
	} else {
		with(datcut, polycor::polychor(y, x, ML=ML, std.err=std.err))
	}
	out
}
