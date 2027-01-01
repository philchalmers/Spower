#' p-value from correlation simulation
#'
#' Generates correlated X-Y data and returns a p-value to assess the null
#' of no correlation in the population. The X-Y data are generated
#' assuming a bivariate normal distribution.
#'
#' @param n sample size
#' @param r correlation
#' @param rho population coefficient to test against, expressed on the
#'   scale of \code{method} (i.e., Pearson's \eqn{\rho}, Spearman's
#'   \eqn{\rho_s}, or Kendall's \eqn{\tau}). When non-zero a
#'   Fisher's z-transformation test is used (respecting \code{alternative}),
#'   with \eqn{Var(z) = 1/(n-3)} for Pearson, \eqn{1.06/(n-3)} for Spearman,
#'   and \eqn{0.437/(n-4)} for Kendall (Fieller, Hartley, and Pearson, 1957).
#'   Note that the default \code{gen_fun} generates bivariate normal data with
#'   Pearson correlation \code{r}, for which the population rank correlations
#'   are \eqn{\rho_s = (6/\pi)\arcsin(r/2)} and
#'   \eqn{\tau = (2/\pi)\arcsin(r)}
#' @param method method to use to compute the correlation
#'   (see \code{\link{cor.test}})
#' @param alternative character vector passed to \code{alternative} analysis function
#'   (most commonly, \code{'two.sided', 'greater', 'less'})
#' @param gen_fun function used to generate the required dependent bivariate data.
#'   Object returned must be a \code{matrix} with two columns and \code{n} rows.
#'   Default uses \code{\link{gen_r}} to generate conditionally
#'   dependent data from a bivariate normal distribution.
#'   User defined version of this function must include the argument \code{...}
#' @param return_analysis logical; return the analysis object for further
#'   extraction and customization? Note that if \code{rho != 0} the
#'   \code{p.value} and related element will be replaced with internally
#'   computed approximation versions
#' @param ... additional arguments to be passed to \code{gen_fun}. Not used
#'   unless a customized \code{gen_fun} is defined
#' @seealso \code{\link{gen_r}}
#' @references
#' Fieller, E. C., Hartley, H. O., & Pearson, E. S. (1957). Tests for rank
#' correlation coefficients. I. \emph{Biometrika, 44}(3/4), 470-481.
#' @return a single p-value
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @examples
#'
#' # 50 observations, .5 correlation
#' p_r(50, r=.5)
#' p_r(50, r=.5, method = 'spearman')
#'
#' # test against constant other than rho = .6
#' p_r(50, .5, rho=.60)
#'
#' # rank-based tests against non-zero null (rho on the Kendall tau scale)
#' p_r(50, .5, rho=.30, method='kendall')
#'
#' # return analysis model
#' p_r(50, .5, return_analysis=TRUE)
#' p_r(50, .5, rho=.60, return_analysis=TRUE)
#'
#' \donttest{
#'     # compare simulated results to pwr package
#'
#'     pwr::pwr.r.test(r=0.3, n=50)
#'     p_r(n=50, r=0.3) |> Spower()
#'
#'     pwr::pwr.r.test(r=0.3, power=0.80)
#'     p_r(n=interval(10, 200), r=0.3) |> Spower(power=.80)
#'
#'     pwr::pwr.r.test(r=0.1, power=0.80)
#'     p_r(n=interval(200, 1000), r=0.1) |> Spower(power=.80)
#'
#' }
#'
#' @export
p_r <- function(n, r, rho = 0, method = 'pearson', alternative = 'two.sided',
				gen_fun=gen_r, return_analysis = FALSE, ...) {
	alternative <- match.arg(alternative, c('two.sided', 'less', 'greater'))
	method <- match.arg(method, c('pearson', 'kendall', 'spearman'))
	dat <- gen_fun(n=n, r=r, ...)
	colnames(dat) <- c('x', 'y')
	out <- if(is.matrix(dat) && !return_analysis)
		cor.test(dat[,1], dat[,2], method=method, alternative=alternative)
	else cor.test(~ x + y, dat, method=method, alternative=alternative)
	if(rho != 0){
		N <- nrow(dat)
		z <- atanh(out$estimate)
		se <- switch(method,
			pearson = sqrt(1 / (N-3)),
			spearman = sqrt(1.06 / (N-3)),
			kendall = sqrt(0.437 / (N-4)))
		z0 <- atanh(rho)
		t <- (z - z0) / se
		out$null.value[] <- rho
		out$statistic[] <- t
		out$parameter[] <- Inf
		out$p.value <- switch(alternative,
			two.sided = pnorm(abs(t), lower.tail=FALSE)*2,
			greater = pnorm(t, lower.tail=FALSE),
			less = pnorm(t, lower.tail=TRUE))
	}
	if(return_analysis) return(out)
	p <- out$p.value
	p
}

#' @param means mean vector for data generation, of length 2.
#'   Defaults to \code{c(0,0)}
#' @rdname p_r
#' @export
gen_r <- function(n, r, means = c(0,0), ...){
	dat <- SimDesign::rmvnorm(n, mean = means,
							  sigma = matrix(c(1,r,r,1), 2, 2))
	dat
}
