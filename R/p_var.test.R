#' p-value from variance test simulation
#'
#' Generates one or more sets of continuous data group-level data
#' to perform a variance test, and return a p-value. One-sample tests use
#' \code{\link[EnvStats]{varTest}}. Multi-sample tests use
#' \code{\link{var.test}} (F-test), \code{\link[EnvStats]{varGroupTest}}
#' (Levene or uncorrected Bartlett), \code{\link{bartlett.test}} (corrected
#' Bartlett), or \code{\link{fligner.test}}, depending on \code{test}.
#'
#'
#' @param n sample size per group. Unequal group sizes may be specified
#'   via \code{n.ratios}
#' @param vars a vector of variances to use for each group; length of 1 for
#'   one-sample tests
#' @param n.ratios allocation ratios reflecting the sample size ratios.
#'   Default of 1 sets the groups to be the same size (n * n.ratio)
#' @param alternative character vector passed to \code{alternative} analysis function
#'   (most commonly, \code{'two.sided', 'greater', 'less'}). One-sided
#'   tests are only available for the two-sample \code{test = 'F'}
#' @param test type of test to use in multi-sample applications.
#'   Can be \code{'F'} (two-sample only, via \code{\link{var.test}}),
#'   \code{'Levene'}, \code{'Bartlett'}, or \code{'Fligner'}. Default
#'   (\code{NULL}) uses \code{'F'} for two-sample tests and \code{'Levene'}
#'   for three or more groups
#' @param sigma2 population variance to test against in one-sample test
#' @param correct logical; use correction when \code{test = 'Bartlett'}?
#' @param gen_fun function used to generate the required data.
#'   Object returned must be a \code{data.frame} with the column \code{"DV"}
#'   and, for multi-sample tests, the column \code{"group"}.
#'   Default uses \code{\link{gen_var.test}}.
#'   User defined version of this function must include the argument \code{...}
#' @param return_analysis logical; return the analysis object for further
#'   extraction and customization?
#'
#' @param ... additional arguments to be passed to \code{gen_fun}. Not used
#'   unless a customized \code{gen_fun} is defined
#'
#' @seealso \code{\link{gen_var.test}}
#' @return a single p-value
#' @export
#' @importFrom EnvStats varTest varGroupTest
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @examples
#'
#' # one sample
#' p_var.test(100, vars=10, sigma2=9)
#'
#' # return analysis object
#' p_var.test(100, vars=10, sigma2=9, return_analysis = TRUE)
#'
#' # two sample (F-test by default)
#' p_var.test(100, vars=c(10, 12))
#' p_var.test(100, vars=c(10, 12), test = 'Levene')
#'
#' # three sample
#' p_var.test(100, vars=c(10, 9, 11))
#' p_var.test(100, vars=c(10, 9, 11), test = 'Fligner')
#' p_var.test(100, vars=c(10, 9, 11), test = 'Bartlett')
#'
#' \donttest{
#'   # power to detect three-group variance differences
#'   p_var.test(n=100, vars=c(10,9,11)) |> Spower()
#'
#'   # sample size per group to achieve 80% power
#'   p_var.test(n=interval(100, 2000), vars=c(10,9,11)) |> Spower(power=.80)
#' }
#'
p_var.test <- function(n, vars, n.ratios = rep(1, length(vars)),
					   sigma2 = 1, alternative = 'two.sided',
					   test = NULL, correct = TRUE,
					   gen_fun=gen_var.test, return_analysis = FALSE,
					   ...){
	k <- length(vars)
	if(is.null(test))
		test <- if(k == 2) 'F' else 'Levene'
	test <- match.arg(test, c('F', 'Levene', 'Bartlett', 'Fligner'))
	if(k > 2 && test == 'F')
		stop('test = \'F\' only available for two-sample tests', call.=FALSE)
	if(k > 1 && test != 'F' && alternative != 'two.sided')
		stop('One-sided tests only available for test = \'F\'', call.=FALSE)
	dat <- gen_fun(n=n, n.ratios=n.ratios, vars=vars, ...)
	if(!return_analysis && k > 1 && test == 'Levene'){
		p <- p_levene(dat$DV, dat$group)
		if(!is.na(p)) return(p)
	}
	res <- if(k == 1){
		EnvStats::varTest(dat$DV, sigma.squared = sigma2,
						  alternative=alternative)
	} else {
		switch(test,
			   F = if(return_analysis) with(dat, var.test(DV ~ group, alternative=alternative)) else {
			   	x <- split(dat$DV, dat$group)
			   	var.test(x[[1L]], x[[2L]], alternative=alternative)
			   },
			   Fligner = with(dat, fligner.test(DV ~ group)),
			   Bartlett = if(correct) with(dat, bartlett.test(DV ~ group)) else
			   	with(dat, EnvStats::varGroupTest(DV ~ group, test=test,
			   								 correct=FALSE)),
			   with(dat, EnvStats::varGroupTest(DV ~ group, test=test)))
	}
	if(return_analysis) return(res)
	p <- unname(res$p.value)
	p
}

#' @rdname p_var.test
#' @export
gen_var.test <- function(n, vars, n.ratios = rep(1, length(vars)), ...){
	sds <- sqrt(vars)
	dat <- if(length(sds) == 1){
		data.frame(DV=rnorm(n, sd=sds))
	} else {
		dv <- lapply(1:length(sds), \(i){
			rnorm(group_n(n, n.ratios[i]), sd=sds[i])
		})
		group <- rep(paste0('G', 1:length(sds)), times=group_n(n, n.ratios))
		data.frame(DV=unlist(dv), group=group)
	}
	dat
}
