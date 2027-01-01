#' Update compromise or prospective/post-hoc power analysis without re-simulating
#'
#' When a power or compromise analysis was performed in
#' \code{\link{Spower}} this function can be used to
#' update the compromise or power criteria without the need for re-simulating
#' the experiment. For compromise analyses a \code{beta_alpha} criteria
#' must be supplied, while for prospective/post-hoc power analyses the \code{sig.level}
#' must be supplied (exactly one of the two). Supplying \code{sig.level} to
#' an object from a compromise analysis converts it into a
#' prospective/post-hoc power result at that fixed \code{sig.level}.
#'
#' @param object object returned from \code{\link{Spower}} where \code{power}
#'   was estimated or the \code{beta_alpha} criteria were supplied
#' @param beta_alpha Type II/Type I error ratio
#' @param sig.level Type I error rate (alpha)
#' @param predCI confidence interval precision (see \code{\link{Spower}} for
#'   similar input). Defaults to the value stored in \code{object}
#' @param ... arguments to be passed
#' @return object of class \code{Spower} with updated information
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#'
#' @export
#'
#' @examples
#' \donttest{
#'
#' ########
#' ## Prospective power analysis update
#'
#' # Estimate power using sig.level = .05 (default)
#' out <- p_t.test(n = 50, d = .5) |> Spower()
#'
#' # update power estimate given sig.level=.01 and .20
#' update(out, sig.level=.01)
#' update(out, sig.level=.20)
#'
#'
#' ########
#' ## Compromise analysis update
#'
#' # Solve beta/alpha ratio to specific error trade-off constant
#' out <- p_t.test(n = 50, d = .5) |> Spower(beta_alpha = 2)
#'
#' # update beta_alpha criteria without re-simulating
#' update(out, beta_alpha=4)
#'
#' # also works if compromise not initially run but prospective/post-hoc power was
#' out <- p_t.test(n = 50, d = .5) |> Spower()
#' update(out, beta_alpha=4)
#'
#' }
#'
#' @importFrom stats update


#' @rdname update
#' @export
update.Spower <- function(object, sig.level, beta_alpha = NULL, predCI, ...){
	if(inherits(object, 'SimSolve'))
		stop('update() only supports prospective/post-hoc or compromise analyses',
			 call.=FALSE)
	if(missing(predCI)){
		predCI <- attr(object, 'Spower_extra')$predCI
		if(is.null(predCI)) predCI <- .95
	}
	if(!is.null(beta_alpha) && !missing(sig.level))
		stop('Supply either sig.level or beta_alpha, not both', call.=FALSE)
	if(is.null(beta_alpha) && missing(sig.level))
		stop('Must specify either sig.level or beta_alpha', call.=FALSE)
	ret <- if(!is.null(beta_alpha)){
		updateCompromise(object, beta_alpha=beta_alpha, predCI=predCI)
	} else {
		update_sig.level(object, sig.level=sig.level, predCI=predCI)
	}
	ret
}

updateCompromise <- function(x,  beta_alpha = NULL, predCI = .95){
	if(identical(attr(x, 'Spower_extra')$sig.direction, 'above'))
		stop('Compromise analyses (beta_alpha) not supported with sig.direction = \'above\'',
			 call.=FALSE)
	ret <- x
	conditions <- attr(x, 'Spower_extra')$conditions
	conditions$beta_alpha <- NULL
	root <- solve_compromise(beta_alpha, sim=ret, Design=conditions,
							 Summarise=Internal_Summarise4Compromise,
							 fixed_objects=Spower_fixed_objects(x))
	ret$sig.level <- root
	# only the first output is used
	ret <- replace_power(ret, c(power=1 - beta_alpha * root))
	conditions <- replace_power(conditions, c(power=NA))
	conditions$sig.level <- as.numeric(NA)
	conditions$beta_alpha <- beta_alpha
	attr(ret, 'Spower_extra')$conditions <- conditions
	attr(ret, 'Spower_extra')$beta_alpha <- beta_alpha
	attr(ret, 'Spower_extra')$predCI <- predCI
	# update stored power CI to reflect the compromise solution
	alpha <- 1 - predCI
	CI <- wilson_CI(ret$power, n=ret$REPLICATIONS, level=predCI)
	CI <- matrix(CI, nrow=1L,
				 dimnames=list('power', paste0('CI_', c(alpha/2, predCI+alpha/2)*100)))
	attr(ret, 'extra_info')$power.CI <- CI
	ret
}

update_sig.level <- function(x, sig.level, predCI=.95){
	stopifnot(length(sig.level) == 1L && sig.level > 0 && sig.level < 1)
	x$sig.level <- attr(x, "Spower_extra")$conditions$sig.level <- sig.level
	# no longer a compromise analysis
	attr(x, "Spower_extra")$conditions$beta_alpha <- NULL
	attr(x, "Spower_extra")$beta_alpha <- NULL
	tmp <- resummarise_Spower(x, summarise=Internal_Summarise.Full,
							  Design=attr(x, 'Spower_extra')$conditions,
							  fixed_objects=Spower_fixed_objects(x))
	alpha <- 1 - predCI
	replications <- x$REPLICATIONS
	pwrnms <- names(tmp)[grepl('^power', names(tmp))]
	CI.lst <- lapply(pwrnms, \(pwrnm){
		wilson_CI(tmp[[pwrnm]], n=replications, level=predCI)
	})
	CI <- do.call(rbind, CI.lst)
	rownames(CI) <- pwrnms
	x <- replace_power(x, tmp[pwrnms])
	attr(x, 'Spower_extra')$conditions <-
		replace_power(attr(x, 'Spower_extra')$conditions, 0 * tmp[pwrnms] + NA)
	colnames(CI) <- paste0('CI_', c(alpha/2, predCI+alpha/2)*100)
	attr(x, 'extra_info')$power.CI <- CI
	attr(x, 'Spower_extra')$predCI <- predCI
	x
}
