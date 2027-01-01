.SpowerEnv <- new.env(parent = emptyenv())

#' Get previously evaluated Spower execution
#'
#' If the result of \code{\link{Spower}} or \code{\link{SpowerBatch}} was not stored into
#' an object this function will retrieve the last evaluation.
#'
#' @return the last object returned from \code{\link{Spower}} or \code{\link{SpowerBatch}}
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @export
#'
getLastSpower <- function() .SpowerEnv$lastSim

#' Evaluate whether parameter is outside a given confidence interval
#'
#' Returns \code{TRUE} if parameter reflecting a null hypothesis
#' falls outside a given confidence interval. This is an alternative approach
#' to writing an experiment that returns a p-value.
#'
#' @param P0 parameter to evaluate
#' @param CI confidence interval
#' @return logical
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @seealso \code{\link{is.CI_within}}, \code{\link{Spower}}
#' @export
#' @examples
#'
#' p0 <- .3
#' CI <- c(.2, .4)
#' is.outside_CI(p0, CI)
#'
#' # complement indicates if p0 is within CI
#' !is.outside_CI(p0, CI)
#'
#'
is.outside_CI <- function(P0, CI){
	stopifnot(length(P0) == 1 && length(CI) == 2)
	P0 < CI[1] || CI[2] < P0
}

#' Evaluate whether a confidence interval is within a tolerable interval
#'
#' Return \code{TRUE} if an estimated confidence interval falls within
#' a tolerable \code{interval} range. Typically used for
#' equivalence, superiority, or non-inferiority testing.
#'
#' @param CI estimated confidence interval (length 2)
#' @param interval tolerable interval range (length 2)
#' @return logical
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#' @seealso \code{\link{is.outside_CI}}, \code{\link{Spower}}
#' @export
#'
#' @examples
#'
#' CI <- c(.2, .4)
#' LU <- c(.1, .3)
#' is.CI_within(CI, LU)        # not within tolerable interval
#' is.CI_within(CI, c(0, .5))  # is within wider interval
#'
#' # complement indicates if CI is outside interval
#' !is.CI_within(CI, LU)
#'
#' #####
#' # for superiority test
#' is.CI_within(CI, c(.1, Inf))  # CI is within tolerable interval
#'
#' # for inferiority test
#' is.CI_within(CI, c(-Inf, .3))  # CI is not within tolerable interval
#'
is.CI_within <- function(CI, interval){
	stopifnot(length(interval) == 2 && length(CI) == 2)
	interval[1] < CI[1] && CI[2] < interval[2]
}

# proportion of significant results in each column. Logical outputs are already
# significance flags, so sig.level and sig.direction only apply to numeric outputs
rejection_rate <- function(results, sig.level, sig.direction = NULL){
	if(is.logical(results)) return(colMeans(results, na.rm=TRUE))
	ret <- SimDesign::EDR(results, alpha=sig.level)
	if(identical(sig.direction, 'above')) ret <- 1 - ret
	flags <- attr(results, 'flags')
	if(any(flags)) ret[flags] <- colMeans(results[ , flags, drop=FALSE], na.rm=TRUE)
	ret
}

# apply Spower(..., select) and check for list outputs
select_results <- function(results, fixed_objects){
	if(!is.data.frame(results) && is.list(results) && is.null(fixed_objects$select))
		stop('Returning list in experiment requires using Spower(..., select)', call.=FALSE)
	if(!is.null(fixed_objects$select)){
		if(!is.data.frame(results) && is.list(results)){
			flags <- unlist(lapply(results[[1L]][fixed_objects$select],
								   \(x) rep(is.logical(x), length(x))))
			results <- do.call(rbind, lapply(results, \(x) do.call(c, x[fixed_objects$select])))
			attr(results, 'flags') <- flags
			return(results)
		}
		results <- results[ ,fixed_objects$select, drop=FALSE]
	}
	flags <- if(is.data.frame(results)) vapply(results, is.logical, logical(1L))
	results <- as.matrix(results)
	# logical columns are coerced to 0/1 when combined with numeric columns
	attr(results, 'flags') <- flags
	results
}

# Used when solving. Only the first (selected) output is summarised because SimSolve()
# pools everything returned here when fitting its interpolation model
Internal_Summarise <- function(condition, results, fixed_objects) {
	results <- select_results(results, fixed_objects)
	flags <- attr(results, 'flags')[1L]
	results <- results[ , 1L, drop=FALSE]
	attr(results, 'flags') <- flags
	c(power = unname(rejection_rate(results, condition$sig.level,
									fixed_objects$sig.direction)))
}

Internal_Summarise.Full <- function(condition, results, fixed_objects) {
	results <- select_results(results, fixed_objects)
	ret <- rejection_rate(results, condition$sig.level, fixed_objects$sig.direction)
	if(length(ret) == 1L) ret <- unname(ret)
	c(power = ret)
}

Internal_Summarise4Compromise <- function(condition, results, fixed_objects = NULL) {
	results <- select_results(results, fixed_objects)
	if(is.logical(results) || isTRUE(attr(results, 'flags')[[1L]]))
		stop('Compromise analyses (beta_alpha) require p-value outputs, not logicals',
			 call.=FALSE)
	rate <- SimDesign::EDR(results[,1], alpha=condition$sig.level)
	ret <- c(beta_alpha = unname((1-rate) / condition$sig.level))
	ret
}

# fixed_objects required to re-summarise a stored Spower object
Spower_fixed_objects <- function(x){
	extra <- attr(x, 'Spower_extra')
	list(sig.direction=extra$sig.direction, select=extra$select)
}

# re-summarise the stored replications of a (single-condition) Spower object.
resummarise_Spower <- function(x, summarise, Design, fixed_objects = NULL){
	results <- SimDesign::SimExtract(x, 'results')
	if(is.data.frame(results)){
		dnms <- attr(x, 'design_names')$design
		if(is.null(dnms)) dnms <- colnames(Design)
		results <- as.data.frame(results)[ , !(colnames(results) %in% dnms),
										   drop=FALSE]
	}
	summarise(condition=Design[1L, , drop=FALSE], results=results,
			  fixed_objects=fixed_objects)
}

# inputs for one condition. Elements of list columns (e.g., vectors of means) are unwrapped
row_inputs <- function(row, pick)
	lapply(stats::setNames(pick, pick), \(nm){
		x <- row[[nm]]
		if(is.list(x)) x[[1L]] else x
	})

# combine the stored replications from two Spower objects
combine_stored_results <- function(new, old){
	if(is.data.frame(new)) return(rbind(new, old))
	ret <- list(c(new[[1L]], old[[1L]]))
	names(ret) <- names(new)
	ret
}

has.decimals <- function(x){
	intx <- as.integer(x)
	isTRUE(any(abs(x - intx) > 0))
}

# group sizes given the allocation ratios. Guards against floating point results just
# below an integer (e.g., 100 * 1.15 = 114.99...), which are otherwise truncated
group_n <- function(n, ratio) floor(n * ratio + 1e-8)

# compute beta/alpha ratio given different alpha
compromise <- function(alpha, sim, Design, Summarise, fixed_objects = NULL){
	Design$sig.level <- alpha
	out <- resummarise_Spower(sim, summarise=Summarise, Design=Design,
							  fixed_objects=fixed_objects)
	unname(out['beta_alpha'])
}

compromise_root <- function(alpha, beta_alpha, ...)
	compromise(alpha, ...) - beta_alpha

# solve the sig.level giving the target beta/alpha ratio
solve_compromise <- function(beta_alpha, ...){
	range <- c(.0001, .9999)
	ends <- sapply(range, compromise_root, beta_alpha=beta_alpha, ...)
	if(ends[1L] < 0)
		stop('No sig.level above .0001 gives this beta_alpha ratio because the power is too ',
			 'close to 1. Use a smaller sample/effect size, or a smaller beta_alpha', call.=FALSE)
	if(ends[2L] > 0)
		stop('No sig.level below .9999 gives this beta_alpha ratio. Use a larger beta_alpha',
			 call.=FALSE)
	uniroot(compromise_root, range, beta_alpha=beta_alpha, ...)$root
}

# replace the power estimates, whose number of columns may have changed
replace_power <- function(x, power){
	old <- grep('^power($|\\.)', names(x))
	extra <- setdiff(names(x)[old], names(power))
	x[names(power)] <- as.list(power)
	x[extra] <- NULL
	# estimates are stored in front of the simulation information
	info <- match('REPLICATIONS', names(x))
	pick <- names(x) %in% names(power)
	if(!is.na(info)){
		front <- setdiff(seq_len(info - 1L), which(pick))
		back <- setdiff(info:length(x), which(pick))
		x <- x[c(front, which(pick), back)]
	}
	x
}


# degenerate tables (e.g., no successes in any group) give an undefined statistic.
# These samples cannot reject H0, so are kept as p = 1 rather than being re-drawn
defined_p <- function(p) if(is.nan(p)) 1 else p

# convert r to d
r2d <- function(rho, n0, n1){
	N <- n0 + n1
	d <- (N*rho) / sqrt(n0*n1*(1-rho^2))
	d
}

parent_env_fun <- function(level=2){
	ret <- NULL
	for(lev in level:2){
		nms <- ls(envir = parent.frame(lev))
		ret <- c(ret, nms)
	}
	ret
}

# Wilson confidence interval for an estimated rate
wilson_CI <- function(p, n, level = .95){
	z <- qnorm(1 - (1 - level)/2)
	centre <- (p + z^2/(2*n)) / (1 + z^2/n)
	width <- z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / (1 + z^2/n)
	pmin(pmax(centre + c(-1, 1) * width, 0), 1)
}

# power, sig.level, and predCI must be single values between 0 and 1
check_rate <- function(x, allow.NA = TRUE){
	nm <- deparse(substitute(x))
	ok <- length(x) == 1L &&
		((allow.NA && is.na(x)) || (is.numeric(x) && !is.na(x) && x > 0 && x < 1))
	if(!ok) stop(sprintf('%s must be a single value between 0 and 1 (e.g., %s)', nm,
						 c(power='.80', sig.level='.05', predCI='.95')[[nm]]), call.=FALSE)
	invisible(NULL)
}

# print cli output via cat()
cat_cli <- function(expr) cat(cli::cli_format_method(expr), sep='\n')

format_time <- function(seconds){
	seconds <- as.integer(seconds)
	sprintf('%02d:%02d:%02d', seconds %/% 3600L, (seconds %% 3600L) %/% 60L,
			seconds %% 60L)
}



#' @rdname Spower
#' @param lower lower bound for stochastic search interval. If input
#'   contains a decimal then \code{Spower(..., integer)} will be
#'   set to \code{FALSE}
#' @param upper upper bound for stochastic search interval. If input
#'   contains a decimal then \code{Spower(..., integer)} will be
#'   set to \code{FALSE}
#' @export
interval <- function(lower, upper, integer,
					 check.interval = FALSE){
	ret <- c(lower, upper)
	class(ret) <- 'Spower_interval'
	if(missing(integer))
		integer <- !(has.decimals(ret) || diff(ret) < 5)
	stopifnot(is.logical(integer))
	attr(ret, 'integer') <- integer
	attr(ret, 'check.interval') <- check.interval
	ret
}
