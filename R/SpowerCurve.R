#' Draw power curve from simulation functions
#'
#' \code{\link{SpowerCurve}} draws power curves that either a) estimate the
#' power given a
#' set of varying conditions or b) solves a set of root conditions
#' given fixed values of power. Confidence/predicted confidence intervals are
#' included in the output to reflect the estimate uncertainties, though note
#' that fewer replications/iterations are used compared to
#' \code{\link{Spower}} as the goal is visualization of competing
#' variable inputs rather than precision of a given input.
#'
#' @param ... first expression input must be identical to \code{...} in
#'   \code{\link{Spower}}, while the remaining named inputs must match
#'   the arguments to this expression to indicate which variables should
#'   be modified in the resulting power curves. Providing \code{NA} values
#'   is also supported to solve the missing component.
#'
#'   Note that only the first three named arguments will be plotted
#'   using the x-y, colour, and facet wrap aesthetics, respectively. However,
#'   if necessary the data can be extracted for further visualizations via
#'   \code{\link[ggplot2]{ggplot_build}} to provide more customized control
#'
#' @inheritParams Spower
#'
#' @param batch if \code{\link{SpowerBatch}} were previously used to perform
#'   the computations
#'   then this information can be provided to this \code{batch} argument to
#'   avoid recomputing
#' @param plotCI logical; include confidence/predicted confidence intervals
#'   in plots?
#' @param replications number of replications to use for each condition when
#'   estimating power. Default is 2500
#' @param maxiter maximum number of stochastic root-solving iterations for each
#'   condition. Default is 50
#' @param plotly logical; draw the graphic into the interactive \code{plotly}
#'   interface? If \code{FALSE} the ggplot2 object will be returned instead
#' @param target.power (optional) numeric vector of power levels (e.g., \code{.80})
#'   to mark with horizontal reference lines. Only applicable when power is
#'   on the y-axis (i.e., when \code{power = NA})
#' @return a ggplot2 object automatically rendered with
#'   \code{plotly} for interactivity
#' @import ggplot2
#' @importFrom plotly ggplotly
#' @export
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#'
#' @seealso \code{\link{Spower}}, \code{\link{SpowerBatch}}
#'
#' @examples
#' \donttest{
#'
#' ##############################################
#' # SpowerCurve() examples
#' ##############################################
#'
#' # estimate power given varying sample sizes
#' gg <- p_t.test(d=0.2) |> SpowerCurve(n=c(30, 90, 270, 550))
#'
#' # Output ggplot2 object (rendered with plotly); hence, can be modified
#' library(ggplot2)
#' gg + geom_text(aes(label=power), size=5, colour='red', nudge_y=.05) +
#'   ylab(expression(1-beta)) + theme_grey()
#'
#' # mark the sample sizes that reach 80% power
#' p_t.test(d=0.2) |> SpowerCurve(n=c(30, 90, 270, 550), target.power=.80)
#'
#' # Increase precision by using 5000 replications (default is 2500). Parallel
#' #   computations generally recommended in this case to save time
#' p_t.test(d=0.2) |> SpowerCurve(n=c(30, 90, 270, 550),
#'                                replications=5000, parallel=TRUE, ncores=2)
#'
#' # estimate sample sizes given varying power
#' p_t.test(n=NA, d=0.2) |>
#'   SpowerCurve(power=c(.2, .4, .6, .8), interval=c(10, 1000))
#'
#' # get information from last printed graphic instead of saving
#' gg <- last_plot()
#' gg + coord_flip() # flip coordinates to put power on y-axis
#'
#' # estimate power varying d
#' p_t.test(n=50) |> SpowerCurve(d=seq(.1, 1, by=.2))
#'
#' # estimate d varying power
#' p_t.test(n=50, d=NA) |>
#'   SpowerCurve(power=c(.2, .4, .6, .8), interval=c(.01, 1))
#'
#' # estimate n at constant power while varying three inputs:
#' #   d (x-axis), alternative (colour), and allocation ratio n2_n1 (facets)
#' p_t.test(n=NA) |>
#'   SpowerCurve(d=c(.3, .5, .8), alternative=c('two.sided', 'greater'),
#'               n2_n1=c(1, 2), power=.80, interval=c(10, 500))
#'
#'
#' #####
#'
#' # vary two inputs instead of one (second input uses colour aesthetic)
#' p_t.test() |> SpowerCurve(n=c(30, 90, 270, 550),
#'                          d=c(.2, .5, .8))
#'
#' # extract data for alternative presentations
#' build <- ggplot_build(last_plot())
#' build
#'
#' df <- build$plot$data
#' head(df)
#' ggplot(df, aes(n, power, linetype=d)) + geom_line()
#'
#' # vary three arguments (third uses facet_wrap ... any more than that and
#' #   you're on your own!)
#' p_t.test() |> SpowerCurve(n=c(30, 90, 270, 550),
#'                          d=c(.2, .5, .8),
#'                          var.equal=c(FALSE, TRUE))
#'
#' ########################################
#'
#' # If objects were precomputed using SpowerBatch() then
#' #  these can be plotted instead
#' p_t.test(d=0.2) |>
#'   SpowerBatch(n=c(30, 90, 270, 550), replications=1000) -> nbatch
#' nbatch
#' as.data.frame(nbatch)
#'
#' # plot the results, but avoid further computations
#' SpowerCurve(batch=nbatch)
#'
#'
#' ##################
#' # estimate n at constant power while varying three inputs:
#'
#' # d (x-axis), alternative (colour), and allocation ratio n2_n1 (facets)
#' p_t.test(n=NA) |>
#'  	SpowerCurve(d=c(.3, .5, .8), alternative=c('two.sided', 'greater'),
#'  				n2_n1=c(1, 2), power=.80, interval=c(10, 500))
#'
#' }
#'
SpowerCurve <- function(..., interval = NULL, power = NA,
					   sig.level=.05, sig.direction = 'below', replications=2500, integer,
					   plotCI=TRUE, plotly=TRUE, target.power = NULL, parallel = FALSE, cl = NULL, packages = NULL,
					   ncores = parallelly::availableCores(omit = 1L),
					   predCI = 0.95, predCI.tol = .01, verbose = interactive(),
					   check.interval=FALSE, maxiter=50, wait.time = NULL,
					   select = NULL, batch = NULL, control = list())
{
	if(!is.null(target.power))
		stopifnot('target.power must be between 0 and 1' = is.numeric(target.power) &&
				  	all(target.power > 0 & target.power < 1))
	if(!is.null(target.power) && is.null(batch) && !all(is.na(power)))
		stop('target.power only applicable when power is estimated (power = NA)',
			 call.=FALSE)
	# as in Spower(), search until wait.time is reached unless maxiter is supplied
	if(!is.null(wait.time) && missing(maxiter)) maxiter <- 150
	if(parallel){
		if(is.null(cl)){
			cl <- mirai::make_cluster(ncores)
			on.exit(mirai::stop_cluster(cl), add = TRUE)
		}
		if(verbose)
			message(sprintf("\nNumber of cores used in cluster: %i", length(cl)))
	}
	if(is.null(batch)){
		dots <- match.call(expand.dots = FALSE)$...
		if(any(is.na(sig.level)))
			stop('solving for sig.level not yet supported', call.=FALSE)
		expr <- dots[[1]]
		expr <- match.call(eval(expr[[1]], envir = parent.frame(1)), expr)
		pick <- if(length(dots) > 1) names(dots[-1]) else NULL
		# evaluate the varying inputs in the caller's frame (not only the global env)
		dots[-1] <- lapply(dots[-1], eval, envir = parent.frame(1))
		if(all(is.na(power))){
			conditions <- do.call(SimDesign::createDesign, c(dots[-1], sig.level=list(sig.level), power=list(power)))
		} else {
			if(is.null(interval))
				stop('search interval must be included', call.=FALSE)
			lst_expr <- as.list(expr)[-1]
			if(length(lst_expr))
				lst_expr <- lst_expr[sapply(lst_expr, \(x) is.atomic(x) || is.list(x))]
			conditions <- do.call(SimDesign::createDesign, c(lst_expr,
															 dots[-1],
															 sig.level=list(sig.level),
															 power=list(power)))
		}
		if(!all(rowSums(is.na(conditions)) == 1))
			stop('Exactly *one* argument must be set to \'NA\' in SpowerCurve(..., power, sig.level)',
				 call.=FALSE)
		power <- conditions$power
		sig.level <- conditions$sig.level
		if(!is.na(power[1]) && length(unique(power)) == 1L &&
		   length(unique(sig.level)) > 1L)
			stop('varying sig.level with constant power not yet supported',
				 call.=FALSE)
		if(!is.na(power[1])){
			if(missing(integer)){
				integer <- !(has.decimals(interval) || diff(interval) < 5)
				if(!integer && verbose)
					message('\nUsing continuous search interval (integer = FALSE).')
			}
		} else integer <- FALSE
		control$nparent <- 2
		out <- vector('list', nrow(conditions))
		for(i in 1:length(out)){
			row <- conditions[i, ]
			tmpexpr <- expr
			if(length(pick))
				tmpexpr[pick] <- row_inputs(row, pick)
			out[[i]] <- do.call(Spower, c(tmpexpr,
										  list(power=power[i], sig.level=sig.level[i], beta_alpha=NULL,
										  interval=interval, integer=integer, replications=replications,
										  parallel=parallel, cl=cl, packages=packages, predCI=predCI, predCI.tol=predCI.tol,
										  verbose=verbose, check.interval=check.interval, sig.direction=sig.direction,
										  maxiter=maxiter, wait.time=wait.time, select=select, control=control)))
		}
		# allows getLastSpower() to be passed to SpowerCurve(batch)
		names(out) <- paste0('CONDITION_', 1:length(out))
		class(out) <- 'SpowerBatch'
		attr(out[[1]], 'Spower_extra')$full_conditions <- conditions
		.SpowerEnv$lastSim <- out
	} else {
		out <- batch
		conditions <- attr(out[[1]], 'Spower_extra')$full_conditions
	}
	cnms <- colnames(conditions)
	solved <- cnms[is.na(conditions[1,])]	# 'power' or the solved input
	varies <- vapply(cnms, \(nm) length(unique(conditions[[nm]])) > 1L, logical(1L))
	df <- do.call(rbind, lapply(unclass(out), \(x){
		class(x) <- 'data.frame'
		x
	}))
	main <- "Power Curve"
	if(solved == 'power'){
		# only the first output is plotted when the experiment returns several
		CI <- t(sapply(out, \(x) summary(x)$power.CI[1L, ]))
		if(is.null(df$power))
			df$power <- df[[grep('^power', colnames(df))[1L]]]
		inputs <- setdiff(cnms, c('sig.level', 'power'))
		if(varies[['sig.level']]) inputs <- c(inputs, 'sig.level')
	} else {
		if(!is.null(target.power))
			stop('target.power only applicable when power is estimated (power = NA)',
				 call.=FALSE)
		CI <- t(sapply(out, \(x) summary(x)$predCIs_root))
		# inputs that actually vary (fixed inputs from the expression are dropped)
		inputs <- setdiff(cnms[varies], c(solved, 'sig.level', 'power'))
		if(varies[['power']])
			inputs <- c('power', inputs)
		else {
			main <- sprintf("Constant Power (%.3f)", conditions$power[1])
			if(varies[['sig.level']])
				stop('varying sig.level with constant power not yet supported',
					 call.=FALSE)
			if(!length(inputs)) inputs <- setdiff(cnms, solved)[1L]
		}
	}
	# list inputs (e.g., vectors of means) are labelled by their values
	islist <- vapply(df, is.list, logical(1L))
	df[islist] <- lapply(df[islist], \(x){
		x <- vapply(x, \(val) deparse1(unname(val)), character(1L))
		factor(x, levels=unique(x))
	})
	df$CI.low <- unname(CI[,1])
	df$CI.high <- unname(CI[,2])
	gg <- draw_curve(df, inputs=inputs, y=solved, main=main, plotCI=plotCI,
					 target.power=target.power)
	if(verbose && is.null(batch)){
		cat('\nSpowerCurve estimates:\n\n')
		tab <- df[, unique(c(inputs, solved, 'CI.low', 'CI.high'))]
		print(tab, digits=3, row.names=FALSE)
	}
	if(plotly){
		print(plotly::ggplotly(gg))
		return(invisible(gg))
	}
	gg
}

# x-y, colour, and facet aesthetics are given to the first three inputs
draw_curve <- function(df, inputs, y, main, plotCI, target.power = NULL){
	CI.low <- CI.high <- NULL # for check
	lab <- \(nm) if(nm == 'power') 'Power' else nm
	if(length(inputs) > 1L){
		df[[inputs[2L]]] <- factor(df[[inputs[2L]]])
		gg <- ggplot(df, aes(.data[[inputs[1L]]], .data[[y]],
							 color=.data[[inputs[2L]]],
							 fill=.data[[inputs[2L]]]))
		cols <- curve_colours(nlevels(df[[inputs[2L]]]))
		gg <- gg + scale_colour_manual(values=cols) + scale_fill_manual(values=cols) +
			labs(colour=lab(inputs[2L]), fill=lab(inputs[2L]))
		if(length(inputs) > 2L)
			gg <- gg + facet_wrap( ~ .data[[inputs[3L]]],
								   labeller=as_labeller(\(x) paste(inputs[3L], '=', x)))
	} else gg <- ggplot(df, aes(.data[[inputs[1L]]], .data[[y]]))
	# lines also connect the levels of a discrete x-axis
	if(!is.numeric(df[[inputs[1L]]]))
		gg <- gg + if(length(inputs) > 1L) aes(group=.data[[inputs[2L]]]) else aes(group=1)
	if(!is.null(target.power))
		gg <- gg + geom_hline(yintercept=target.power, linetype='dotted',
							  colour='grey30')
	if(plotCI)
		gg <- gg + if(length(inputs) > 1L)
			geom_ribbon(aes(ymin=CI.low, ymax=CI.high), alpha=.2, linetype='dashed')
		else
			geom_ribbon(aes(ymin=CI.low, ymax=CI.high), alpha=.2, linetype='dashed',
						colour='black')
	gg + geom_line() + geom_point() + ggtitle(main) +
		labs(x=lab(inputs[1L]), y=lab(y)) + theme_bw() +
		theme(plot.title = element_text(hjust = 0.5))
}

# colour-blind safe (Okabe-Ito) colours, falling back to viridis for many levels
curve_colours <- function(n){
	cols <- c('#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9')
	if(n <= length(cols)) cols[seq_len(n)]
	else grDevices::hcl.colors(n + 1L, 'viridis')[seq_len(n)]
}
