#' Simulation-based Power Analyses
#'
#' General purpose function that provides power-focused estimates for
#' a priori, prospective/post-hoc, compromise, sensitivity, and criterion
#' power analysis. Function provides a general wrapper to the
#' \code{SimDesign} package's \code{\link[SimDesign]{runSimulation}} and
#' \code{\link[SimDesign]{SimSolve}} functions. As such, parallel processing is
#' automatically supported, along with progress bars,
#' (predicted) confidence intervals for the results estimates,
#' safety checks, and more.
#'
#' Five types of power analysis flavors can be performed with \code{Spower},
#' which are triggered based on which supplied input is set to
#' missing (\code{NA}):
#'
#' \describe{
#'    \item{A Priori}{Solve for a missing sample size component
#'      (e.g., \code{n}) to achieve a specific target power rate}
#'    \item{Prospective and Post-hoc}{Estimate the power rate given a set of
#'      fixed conditions. If estimates of effect sizes and other empirical
#'      characteristics (e.g., observed sample size) are supplied this results
#'       in observed/retrospective power (not recommended), while if only
#'      sample size is included as the observed quantity, but the effect
#'      sizes are treated as unknown, then this results in post-hoc
#'      power (Cohen, 1988)}
#'    \item{Sensitivity}{Solve a missing effect size value as a function of
#'      the other supplied constant components}
#'    \item{Criterion}{Solve the error rate (argument \code{sig.level}) as a
#'      function of the other supplied constant components}
#'    \item{Compromise}{Solve a Type I/Type II error trade-off ratio as a
#'      function of the other supplied constant components and the
#'      target ratio \eqn{q = \beta/\alpha} (argument \code{beta_alpha})}
#' }
#'
#'  To understand how the package is structured, the first expression in
#'  the \code{...} argument, which contains the simulation experiment
#'  definition for a single sample,
#'  is passed to either \code{\link[SimDesign]{SimSolve}} or
#'  \code{\link[SimDesign]{runSimulation}} depending on which element (including
#'  the \code{power} and \code{sig.level} arguments) is set to \code{NA}.
#'  For instance, \code{Spower(p_t.test(n=50, d=.5))} will perform a
#'  prospective/post-hoc power evaluation since \code{power = NA} by default,
#'  while \code{Spower(p_t.test(n=NA, d=.5), power = .80)} or,
#'  equivalently, \code{Spower(p_t.test(n=interval(.,.), d=.5), power = .80)},
#'  will perform an a priori power analysis to solve the missing
#'  \code{n} argument.
#'
#'  For expected power computations, the arguments to the simulation
#'  experiment arguments can be specified as a function to reflect
#'  the prior uncertainty. For instance, if
#'  \code{d_prior <- function() rnorm(1, mean=.5, sd=1/8)} then
#'  \code{Spower(p_t.test(n=50, d=d_prior())} will compute the expected power
#'  over the prior sampling distribution for \code{d}
#'
#' @param ... expression to use in the simulation that returns a \code{numeric}
#'   vector containing either the p-value (under the null hypothesis), the
#'   probability of the alternative hypothesis in the Bayesian setting,
#'   where the first numeric value
#'   in this vector is treated as the focus for all analyses other than
#'   prospective/post-hoc power.
#'   This corresponds to the \code{alpha} value used to flag samples
#'   as 'significant' when evaluating the null hypothesis
#'   (via p-values; \eqn{P(D|H_0)}),
#'   where any returned p-value less than \code{sig.level} indicates
#'   significance. However, if \code{sig.direction = 'above'} then only values
#'   above \code{sig.level} are flagged as significant, which is useful
#'   in Bayesian posterior probability contexts that focus on the alternative
#'   hypothesis, \eqn{P(H_1|D)}.
#'
#'   Alternatively, a \code{logical} vector can be returned (e.g., when using
#'   confidence intervals (CIs) or evaluating regions of practical
#'   equivalence (ROPEs)), where the average of these
#'   TRUE/FALSE vector corresponds to the empirical power.
#'
#'   Finally, a named \code{list} or \code{data.frame} can be returned instead
#'   if there is need for more general, heterogeneous objects, however
#'   a specific element to extract must be specified
#'   using the \code{select} argument to indicate which of the list elements
#'   are to be used in the power computations. All other elements from the
#'   simulation can, however, be
#'   extracted from the \code{\link[SimDesign]{SimResults}} function.
#'
#' @param power power level to use. If set to \code{NA} (default)
#'   then the empirical power  will be estimated given the fixed \code{...}
#'   inputs (e.g., for prospective/post-hoc power analysis). For
#'   \code{\link{SpowerCurve}} and \code{\link{SpowerBatch}} this can be
#'   a vector
#'
#' @param maxiter maximum number of stochastic root-solving iterations.
#'   Default is 150, though set to 50 for \code{\link{SpowerCurve}}
#'
#' @param select a character vector indicating which elements to
#'   extract from the provided simulation experiment function. By default,
#'   all elements from the provided function will be used for
#'   prospective/post-hoc power, while all other analyses use only the first
#'   element (or the first element in \code{select}). If the
#'   provided function contains information not relevant to the power
#'   computations (e.g., parameter estimates, standard errors, etc) then these
#'   should be ignored. To extract the complete results post-analysis use
#'   \code{\link[SimDesign]{SimResults}} to allow manual summarizing of the
#'   stored results (applicable only with prospective/post-hoc power)
#'
#' @param sig.level alpha level to use (default is \code{.05}).
#'   If set to \code{NA} then the value will
#'   be estimated given the fixed \code{conditions} input
#'   (e.g., for criterion power analysis). Only used when the value returned
#'   from the experiment is a \code{numeric} (e.g., a p-value, or a
#'   posterior probability; see \code{sig.direction}).
#'
#'   If the return of the supplied experiment is a
#'   \code{logical} then this argument will be entirely ignored. As such,
#'   arguments such as \code{conf.level} should be included
#'   in the simulation experiment definition itself
#'   to indicate the explicit inferential criteria, and so that this
#'   argument can be manipulated should the need arise.
#'
#' @param sig.direction a character vector that is either \code{'below'}
#'   (default) or \code{'above'} to indicate which direction relative to
#'   \code{sig.level} is considered significant. This is useful, for instance,
#'   when forming cutoffs for Bayesian
#'   posterior probabilities organized to show support
#'   for the hypothesis of interest (\eqn{P(H_1|D)}). As an example,
#'   setting \code{sig.level = .95} with \code{sig.direction = 'above'}
#'   flags a sample as 'significant' whenever the
#'   posterior probability is greater than .95.
#'
#' @param interval required search interval to use when
#'   \code{\link[SimDesign]{SimSolve}} is called to perform stochastic
#'   root solving. Note that for compromise analyses, where the
#'   \code{sig.level} is set to \code{NA}, if not set explicitly then the
#'   interval will default to \code{c(0,1)}.
#'
#'   Alternatively, though only for the function \code{Spower()},
#'   the function \code{\link{interval}} can be used within the
#'   experiment function definition where the canonical \code{NA} placeholder
#'   is used. Arguments from \code{\link{interval}} will then be extracted and
#'   passed to \code{\link{Spower}} as usual. Note that this is not supported
#'   in \code{SpowerBatch} and \code{SpowerCurve} as multiple interval
#'   definitions are often required; hence, \code{NA} placeholders
#'   are always required in these wrapper functions
#'
#' @param wait.time (optional) argument to indicate the time to wait
#'  (specified in minutes if supplied as a numeric vector).
#'  See \code{\link[SimDesign]{SimSolve}} for details and
#'  See \code{\link[SimDesign]{timeFormater}} for further specifications
#'
#' @param replications number of replications to use when
#'   \code{\link[SimDesign]{runSimulation}} is required. Default is 10000,
#'   though set to 2500 for \code{\link{SpowerCurve}}
#'
#' @param lastSpower a previously returned \code{Spower} object to be updated.
#'   Use this if you want to continue where an estimate left off but wish to
#'   increase the precision (e.g., by adding more replications, or by letting
#'   the stochastic root solver continue searching).
#'
#'   Note that if the object was not stored use \code{\link{getLastSpower}}
#'   to obtain the last estimated power object
#'
#' @param integer a logical value indicating whether the search iterations
#'   use integers or doubles.
#'
#'   If missing, automatically set to \code{FALSE} if \code{interval} contains
#'   non-integer numbers or the range is less than 5, as well as
#'   when \code{sig.level = NA}
#'
#' @param beta_alpha (optional) ratio to use in compromise analyses
#'   corresponding to the Type II errors (beta) over the Type I error (alpha).
#'   Ratios greater than \eqn{q = \beta/\alpha = 1} indicate that Type I
#'   errors are worse than Type II, while ratios
#'   less than one the opposite. A ratio equal to 1 gives an equal trade-off
#'   between Type I and Type II errors
#'
#' @param parallel for parallel computing for slower simulation experiments,
#'   defined using the \code{mirai} package by default
#'   (see \code{\link[SimDesign]{runSimulation}} for details).
#'
#'   Setting up the cluster and communicating with it takes a few
#'   seconds. Hence, parallel computing is only faster when the serial version
#'   takes noticeably longer than this (e.g., slower experiments, or many
#'   more replications than the default), and can be slower for fast experiments
#'   such as \code{\link{p_t.test}}
#'
#   Note that
#   the defined cluster object will be made globally available via
#   \code{\link{SpowerCluster}} so that the cluster definition can be reused
#   automatically
#'
#' @param cl see \code{\link[SimDesign]{runSimulation}}
#'
#' @param ncores see \code{\link[SimDesign]{runSimulation}}
#'
#' @param packages see \code{\link[SimDesign]{runSimulation}}
#'
#' @param control a list of control parameters to pass to
#'   \code{\link[SimDesign]{runSimulation}} or \code{\link[SimDesign]{SimSolve}}
#'
#' @param predCI predicting confidence interval level
#'   (see \code{\link[SimDesign]{SimSolve}}). When power is estimated this is the
#'   level of the Wilson confidence interval for the power rate
#'
#' @param predCI.tol predicting confidence interval consistency tolerance
#'    for stochastic root solver convergence
#'    (see \code{\link[SimDesign]{SimSolve}}).
#'    Default converges when the power rate CI is consistently
#'    within \code{.01/2} of the target power
#'
#' @param check.interval logical; check the interval range validity
#'   (see \code{\link[SimDesign]{SimSolve}}). Disabled by default
#'
#' @param verbose logical; should information be printed to the console?
#'   By default this is determined based on whether the session is interactive
#'   or not
#'
#' @import SimDesign stats cli
#' @importFrom mirai make_cluster stop_cluster
#' @importFrom methods is
#' @return an invisible \code{tibble}/\code{data.frame}-type object of
#' class \code{'Spower'} containing the power results from the
#' simulation experiment
#'
#' @author Phil Chalmers \email{rphilip.chalmers@@gmail.com}
#'
#' @seealso \code{\link{update}}, \code{\link{SpowerCurve}},
#'   \code{\link{SpowerBatch}},
#'   \code{\link{getLastSpower}}, \code{\link{is.CI_within}},
#'   \code{\link{is.outside_CI}}
#'
#' @export
#'
#' @examples
#'
#' ############################
#' # Independent samples t-test
#' ############################
#'
#' # Internally defined p_t.test function
#' args(p_t.test)    # missing arguments required
#' # help(p_t.test)  # additional information
#'
#' # p_* functions generate data and return single p-value
#' p_t.test(n=50, d=.5)
#' p_t.test(n=50, d=.5)
#'
#' # test that it works
#' Spower(p_t.test(n = 50, d = .5), replications=10)
#'
#' # also behaves naturally with a pipe
#' p_t.test(n = 50, d = .5) |> Spower(replications=10)
#'
#' \donttest{
#'
#' # Estimate power given fixed inputs (prospective power analysis)
#' out <- Spower(p_t.test(n = 50, d = .5))
#' summary(out)   # extra information
#' as.data.frame(out)  # coerced to data.frame
#'
#' # increase precision (not run)
#' # p_t.test(n = 50, d = .5) |> Spower(replications=30000)
#'
#' # alternatively, increase precision from previous object.
#' #   Here we add 20000 more replications on top of the previous 10000
#' p_t.test(n = 50, d = .5) |>
#'   Spower(replications=20000, lastSpower=out) -> out2
#' out2$REPLICATIONS  # total of 30000 replications for estimate
#'
#' # previous analysis not stored to object, but can be retrieved
#' out <- getLastSpower()
#' out   # as though it were stored from Spower()
#'
#' # Same as above, but executed with multiple cores (not run)
#' \dontrun{
#' p_t.test(n = 50, d = .5) |>
#'    Spower(replications=30000, parallel=TRUE, ncores=2)
#' }
#'
#' # Solve N to get .80 power (a priori power analysis)
#' p_t.test(n = interval(2,500), d = .5) |> Spower(power=.8) -> out
#' summary(out)  # extra information
#' plot(out)
#' plot(out, type = 'history')
#'
#' # total sample size required
#' ceiling(out$n) * 2
#'
#' # equivalently, using NA within the experiment definition
#' p_t.test(n = NA, d = .5) |> Spower(power=.8, interval=c(2,500))
#'
#' # same as above, but in parallel with 2 cores
#' out.par <- p_t.test(n = interval(2,500), d = .5) |>
#'   Spower(power=.8, parallel=TRUE, ncores=2)
#' summary(out.par)
#'
#' # similar information from pwr package
#' (pwr <- pwr::pwr.t.test(d=.5, power=.80))
#' ceiling(pwr$n) * 2
#'
#' # If greater precision is required and the user has a specific amount of
#' # time they are willing to wait (e.g., 5 minutes) then wait.time can be used.
#' # Below estimates root after searching for 1 minute, and run in parallel
#' # with 2 cores (not run)
#' \dontrun{
#' p_t.test(n = interval(2,500), d = .5) |>
#'   Spower(power=.8, wait.time='1', parallel=TRUE, ncores=2)
#' }
#'
#' # Similar to above for precision improvements, however letting
#' #  the root solver continue searching from an early search history.
#' #  Usually a good idea to increase the maxiter and lower the predCI.tol
#' p_t.test(n = interval(2,500), d = .5) |>
#'   Spower(power=.8, lastSpower=out,
#'         maxiter=200, predCI.tol=.008) #starts at last iteration in "out"
#'
#' # Solve d to get .80 power (sensitivity power analysis)
#' p_t.test(n = 50, d = interval(.1, 2)) |> Spower(power=.8)
#' pwr::pwr.t.test(n=50, power=.80) # compare
#'
#' # Solve alpha that would give power of .80 (criterion power analysis)
#' #    interval not required (set to interval = c(0, 1))
#' p_t.test(n = 50, d = .5) |> Spower(power=.80, sig.level=NA)
#'
#' # Solve beta/alpha ratio to specific error trade-off constant
#' #   (compromise power analysis)
#' out <- p_t.test(n = 50, d = .5) |> Spower(beta_alpha = 2)
#' with(out, (1-power)/sig.level)   # solved ratio
#'
#' # update beta_alpha criteria without re-simulating
#' (out2 <- update(out, beta_alpha=4))
#' with(out2, (1-power)/sig.level)   # solved ratio
#'
#' ##############
#' # Power Curves
#' ##############
#'
#' # SpowerCurve() has similar input, though requires varying argument
#' p_t.test(d=.5) |> SpowerCurve(n=c(30, 60, 90))
#'
#' # solve n given power and plot
#' p_t.test(n=NA, d=.5) |> SpowerCurve(power=c(.2, .5, .8), interval=c(2,500))
#'
#' # multiple varying components
#' p_t.test() |> SpowerCurve(n=c(30,60,90), d=c(.2, .5, .8))
#'
#' ################
#' # Expected Power
#' ################
#'
#' # Expected power computed by including effect size uncertainty.
#' # For instance, belief is that the true d is somewhere around d ~ N(.5, 1/8)
#' dprior <- function(x, mean=.5, sd=1/8) dnorm(x, mean=mean, sd=sd)
#' curve(dprior, -1, 2, main=expression(d %~% N(0.5, 1/8)),
#'       xlab='d', ylab='density')
#'
#' # For Spower, define prior sampler for specific parameter(s)
#' d_prior <- function() rnorm(1, mean=.5, sd=1/8)
#' d_prior(); d_prior(); d_prior()
#'
#' # Replace d constant with d_prior to compute expected power
#' p_t.test(n = 50, d = d_prior()) |> Spower()
#'
#' # A priori power analysis using expected power
#' p_t.test(n = interval(2,500), d = d_prior()) |> Spower(power=.8)
#' pwr::pwr.t.test(d=.5, power=.80) # expected power result higher than fixed d
#'
#'
#' ###############
#' # Customization
#' ###############
#'
#' #   Make edits to the function for customization
#' if(interactive()){
#'     p_my_t.test <- edit(p_t.test)
#'     args(p_my_t.test)
#'     body(p_my_t.test)
#' }
#'
#' # Alternatively, define a custom function (potentially based on the template)
#' p_my_t.test <- function(n, d, var.equal=FALSE, n2_n1=1, df=10){
#'
#'     # Welch power analysis with asymmetric distributions
#'     # group2 as large as group1 by default
#'
#'     # degree of skewness controlled via chi-squared distribution's df
#'     group1 <- rchisq(n, df=df)
#'     group1 <-  (group1 - df) / sqrt(2*df)   # Adjusted mean to 0, sd = 1
#'     group2 <- rnorm(n*n2_n1, mean=d)
#'     dat <- data.frame(group = factor(rep(c('G1', 'G2'),
#'                                      times = c(n, n*n2_n1))),
#'     				  DV = c(group1, group2))
#'     obj <- t.test(DV ~ group, dat, var.equal=var.equal)
#'     p <- obj$p.value
#'     p
#' }
#'
#' # Solve N to get .80 power (a priori power analysis), using defaults
#' p_my_t.test(n = interval(2,500), d = .5, n2_n1=2) |>
#'   Spower(power=.8) -> out
#'
#' # total sample size required
#' with(out, ceiling(n) + ceiling(n * 2))
#'
#' # Solve N to get .80 power (a priori power analysis), assuming
#' #   equal variances, group2 2x as large as group1, large skewness
#' p_my_t.test(n = interval(30,100), d=.5, var.equal=TRUE, n2_n1=2, df=3) |>
#'   Spower(power=.8) -> out2
#'
#' # total sample size required
#' with(out2, ceiling(n) + ceiling(n * 2))
#'
#' # prospective power, can be used to extract the adjacent information
#' p_my_t.test(n = 100, d = .5) |> Spower() -> post
#'
#' ###############################
#' # Using CIs instead of p-values
#' ###############################
#'
#' # CI test returning TRUE if psi0 is outside the 95% CI
#' ci_ind.t.test <- function(n, d, psi0=0, conf.level=.95){
#'   g1 <- rnorm(n)
#'   g2 <- rnorm(n, mean=d)
#'   CI <- t.test(g2, g1, var.equal=TRUE,conf.level=conf.level)$conf.int
#'   is.outside_CI(psi0, CI)
#' }
#'
#' # returns logical
#' ci_ind.t.test(n=100, d=.2)
#' ci_ind.t.test(n=100, d=.2)
#'
#' # simulated prospective power
#' ci_ind.t.test(n=100, d=.2) |> Spower()
#'
#' # compare to pwr package
#' pwr::pwr.t.test(n=100, d=.2)
#'
#' ############################
#' # Equivalence test power using CIs
#' #
#' # H0: population d is outside interval [LB, UB] (not tolerably equivalent)
#' # H1: population d is within interval [LB, UB]  (tolerably equivalent)
#'
#' # CI test returning TRUE if CI is within tolerable equivalence range (tol)
#' ci_equiv.t.test <- function(n, d, tol, conf.level=.95){
#'   g1 <- rnorm(n)
#'   g2 <- rnorm(n, mean=d)
#'   CI <- t.test(g2, g1, var.equal=TRUE,conf.level=conf.level)$conf.int
#'   is.CI_within(CI, tol)
#' }
#'
#' # evaluate if CI is within tolerable interval (tol)
#' ci_equiv.t.test(n=1000, d=.2, tol=c(.1, .3))
#'
#' # simulated prospective power
#' ci_equiv.t.test(n=1000, d=.2, tol=c(.1, .3)) |> Spower()
#'
#' # higher power with larger N (more precision) or wider tol interval
#' ci_equiv.t.test(n=2000, d=.2, tol=c(.1, .3)) |> Spower()
#' ci_equiv.t.test(n=1000, d=.2, tol=c(.1, .5)) |> Spower()
#'
#' ####
#' # superiority test (one-tailed)
#' # H0: population d is less than LB    (not superior)
#' # H1: population d is greater than LB (superior)
#'
#' # set upper bound to Inf as it's not relevant, and reduce conf.level
#' #   to reflect one-tailed test
#' ci_equiv.t.test(n=1000, d=.2, tol=c(.1, Inf), conf.level=.90) |>
#'   Spower()
#'
#' # higher LB means greater requirement for defining superiority (less power)
#' ci_equiv.t.test(n=1000, d=.2, tol=c(.15, Inf), conf.level=.90) |>
#'   Spower()
#'
#' }
Spower <- function(..., power = NA, sig.level=.05, interval,
				   beta_alpha, sig.direction = 'below',
				   replications=10000, integer,
				   parallel = FALSE, cl = NULL, packages = NULL,
				   ncores = parallelly::availableCores(omit = 1L),
				   predCI = 0.95, predCI.tol = .01, verbose = interactive(),
				   check.interval = FALSE, maxiter=150, wait.time = NULL,
				   lastSpower = NULL, select = NULL, control = list()){
	start_time <- proc.time()[3L]
	stopifnot(sig.direction %in% c('below', 'above'))
	check_rate(power)
	check_rate(sig.level)
	check_rate(predCI, allow.NA=FALSE)
	if(missing(beta_alpha)) beta_alpha <- NULL
	if(!is.null(beta_alpha) && sig.direction == 'above')
		stop('Compromise analyses (beta_alpha) not supported with sig.direction = \'above\'',
			 call.=FALSE)
	if(!is.null(cl)) parallel <- TRUE
	control$useAnalyseHandler <- FALSE
	nparent <- control$nparent
	control$nparent <- NULL
	# SpowerCurve()/SpowerBatch() set nparent and print the cluster size themselves
	internal_call <- !is.null(nparent)
	if(is.null(nparent)) nparent <- 1
	pf <- parent.frame(nparent)
	export_funs <- ls(envir = pf)
	if(parallel){
		print_cores <- verbose && !internal_call
		if(is.null(cl)){
			cl <- mirai::make_cluster(ncores)
			on.exit(mirai::stop_cluster(cl), add = TRUE)
		}
		parallel::clusterExport(cl=cl, export_funs, envir = pf)
		if(print_cores)
			message(sprintf("\nNumber of cores used in cluster: %i", length(cl)))
	}
	packages <- c(packages, 'Spower')
	if(is.na(sig.level)){
		integer <- FALSE
		if(missing(interval)) interval <- c(0, 1)
		stopifnot(interval[2] <= 1 && interval[1] >= 0)
	}
	if(!is.null(wait.time) && maxiter == 150){
		maxiter <- 3000
		predCI.tol <- NULL
	}
	summarise <- Internal_Summarise
	fixed_objects <- list(sig.level=sig.level, sig.direction=sig.direction)
	expr <- match.call(expand.dots = FALSE)$...[[1]]
	expr <- match.call(eval(expr[[1]], envir = pf), expr)
	if(!is.null(expr[-1])){
		pick <- names(which(sapply(expr[-1], \(x){
			if(is.call(x)){
				ret <- eval(x, pf)
				if(inherits(ret, 'Spower_interval')){
					integer <<- attr(ret, 'integer')
					check.interval <<- attr(ret, 'check.interval') || check.interval
					interval <<- unclass(ret)
					x <- NA
				}
			}
			ret <- suppressWarnings(try(all(is.na(x)), silent = TRUE))
			if(!is.logical(ret)) ret <- FALSE
			ret
		})))
	} else pick <- character(0)
	if(length(pick)) expr[pick] <- NA
	fixed_objects$expr <- expr
	fixed_objects$pick <- pick
	fixed_objects$parent_frame <- pf
	stopifnot(is.null(select) || is.character(select))
	fixed_objects$select <- select
	if((is.na(power) + is.na(sig.level) + length(pick)) != 1)
		stop('Exactly *one* argument must be set to \'NA\' in Spower(..., power, sig.level)',
			 call.=FALSE)
	lst_expr <- as.list(expr)[-1]
	if(length(lst_expr) && any(sapply(lst_expr, is.call))){
		tmp <- lst_expr
		is_call <- sapply(lst_expr, is.call)
		tmp[is_call] <- lapply(tmp[is_call], eval, envir = pf)
		pick <- sapply(tmp, \(x) (is.atomic(x) || is.list(x)) && length(x) == 1)
		lst_expr[pick] <- tmp[pick]
		pick <- sapply(tmp, \(x) methods::is(x, 'formula'))
		lst_expr[pick] <- sapply(tmp[pick], deparse1)
	}
	if(length(lst_expr))
		lst_expr <- lst_expr[sapply(lst_expr, \(x) is.atomic(x) || is.list(x))]
	# vector inputs (e.g., from SpowerBatch()) describe one condition
	lst_expr <- lapply(lst_expr, \(x) if(is.atomic(x) && length(x) > 1L) list(x) else x)
	conditions <- do.call(SimDesign::createDesign, c(lst_expr, sig.level=sig.level, power=power))
	if(missing(interval)){
		if(is.na(sig.level) || length(fixed_objects$pick))
			stop('Must provide a search interval to solve the missing NA', call.=FALSE)
		interval <- c(NA, NA)
	}
	if(!is.na(power) && !is.na(sig.level) && is.null(beta_alpha)){
		if(missing(integer)){
			integer <- !(has.decimals(interval) || diff(interval) < 5)
			if(!integer && verbose)
				message('\nUsing continuous search interval (integer = FALSE).')
		}
	} else integer <- FALSE
	ret <- if(is.na(power) || !is.null(beta_alpha)){
		conditions$power <- NULL
		if(is.null(beta_alpha))
			summarise <- Internal_Summarise.Full
		seed <- SimDesign::genSeeds(conditions)
		if(!is.null(lastSpower)){
			while(TRUE){
				if(!(seed %in% attr(lastSpower, 'extra_info')$SEED_history)) break
				seed <- SimDesign::genSeeds(conditions)
			}
		}
		# runSimulation() reports the cluster size itself; muffle it as Spower
		# (or SpowerCurve/SpowerBatch) has already printed it once
		tmp <- muffle_SimDesign(SimDesign::runSimulation(conditions, replications=replications,
					  analyse=sim_function_aug, summarise=summarise,
					  fixed_objects=fixed_objects, save=FALSE, resume=FALSE,
					  cl=cl, parallel=parallel, ncores=ncores, seed=seed,
					  verbose=verbose, packages=packages, control=control))
		if('FATAL_TERMINATION' %in% colnames(tmp) && !is.na(tmp$FATAL_TERMINATION))
			stop_experiment(tmp$FATAL_TERMINATION)
		attr(tmp, 'extra_info')$SEED_history <- seed
		if(!is.null(lastSpower))
			attr(tmp, 'extra_info')$SEED_history <-
			unique(c(seed, attr(lastSpower, 'extra_info')$SEED_history))
		alpha <- 1 - predCI
		pwrnms <- colnames(tmp)[grepl('^power', colnames(tmp))]
		conditions[pwrnms] <- NA
		if(!is.null(lastSpower)){
			attr(tmp, 'extra_info')$stored_results <-
				combine_stored_results(attr(tmp, 'extra_info')$stored_results,
					  attr(lastSpower, 'extra_info')$stored_results)
			replications <- tmp$REPLICATIONS + lastSpower$REPLICATIONS
			tmp$REPLICATIONS <- replications
			tmp[pwrnms] <- as.list(resummarise_Spower(tmp, summarise=summarise,
								Design=conditions, fixed_objects=fixed_objects)[pwrnms])
		}
		CI.lst <- lapply(pwrnms, \(pwrnm){
			wilson_CI(tmp[[pwrnm]], n=replications, level=predCI)
		})
		CI <- do.call(rbind, CI.lst)
		rownames(CI) <- pwrnms
		colnames(CI) <- paste0('CI_', c(alpha/2, predCI+alpha/2)*100)
		attr(tmp, 'extra_info')$power.CI <- CI
		attr(tmp, 'extra_info')[c("number_of_conditions", "Design.ID",
								  'save_info', 'functions')] <- NULL
		tmp
	} else {
		tryCatch(SimDesign::SimSolve(conditions, interval=interval,
							analyse=sim_function_aug, save=FALSE,
							summarise=summarise, b=power,
							integer=integer, fixed_objects=fixed_objects,
							cl=cl, parallel=parallel, ncores=ncores,
							verbose=ifelse(verbose, 2, FALSE),
							predCI=predCI, predCI.tol=predCI.tol,
							control=control, check.interval=check.interval,
							maxiter=maxiter, wait.time=wait.time, packages=packages,
							lastSolve=lastSpower),
			error = \(e) check_experiment(e, conditions=conditions, interval=interval,
										  integer=integer, fixed_objects=fixed_objects))
	}
	if(!is.null(beta_alpha)){
		out <- uniroot(compromise_root, c(.0001, .9999), beta_alpha=beta_alpha,
				sim=ret, Design=conditions, Summarise=Internal_Summarise4Compromise,
				fixed_objects=fixed_objects)
		ret$sig.level <- out$root
		ret$power <- 1 - beta_alpha * out$root
		# update stored power CI to reflect the compromise solution
		alpha <- 1 - predCI
		CI <- wilson_CI(ret$power, n=ret$REPLICATIONS, level=predCI)
		CI <- matrix(CI, nrow=1L,
					 dimnames=list('power', paste0('CI_', c(alpha/2, predCI+alpha/2)*100)))
		attr(ret, 'extra_info')$power.CI <- CI
		conditions$sig.level <- as.numeric(NA)
		conditions$beta_alpha <- beta_alpha
	}
	elapsed_time <- proc.time()[3L] - start_time
	attr(ret, 'Spower_extra') <- list(predCI=predCI, conditions=conditions,
							   beta_alpha=beta_alpha, expected=FALSE,
							   elapsed_time=elapsed_time,
							   sig.direction=sig.direction, select=select)
	class(ret) <- c('Spower', class(ret))
	.SpowerEnv$lastSim <- ret
	if(verbose){
		# SpowerCurve()/SpowerBatch() results are printed together instead
		if(!internal_call) print(ret)
		return(invisible(ret))
	}

	ret
}

sim_function_aug <- function(condition, dat, fixed_objects){
	pick <- fixed_objects$pick
	if(length(pick))
		fixed_objects$expr[pick] <- condition[pick]
	ret <- eval(fixed_objects$expr, envir = fixed_objects$parent_frame)
	ret
}

#' @rdname Spower
#' @param x object of class \code{'Spower'}
#' @export
print.Spower <- function(x, ...){
	lste <- attr(x, 'Spower_extra')
	# cli output is captured so that everything is sent to the standard output
	cat_cli({
		cli::cli_h1("Spower Results")
		cli::cli_text("")
	})
	cat("Design conditions:\n\n")
	print(lste$conditions)
	level <- lste$predCI
	estimate <- function(label, est, CI, fmt = '%.3f'){
		est <- sprintf(fmt, est)
		CI <- sprintf(fmt, CI)
		cli::cli_text("Estimate of {label}: {.val {noquote(est)}}")
		cli::cli_text("{level*100}% Confidence Interval:
					  [{.val {noquote(CI[1])}}, {.val {noquote(CI[2])}}]")
	}
	cat_cli({
		cli::cli_text("")
		if(inherits(x, 'SimSolve')){
			lst <- attr(x, 'roots')[[1]]
			pick <- which(is.na(lste$conditions[1,]))
			estimate(names(lste$conditions)[pick], x[[pick]], lst$predCIs_root,
					 fmt=ifelse(lst$integer, '%.1f', '%.3f'))
		} else if(!is.null(lste$beta_alpha)){
			estimate('Type I error rate (alpha/sig.level)', x$sig.level,
					 wilson_CI(x$sig.level, n=x$REPLICATIONS, level=level))
			cli::cli_text("")
			estimate('power (1-beta)', x$power,
					 wilson_CI(x$power, n=x$REPLICATIONS, level=level))
		} else {
			CI <- attr(x, 'extra_info')$power.CI
			for(nm in rownames(CI))
				estimate(nm, x[[nm]], CI[nm, ])
		}
		cli::cli_text("Execution time (H:M:S): {format_time(lste$elapsed_time)}")
	})
	invisible(x)
}

#' @rdname Spower
#' @export
as.data.frame.Spower <- function(x, ...){
	so <- summary(x)
	class(x) <- 'data.frame'
	pick <- which(colnames(x) == 'REPLICATIONS')
	if(length(pick))
		x <- x[, 2:pick-1, drop=FALSE]
	CI <- do.call(rbind, list(so$power.CI, so$predCIs_root))
	x <- data.frame(x, CI)
	x
}

muffle_SimDesign <- function(expr)
	withCallingHandlers(expr, message = function(m){
		if(grepl('Number of cores used in cluster', conditionMessage(m), fixed = TRUE))
			invokeRestart("muffleMessage")
	}, warning = function(w){
		# reported as an error instead
		if(grepl('fatally terminated', conditionMessage(w), fixed = TRUE))
			invokeRestart("muffleWarning")
	})

# informative error when the supplied simulation experiment cannot be evaluated
stop_experiment <- function(msg)
	stop('The simulation experiment could not be evaluated.\n  ',
		 gsub('\\s+', ' ', trimws(msg)), call.=FALSE)

# When SimSolve() fails check whether the experiment itself is the reason
check_experiment <- function(error, conditions, interval, integer, fixed_objects){
	conditions <- as.list(conditions)
	conditions[fixed_objects$pick] <-
		if(integer) round(mean(interval)) else mean(interval)
	res <- try(sim_function_aug(conditions, fixed_objects=fixed_objects), silent=TRUE)
	if(inherits(res, 'try-error')) stop_experiment(res)
	stop(error)
}
