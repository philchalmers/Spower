context('Spower')

expect_class <- function(x, class) expect_true(inherits(x, class))

# Results are compared with theoretical values, or with the stored p-values, rather
# than with values from one seed because SimDesign versions differ in how the seed
# is used (e.g., 2.30 introduced one random number stream per replication)

test_that('Spower', {

	skip_on_cran()

    library(Spower)

	set.seed(1234)
	out1 <- Spower(p_t.test(n = 50, d = .5), replications=10, verbose=FALSE)
	expect_class(out1, 'Spower')
	expect_equal(out1$power, mean(SimResults(out1)$V1 < .05))
	outu <- update(out1, sig.level = .10)
	expect_equal(outu$power, mean(SimResults(out1)$V1 < .10))

	# selection test
	ind.t.test <- function(n, d){
		g1 <- rnorm(n)
		g2 <- rnorm(n, mean=d)
		out <- t.test(g2, g1, var.equal=TRUE)
		c(p=out$p.value, xbar=out$estimate[1], se=out$stderr)
	}
	out1 <- ind.t.test(n = 50, d = .5) |>
		Spower(replications=10, select='p', verbose=FALSE)
	expect_class(out1, 'Spower')
	expect_equal(ncol(out1), 8)
	expect_equal(ncol(SimResults(out1)), 6)

	set.seed(4321)
	out2 <- Spower(p_t.test(n = NA, d = .5), power=.5, interval=c(10, 100),
				   maxiter = 40, verbose=FALSE)
	expect_class(out2, 'Spower')
	expect_equal(out2$n, 31.72, tolerance=.15)  # power.t.test()
	expect_error(update(out2, sig.level=.10), 'only supports')

	set.seed(42)
	out <- Spower(p_t.test(n = 50, d = .5), beta_alpha = 2,
				  verbose=FALSE, replications=1000)
	expect_class(out, 'Spower')
	# solutions from power.t.test()
	expect_equal(out$power, .799, tolerance=.05)
	expect_equal(out$sig.level, .100, tolerance=.2)

	out2 <- update(out, beta_alpha=4)
	expect_equal(out2$power, .738, tolerance=.05)
	expect_equal(out2$sig.level, .0655, tolerance=.2)
	CI <- attr(out2, 'extra_info')$power.CI
	expect_equal(unname(CI[1, ]), Spower:::wilson_CI(out2$power, out2$REPLICATIONS))

	# update() argument checks and switching off the compromise analysis
	expect_error(update(out), 'Must specify')
	expect_error(update(out, sig.level=.10, beta_alpha=2), 'not both')
	out3 <- update(out, sig.level=.05)
	expect_null(attr(out3, 'Spower_extra')$beta_alpha)
	expect_false('beta_alpha' %in% names(attr(out3, 'Spower_extra')$conditions))
	expect_equal(attr(out3, 'Spower_extra')$conditions$sig.level, .05)
	expect_equal(out3$sig.level, .05)
	expect_equal(out3$power, mean(SimResults(out)$V1 < .05))

	set.seed(90210)
	out <- p_t.test(n = 50, d = .5) |>
		Spower(power=.90, sig.level=NA, verbose=FALSE, maxiter = 40)
	expect_class(out, 'Spower')
	expect_equal(out$power, .9, tolerance=.01)
	expect_equal(out$sig.level, .226, tolerance=.15)


	# same, but in parallel
	set.seed(1234)
	out1 <- Spower(p_t.test(n = 50, d = .5), replications=10, verbose=FALSE,
				   parallel=TRUE, ncores=2)
	expect_class(out1, 'Spower')
	expect_equal(out1$power, mean(SimResults(out1)$V1 < .05))
	outu <- update(out1, sig.level = .10)
	expect_equal(outu$power, mean(SimResults(out1)$V1 < .10))

	set.seed(4321)
	out2 <- Spower(p_t.test(n = NA, d = .5), power=.5, interval=c(10, 100),
				   maxiter = 40, verbose=FALSE,  parallel=TRUE, ncores=2)
	expect_equal(out2$n, 31.72, tolerance=.15)

	set.seed(42)
	out <- Spower(p_t.test(n = 50, d = .5), beta_alpha = 2,
				  verbose=FALSE, replications=1000,
				  parallel=TRUE, ncores=2)
	expect_equal(out$power, .799, tolerance=.05)
	expect_equal(out$sig.level, .100, tolerance=.2)

	out2 <- update(out, beta_alpha=4)
	expect_equal(out2$power, .738, tolerance=.05)
	expect_equal(out2$sig.level, .0655, tolerance=.2)


})

test_that('logical outputs', {

	# flags are not affected by sig.direction or by the other selected outputs
	flag <- function(n, d) p_t.test(n=n, d=d) < .05
	both <- function(n, d){
		p <- p_t.test(n=n, d=d)
		list(sig = p < .05, p = p)
	}
	both_df <- function(n, d) as.data.frame(both(n=n, d=d))
	run <- function(expr, ...){
		set.seed(1)
		eval(substitute(Spower(expr, replications=200, verbose=FALSE, ...)))
	}
	ref <- run(p_t.test(n=50, d=.5))$power
	expect_equal(run(flag(n=50, d=.5))$power, ref)
	expect_equal(run(flag(n=50, d=.5), sig.direction='above')$power, ref)
	for(out in list(run(both(n=50, d=.5), select=c('sig', 'p')),
					run(both_df(n=50, d=.5), select=c('sig', 'p')))){
		expect_equal(out$power.sig, ref)
		expect_equal(out$power.p, ref)
	}
	expect_equal(run(both(n=50, d=.5), select='sig')$power, ref)
})

test_that('multi', {

	p_my_t.test <- function(n, d){
		g1 <- rnorm(n)
		g2 <- rnorm(n, mean=d)
		p1 <- t.test(g1, g2, var.equal=FALSE)$p.value
		p2 <- t.test(g1, g2, var.equal=TRUE)$p.value
		c(welch=p1, ind=p2)
	}

	set.seed(90210)
	p_my_t.test(n=100, d=.2) |>
		Spower(replications=100, verbose=FALSE) -> sim
	expect_class(sim, 'Spower')
	p <- SimResults(sim)$welch
	expect_equal(sim$power.welch, mean(p < .05))
	expect_equal(sim$power.welch, .291, tolerance=.5)  # power.t.test()
	new_sim <- update(sim, sig.level=.01)
	pw <- mean(p < .01)
	expect_equal(new_sim$power.welch, pw)
	# CI level governed by predCI, not sig.level
	CI <- attr(new_sim, 'extra_info')$power.CI
	expect_equal(colnames(CI), c('CI_2.5', 'CI_97.5'))
	expect_equal(unname(CI['power.welch', ]),
				 as.vector(prop.test(pw*100, 100, correct=FALSE)$conf.int))
	new_sim2 <- update(sim, beta_alpha=4)
	# beta/alpha ratio holds at the solution, up to the discreteness of the p-values
	expect_equal((1 - new_sim2$power) / new_sim2$sig.level, 4, tolerance=.15)
	expect_equal(new_sim2$power, .466, tolerance=.35)

})

test_that('rerun', {

	skip_on_cran()

	set.seed(1234321)
	out <- p_t.test(n = 50, d = .5) |> Spower(replications=100, verbose=FALSE,
											  beta_alpha = 4)
	expect_equal(out$power, .738, tolerance=.2)
	p_t.test(n = 50, d = .5) |>
		Spower(replications=100, lastSpower=out,
			   verbose=FALSE, beta_alpha = 4) -> out2
	expect_equal(out2$REPLICATIONS, 200)
	expect_equal(out2$power, .738, tolerance=.15)


	set.seed(90210)
	out <- p_t.test(n = 50, d = .5) |> Spower(replications=100, verbose=FALSE)
	p_t.test(n = 50, d = .5) |>
		Spower(replications=100, lastSpower=out, verbose=FALSE) -> out2
	expect_equal(out2$REPLICATIONS, 200)
	SEEDS <- attr(out2, 'extra_info')$SEED_history
	expect_equal(SEEDS[2], out$SEED)
	expect_true(length(SEEDS) == 2L && SEEDS[1] != SEEDS[2])

	out <- p_t.test(n = NA, d = .5) |> Spower(power=.8, interval=c(10, 100), verbose=FALSE)
	expect_equal(out$n, 63.77, tolerance=.05)  # power.t.test()
	CI <- unname(summary(out)$predCIs_root)
	expect_true(CI[1] < out$n && out$n < CI[2])
	expect_equal(CI, c(63.77, 63.77), tolerance=.1)

	p_t.test(n = NA, d = .5) |>
		Spower(power=.8, interval=c(10, 100), lastSpower=out, maxiter=150, verbose=FALSE) -> out2
	expect_equal(out2$n, 63.77, tolerance=.05)
	CI <- unname(summary(out2)$predCIs_root)
	expect_true(CI[1] < out2$n && out2$n < CI[2])

	# multi
	p_my_t.test <- function(n, d){
		g1 <- rnorm(n)
		g2 <- rnorm(n, mean=d)
		p1 <- t.test(g1, g2, var.equal=FALSE)$p.value
		p2 <- t.test(g1, g2, var.equal=TRUE)$p.value
		c(welch=p1, ind=p2)
	}

	set.seed(54321)
	out <- p_my_t.test(n = 30, d = .5) |>
		Spower(replications=100, verbose=FALSE)
	p_my_t.test(n = 30, d = .5) |>
		Spower(replications=900, lastSpower=out, verbose=FALSE) -> out2
	expect_equal(c(out2$power.welch, out2$power.ind), c(.478, .478), tolerance=.12)
	expect_equal(out2$REPLICATIONS, 1000)
	expect_equal(attr(out2, 'extra_info')$SEED_history[2], out$SEED)


})

test_that('p_t.test paired r_pre_post and dz', {

	# default draws unchanged by the new inputs
	set.seed(1); p0 <- p_t.test(n=20, d=.5, type='paired')
	set.seed(1); p1 <- p_t.test(n=20, d=.5, type='paired', r_pre_post=0)
	expect_equal(p0, p1)

	set.seed(1)
	dat <- gen_t.test(n=5000, d=.5, type='paired', r_pre_post=.6)
	expect_equal(cor(dat[[1]], dat[[2]]), .6, tolerance=.05)
	expect_equal(sapply(dat, sd), c(1, 1), tolerance=.05)

	# dz with correlated, unequal SD time points; pwr gives 0.808
	set.seed(1)
	out <- p_t.test(n=34, dz=.5, r_pre_post=.7, sds=c(1, 2), type='paired') |>
		Spower(replications=2000, verbose=FALSE)
	expect_equal(out$power, .808, tolerance=.03)

	expect_error(p_t.test(n=34, dz=.5), 'paired')
	expect_error(p_t.test(n=34, d=.5, r_pre_post=.3), 'paired')
	expect_error(p_t.test(n=34, d=.5, dz=.5, type='paired'), 'only one')
})

test_that('p_t.test one-sample sds', {
	set.seed(1)
	x <- gen_t.test(n=50, d=.5, type='one.sample', sds=3)[[1]]
	set.seed(1)
	expect_equal(x, rnorm(50, mean=.5, sd=3))
})

test_that('p_var.test Bartlett correction', {

	set.seed(1)
	dat <- gen_var.test(n=5, vars=c(1, 2, 3), n.ratios=c(1, 2, 1))
	gen <- function(...) dat
	ref <- bartlett.test(DV ~ group, dat)
	expect_equal(p_var.test(5, vars=1:3, test='Bartlett', gen_fun=gen), ref$p.value)

	# uncorrected statistic is larger by the factor C
	nu <- c(4, 9, 4)
	C <- 1 + (sum(1/nu) - 1/sum(nu)) / 6
	res <- p_var.test(5, vars=1:3, test='Bartlett', correct=FALSE, gen_fun=gen,
					  return_analysis=TRUE)
	expect_equal(unname(res$statistic), unname(ref$statistic) * C)
})

test_that('scope', {

	skip_on_cran()

	mygen_fun <- function(n, n2_n1, d, df, ...){
		group1 <- rchisq(n, df=df)
		group1 <-  (group1 - df) / sqrt(2*df)   # Adjusted mean to 0, sd = 1
		group2 <- rnorm(n*n2_n1, mean=d)
		dat <- data.frame(group = factor(rep(c('G1', 'G2'),
											 times = c(n, n*n2_n1))),
						  DV = c(group1, group2))
		dat
	}

	p_my_t.test <- function(n, d, var.equal=FALSE, n2_n1=1, df=10,
							gen_fun=mygen_fun, ...){
		dat <- gen_fun(n=n, n2_n1=n2_n1, d=d, df=df, ...)
		obj <- t.test(DV ~ group, dat, var.equal=var.equal)

		# p-value must be first element when using default summarise()
		p <- obj$p.value
		p
	}

	p_my_t.test.defaults <- function(n = 30, d = .5,
									 var.equal=FALSE, n2_n1=1, df=10,
							gen_fun=mygen_fun, ...){
		dat <- gen_fun(n=n, n2_n1=n2_n1, d=d, df=df, ...)
		obj <- t.test(DV ~ group, dat, var.equal=var.equal)

		# p-value must be first element when using default summarise()
		p <- obj$p.value
		p
	}

	# Solve N to get .80 power (a priori power analysis), using defaults
	set.seed(1234)
	out <- Spower(p_my_t.test(n = NA, d = .5), power=.8,
				  interval=c(2,500), maxiter=40, verbose=FALSE)
	expect_equal(out$n, 65.2, tolerance=.1)

	out2 <- Spower(p_my_t.test(n = 100, d = .5),
				   replications=1000, verbose=FALSE)
	expect_power(out2, .931)  # from 40000 replications

	# in parallel
	set.seed(1234)
	out <- Spower(p_my_t.test(n = NA, d = .5), power=.8,
				  interval=c(2,500), maxiter=40, verbose=FALSE,
				  parallel=TRUE, ncores = 2)
	expect_equal(out$n, 65.2, tolerance=.1)

	out2 <- Spower(p_my_t.test(n = 100, d = .5),
				   verbose=FALSE, replications=1000,
				   parallel=TRUE, ncores = 2)
	expect_power(out2, .931)

	# with assigned defaults
	set.seed(1234)
	out <- Spower(p_my_t.test.defaults(n=NA), power=.8,
				  interval=c(2,500), maxiter=40, verbose=FALSE)
	expect_equal(out$n, 65.2, tolerance=.1)

	out2 <- Spower(p_my_t.test.defaults(),
				   replications=1000, verbose=FALSE)
	expect_power(out2, .484)

	# in parallel
	set.seed(1234)
	out <- Spower(p_my_t.test(n = NA, d = .5), power=.8,
				  interval=c(2,500), maxiter=40, verbose=FALSE,
				  parallel=TRUE, ncores = 2)
	expect_equal(out$n, 65.2, tolerance=.1)

	out2 <- Spower(p_my_t.test(n = 100, d = .5),
				   verbose=FALSE, replications=1000,
				   parallel=TRUE, ncores = 2)
	expect_power(out2, .931)

	# constants
	set.seed(4321)
	n <- 206
	n2_n1 <- 51/n
	p_2r(n=n, r.ab=.75, r.ab2=.88, n2_n1=n2_n1) |>
		Spower(replications=100, verbose=FALSE) -> out
	expect_power(out, .72)
	p_2r(n=n, r.ab=.75, r.ab2=.88, n2_n1=n2_n1) |>
		Spower(replications=100, verbose=FALSE,
			   parallel=TRUE, ncores=2) -> out2
	expect_power(out2, .72)

	# conflicting constants
	PI <- pi <- .65
	g <- .15
	p <- PI + g
	set.seed(123)
	p_prop.test(n=20, prop=p, pi=PI, alternative='greater') |>
		Spower(replications=100, verbose=FALSE) -> out

	# user-defined pi is found instead of base::pi
	set.seed(123)
	p_prop.test(n=20, prop=p, pi=pi, alternative='greater') |>
		Spower(replications=100, verbose=FALSE) -> out2
	expect_equal(out2$power, out$power)

	# two-sample Fisher exact test
	set.seed(1)
	p <- p_prop.test(50, prop=c(.5, .65), exact=TRUE)
	expect_true(is.numeric(p) && is.null(names(p)))
	res <- p_prop.test(50, prop=c(.5, .65), exact=TRUE, return_analysis=TRUE)
	expect_true(inherits(res, 'htest') && grepl('Fisher', res$method))

	# unnamed inputs
	p_t.test(100, .5) |> Spower(replications=10, verbose=FALSE) -> out
	expect_is(out, 'Spower')
})

test_that('p_anova.test unequal n with f', {

	skip_on_cran()

	# population f implied by the generated group means and SD
	n.ratios <- c(1, 2, 3)
	set.seed(1)
	dat <- gen_anova.test(n=1e5, k=3, f=.25, n.ratios=n.ratios)
	mod <- summary(lm(DV ~ group, dat))
	expect_equal(sqrt(mod$r.squared / (1 - mod$r.squared)), .25, tolerance=.02)

	# exact power from the noncentral F
	ref <- pf(qf(.95, 2, 117), 2, 117, ncp=120 * .25^2, lower.tail=FALSE)
	out <- Spower(p_anova.test(n=20, k=3, f=.25, n.ratios=n.ratios),
				  replications=4000, verbose=FALSE)
	expect_equal(out$power, ref, tolerance=.05)
})

test_that('group sizes with decimal ratios', {
	# 100 * 1.15 is slightly less than 115
	expect_length(gen_t.test(n=100, d=.5, n2_n1=1.15)[[2]], 115L)
	expect_length(gen_kruskal.test(n=100, k=2, n.ratios=c(1, 1.15), means=c(0, 0))[[2]], 115L)
	expect_equal(nrow(gen_anova.test(n=100, k=3, f=.2, n.ratios=c(1, 1.15, 1.15))), 330L)
	expect_equal(nrow(gen_var.test(n=100, vars=c(1, 2), n.ratios=c(1, 1.15))), 215L)
	expect_equal(gen_prop.test(n=100, prop=c(.5, .5), n.ratios=c(1, 1.15))[2, ], c(100, 115))
	expect_error(gen_anova.test(n=10, k=2, f=.2, n.ratios=c(1, 1.15)))
})

test_that('p_glm families', {

	set.seed(1)
	X <- data.frame(G = factor(rep(c('control', 'treatment'), each=500)),
					C = sample(50:100, 1000, replace=TRUE))

	# Gamma: shape = 1/dispersion
	dat <- gen_glm(y ~ G + C, X=X, betas=c(1, .5, .01),
				   family=Gamma(link='log'), dispersion=.5)
	mod <- glm(y ~ G + C, data=dat, family=Gamma(link='log'))
	expect_equal(unname(coef(mod)), c(1, .5, .01), tolerance=.2)
	expect_equal(summary(mod)$dispersion, .5, tolerance=.1)
	p <- p_glm(y ~ G + C, test="Gtreatment = 0", X=X, betas=c(1, .5, .01),
			   family=Gamma(link='log'), dispersion=.5)
	expect_true(p < .05)
	expect_error(p_glm(y ~ G + C, test="Gtreatment = 0", X=X, betas=c(1, .5, .01),
					   family=Gamma()), 'dispersion')

	# negative binomial, analysed with glm.nb (theta estimated)
	mod <- p_glm(y ~ G + C, test="Gtreatment = 0", X=X, betas=c(-2, .5, .02),
				 family=MASS::negative.binomial(2), return_analysis=TRUE)
	expect_true(inherits(mod, 'negbin'))
	expect_equal(mod$theta, 2, tolerance=.2)
	expect_equal(unname(coef(mod)), c(-2, .5, .02), tolerance=.2)

	# unsupported families, unless a sample() element is supplied
	expect_error(p_glm(y ~ G + C, test="Gtreatment = 0", X=X, betas=c(1, .5, .01),
					   family=inverse.gaussian()), 'not yet supported')
	fam <- quasipoisson()
	fam$sample <- function(mus) rpois(length(mus), lambda=mus)
	p <- p_glm(y ~ G + C, test="Gtreatment = 0", X=X, betas=c(-2, .5, .01),
			   family=fam)
	expect_true(p >= 0 && p <= 1)
})

test_that('call_inputs', {

	gen_twogroup <- function(n, dbeta, sdx1, sdx2, sigma, n2_n1 = 1, ...){
		X1 <- rnorm(n, sd=sdx1)
		X2 <- rnorm(n*n2_n1, sd=sdx2)
		X <- c(X1, X2)
		N <- length(X)
		S <- c(rep(0, n), rep(1, N-n))
		y <- dbeta * X*S + rnorm(N, sd=sigma)
		dat <- data.frame(y, X, S)
		dat
	}

	out <- p_glm(formula=y~X*S, test="X:S = 0",
				 n=28, n2_n1=44/28, sdx1=9.02914, sdx2=11.86779, dbeta=0.01592,
				 sigma=0.5578413, gen_fun=gen_twogroup) |> Spower(replications=2)
	expect_all_true(colnames(out) ==
						c("formula","test","sigma","n","n2_n1","sdx1","sdx2","dbeta",
						  "sig.level","power","REPLICATIONS","SIM_TIME","SEED","COMPLETED"))
})

test_that('p_lm.R2 fixed design', {

	skip_on_cran()

	# n = 33 and 129 give redundant columns in the factorial subset
	for(nk in list(c(20, 5), c(33, 7), c(96, 5), c(129, 9), c(200, 12))){
		n <- nk[1]; k <- nk[2]
		X <- as.matrix(gen_lm.R2(n, k=k, R2=.2)[,-1])
		expect_equal(unname(colMeans(X)), rep(0, k))
		expect_equal(unname(crossprod(X)), diag(n, k))
	}
	# balanced design remains two-level
	X <- gen_lm.R2(64, k=5, R2=.2)[,-1]
	expect_equal(sort(unique(round(unlist(X), 8))), c(-1, 1))

	# exact power from the noncentral F
	ref <- function(n, k, R2, R2_0=0, k.R2_0=0){
		df1 <- k - k.R2_0
		df2 <- n - k - 1
		pf(qf(.95, df1, df2), df1, df2, ncp=n * (R2 - R2_0) / (1 - R2),
		   lower.tail=FALSE)
	}
	set.seed(1)
	out <- Spower(p_lm.R2(n=20, R2=.4, k=5), replications=2000, verbose=FALSE)
	expect_equal(out$power, ref(20, 5, .4), tolerance=.06)
	out <- Spower(p_lm.R2(n=129, R2=.15, k=9, R2_0=.1, k.R2_0=5),
				  replications=2000, verbose=FALSE)
	expect_equal(out$power, ref(129, 9, .15, .1, 5), tolerance=.06)
})

test_that('undefined p-values', {

	# no events, so the test statistics are 0/0
	expect_equal(suppressWarnings(p_prop.test(n=10, prop=c(0, 0))), 1)
	expect_equal(p_mcnemar.test(n=10, prop=diag(2)/2), 1)
	expect_equal(suppressWarnings(
		p_chisq.test(n=10, P=matrix(c(.5, .5, 0, 0), 2))), 1)

	# power matches full enumeration when such samples are common
	n <- 40; prop <- c(.005, .05)
	grid <- expand.grid(a=0:n, b=0:n)
	ps <- suppressWarnings(mapply(\(a, b)
		prop.test(c(a, b), c(n, n), correct=FALSE)$p.value, grid$a, grid$b))
	exact <- sum((dbinom(grid$a, n, prop[1]) * dbinom(grid$b, n, prop[2]))[which(ps <= .05)])
	set.seed(1)
	out <- suppressWarnings(Spower(p_prop.test(n=n, prop=prop, correct=FALSE),
								   replications=20000, verbose=FALSE))
	expect_equal(out$power, exact, tolerance=4*sqrt(exact*(1-exact)/20000)/exact)
	expect_false('ERRORS' %in% names(out))
})

test_that('CI helpers', {
	expect_false(is.outside_CI(.3, c(.2, .4)))
	expect_true(is.outside_CI(.5, c(.2, .4)))
	expect_error(is.outside_CI(.5, c(.2, .4, .6)))
	expect_true(is.CI_within(c(.2, .4), c(.1, Inf)))
	expect_error(is.CI_within(c(.2, .4), .1))
})

test_that('p_lm.R2 nested test with R2_0 = 0', {

	# nuisance IVs are in the null model even when they explain nothing
	set.seed(1)
	p <- p_lm.R2(n=50, R2=.15, k=6, k.R2_0=5)
	set.seed(1)
	dat <- gen_lm.R2(n=50, R2=.15, k=6, k.R2_0=5)
	expect_equal(p, anova(lm(y ~ . - X1, dat), lm(y ~ ., dat))[2, 'Pr(>F)'])
	set.seed(1)
	out <- Spower(p_lm.R2(n=50, R2=.15, k=6, k.R2_0=5), replications=5000, verbose=FALSE)
	pow <- pf(qf(.95, 1, 43), 1, 43, ncp=50*.15/.85, lower.tail=FALSE)
	expect_equal(out$power, pow, tolerance=.03)
})

test_that('p_mediation methods', {

	skip_on_cran()

	set.seed(1)
	for(m in c('wald', 'MC', 'boot')){
		p <- p_mediation(50, a=.3, b=.3, cprime=.2, method=m, R=200)
		expect_true(p >= 0 && p <= 1)
	}
	expect_equal(Spower:::p_percentile(c(-1, 1:9)), .2)
	expect_equal(Spower:::p_percentile(1:10), 0)
	expect_error(p_mediation(50, a=.3, b=.3, cprime=.2, method='sobel'))

	# MC more powerful than Wald for small a*b
	set.seed(1)
	pw <- sapply(c('wald', 'MC'), \(m)
		 Spower(p_mediation(n=100, a=.25, b=.25, cprime=.2, method=m, R=500),
		 	   replications=200, verbose=FALSE)$power)
	expect_true(all(pw[-1] > pw[1]))
})

test_that('keep sig.direction', {

	set.seed(42)
	p_list <- function(n) list(p=p_t.test(n=n, d=.5), extra=1:3)
	out <- Spower(p_list(n=50), select='p', replications=50, verbose=FALSE)
	out2 <- Spower(p_list(n=50), select='p', replications=50, verbose=FALSE,
				   lastSpower=out)
	expect_equal(out2$REPLICATIONS, 100)
	up <- update(out, sig.level=.01)
	expect_true(up$power <= out$power)

	p_two <- function(n) c(a=p_t.test(n=n, d=.5), b=p_t.test(n=n, d=0))
	out <- Spower(p_two(n=50), select='b', replications=100, verbose=FALSE)
	up <- update(out, sig.level=.5)
	expect_true(up$power > .3)

	p_up <- function(n) 1 - p_t.test(n=n, d=.5)
	out <- Spower(p_up(n=50), sig.level=.95, sig.direction='above',
				  replications=100, verbose=FALSE)
	ref <- Spower(p_t.test(n=50, d=.5), replications=100, verbose=FALSE)
	up <- update(out, sig.level=.99)
	expect_true(up$power < out$power)
	out2 <- Spower(p_up(n=50), sig.level=.95, sig.direction='above',
				   replications=100, verbose=FALSE, lastSpower=out)
	expect_true(abs(out2$power - out$power) < .2)

	expect_error(Spower(p_up(n=50), beta_alpha=4, sig.direction='above',
						replications=10, verbose=FALSE))
	p_l <- function(n) p_t.test(n=n, d=.5) < .05
	expect_error(Spower(p_l(n=50), beta_alpha=4, replications=10, verbose=FALSE))

})

test_that('solve with multiple outputs uses the first', {

	# one value per replication for SimSolve()
	fo <- list(sig.direction='below')
	cond <- data.frame(sig.level=.05)
	res <- data.frame(a=c(.01, .02, .5, .03), b=1)
	expect_equal(Spower:::Internal_Summarise(cond, res, fo), c(power=.75))
	expect_equal(Spower:::Internal_Summarise(cond, res, c(fo, select='b')), c(power=0))
	expect_equal(Spower:::Internal_Summarise(cond, res, list(select=c('b', 'a'))),
				 c(power=0))
	expect_equal(Spower:::Internal_Summarise(cond, res < .05, fo), c(power=.75))
	cond$sig.level <- .95
	expect_equal(Spower:::Internal_Summarise(cond, 1 - res, list(sig.direction='above')),
				 c(power=.75))

	skip_on_cran()

	# second p-value has less power, so the solution was too large when pooled
	set.seed(1234)
	n <- pwr::pwr.t.test(d=.5, power=.80)$n
	p_two <- function(n) c(a=p_t.test(n=n, d=.5), b=p_t.test(n=n, d=.3))
	out <- Spower(p_two(n=interval(10, 300)), power=.80, verbose=FALSE)
	expect_lt(abs(out$n - n), 5)

	p_up <- function(n) 1 - p_two(n)
	out <- Spower(p_up(n=interval(10, 300)), power=.80, sig.level=.95,
				  sig.direction='above', verbose=FALSE)
	expect_lt(abs(out$n - n), 5)
})

test_that('printed output', {

	set.seed(1)
	out <- Spower(p_t.test(n=50, d=3), replications=50, verbose=FALSE)
	# everything is sent to the standard output
	expect_no_message(txt <- capture.output(ret <- print(out)))
	expect_identical(ret, out)
	expect_match(txt, 'Estimate of power: 1.000', fixed=TRUE, all=FALSE)
	expect_match(txt, '95% Confidence Interval: [0.929, 1.000]', fixed=TRUE, all=FALSE)
	expect_match(txt, 'Execution time', all=FALSE)

	out <- Spower(p_t.test(n=50, d=.5), replications=200, beta_alpha=2, verbose=FALSE)
	txt <- capture.output(print(out))
	expect_equal(sum(grepl('Confidence Interval', txt)), 2L)
	expect_equal(Spower:::format_time(c(5.7, 93784)), c('00:00:05', '26:03:04'))

	for(x in c(0, 13, 50))
		expect_equal(Spower:::wilson_CI(x/50, 50, .90), as.vector(
			prop.test(x, 50, conf.level=.90, correct=FALSE)$conf.int))
})

test_that('update compromise', {

	two <- function(n, d){
		p <- p_t.test(n=n, d=d)
		c(a=p, b=p/2)
	}
	set.seed(1)
	out <- Spower(two(n=50, d=.5), replications=500, verbose=FALSE)
	comp <- update(out, beta_alpha=2)
	df <- as.data.frame(comp)
	expect_equal(nrow(df), 1L)
	expect_false(any(c('power.a', 'power.b') %in% colnames(df)))
	expect_equal(unname((1 - df$power) / df$sig.level), 2)
	expect_true(df$CI_2.5 < df$power && df$power < df$CI_97.5)
	expect_output(print(comp), 'power')
	# and back again
	back <- update(comp, sig.level=.05)
	expect_equal(back$power.a, out$power.a)
	expect_equal(back$power.b, out$power.b)
	expect_equal(colnames(as.data.frame(back)), colnames(as.data.frame(out)))

	one_minus <- function(n, d) 1 - p_t.test(n=n, d=d)
	out <- Spower(one_minus(n=50, d=.5), sig.level=.95, sig.direction='above',
				  replications=50, verbose=FALSE)
	expect_error(update(out, beta_alpha=2), 'not supported')
	expect_error(Spower(p_t.test(n=500, d=1), beta_alpha=2, replications=50,
						verbose=FALSE), 'too close to 1')
})

test_that('informative errors', {

	expect_error(p_t.test(n=NA, d=.5) |>
				 	Spower(power=80, interval=c(2,500), verbose=FALSE), 'power must be')
	expect_error(Spower(p_t.test(n=50, d=.5), sig.level=5), 'sig.level must be')
	expect_error(Spower(p_t.test(n=50, d=.5), predCI=95), 'predCI must be')

	# the experiment's error is reported
	expect_no_warning(expect_error(
		Spower(p_t.test(n=50), replications=10, verbose=FALSE), '"d" is missing'))
	expect_error(p_t.test(n=NA) |>
				 	Spower(power=.8, interval=c(5, 50), verbose=FALSE), '"d" is missing')
})
