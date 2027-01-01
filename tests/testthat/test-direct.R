# p-values that are computed directly must match the original test functions, which are
# still used when return_analysis = TRUE

library(Spower)

# same data (and so p-value) with both versions
expect_same_p <- function(expr, p = \(x) x$p.value, seeds = 1:10){
	expr <- substitute(expr)
	env <- parent.frame()
	full <- expr
	full$return_analysis <- TRUE
	for(seed in seeds){
		set.seed(seed)
		direct <- eval(expr, env)
		state <- .Random.seed
		set.seed(seed)
		ref <- unname(p(eval(full, env)))
		expect_equal(unname(direct), ref, tolerance=1e-10)
		expect_identical(state, .Random.seed)
	}
}

test_that('direct group comparisons', {
	expect_same_p(p_anova.test(n=10, k=3, f=.4))
	expect_same_p(p_anova.test(n=10, k=3, f=.4, n.ratios=c(1, 2, 3)))
	expect_same_p(p_anova.test(n=2, k=2, means=c(0, 1), sds=c(1, 2)))
	expect_same_p(p_anova.test(n=10, k=3, f=.4, var.equal=FALSE))
	expect_same_p(p_kruskal.test(n=5, k=3, means=c(0, .5, 1), n.ratios=c(1, 2, 1)))
	ties <- function(n, k, ...) lapply(1:k, \(i) rpois(n, i))
	expect_same_p(p_kruskal.test(n=10, k=3, gen_fun=ties, means=NULL))
	expect_same_p(p_var.test(n=10, vars=c(1, 2, 3)))
	# more than 9 groups, whose labels are not sorted numerically
	expect_same_p(p_var.test(n=5, vars=1:11, n.ratios=rep(1:2, length.out=11)))
	expect_same_p(p_var.test(n=10, vars=c(1, 2), test='Levene'))
	for(alt in c('two.sided', 'less', 'greater'))
		expect_same_p(p_var.test(n=10, vars=c(1, 2), n.ratios=c(1, 2), alternative=alt))
})

test_that('direct correlations and regressions', {
	slope <- \(beta0) \(mod) car::lht(mod, paste0('x = ', beta0))$`Pr`[2]
	expect_same_p(p_slr(n=10, beta=.3, sd_x=1, sd_y=2), p=slope(0))
	expect_same_p(p_slr(n=10, beta=.3, sd_x=1, sd_y=2, beta0=-.25), p=slope(-.25))
	for(method in c('pearson', 'kendall', 'spearman'))
		for(rho in c(0, .2))
			expect_same_p(p_r(n=15, r=.4, rho=rho, method=method, alternative='greater'))

	for(alt in c('two.sided', 'less', 'greater')){
		for(test in c('steiger1980', 'meng1992', 'williams1959'))
			expect_same_p(p_2r(n=20, r.ab=.3, r.ac=.5, r.bc=.2, test=test, alternative=alt),
						  p=\(x) slot(x, test)$p.value)
		for(test in c('steiger1980', 'silver2004'))
			expect_same_p(p_2r(n=20, r.ab=.3, r.ac=.4, r.bc=.2, r.ad=.1, r.bd=.35, r.cd=.5,
							   test=test, alternative=alt),
						  p=\(x) slot(x, test)$p.value)
		expect_same_p(p_2r(n=20, r.ab=.3, r.ab2=.5, n2_n1=2, alternative=alt),
					  p=\(x) slot(x, 'fisher1925')$p.value)
	}
})

test_that('direct ansari', {
	for(alt in c('two.sided', 'less', 'greater')){
		# run twice, so that stored p-values are also used
		for(i in 1:2){
			expect_same_p(p_scale(n=10, scale=2, n2_n1=1.5, alternative=alt))
			expect_same_p(p_scale(n=11, scale=2, alternative=alt))
		}
		expect_same_p(p_scale(n=60, scale=2, alternative=alt))
	}
	expect_same_p(p_scale(n=20, scale=2, exact=FALSE))
	expect_same_p(p_scale(n=52, scale=2, exact=TRUE), seeds=1:2)
	rounded <- function(n, ...) round(rnorm(n), 1)
	expect_same_p(suppressWarnings(p_scale(n=20, scale=1, parent=rounded)),
				  seeds=integer(0))
	set.seed(1)
	p <- suppressWarnings(p_scale(n=20, scale=1, parent=rounded))
	set.seed(1)
	expect_equal(p, suppressWarnings(
		ansari.test(rounded(20), rounded(20)))$p.value)
	expect_same_p(p_scale(n=20, scale=2, test='Mood'))
})

test_that('direct linear hypotheses', {
	X <- data.frame(G=factor(rep(c('a', 'b', 'c'), each=20)), C=rep(1:20, 3))
	tests <- list('Gb = 0', c('Gb = 0', 'Gc = 0'), 'Gb - Gc = 0', '2*C = .1',
				  '(Intercept) = 1', 'Gb = Gc')
	fams <- list(gaussian(), binomial(), poisson())
	for(fam in fams){
		for(tst in tests)
			expect_same_p(p_glm(y ~ G + C, X=X, betas=c(.1, .3, .5, .02), test=tst,
								sigma=1, family=fam),
						  p=\(mod) car::lht(mod, tst)$`Pr`[2], seeds=1:2)
	}
	# hypothesis matrices, and several tests
	L <- c(0, 1, 0, 0)
	set.seed(1)
	ps <- p_glm(y ~ G + C, X=X, betas=c(.1, .3, .5, .02), sigma=1,
				test=list('Gb = 0', L))
	expect_equal(ps[[1]], ps[[2]])
	expect_named(ps, c('test_1', 'test_2'))
})

test_that('original functions used when required', {
	# missing values
	gen <- function(...){
		dat <- gen_slr(...)
		dat$y[2] <- NA
		dat
	}
	expect_same_p(p_slr(n=10, beta=.3, sd_x=1, sd_y=1, gen_fun=gen),
				  p=\(mod) car::lht(mod, 'x = 0')$`Pr`[2])
	expect_same_p(p_kruskal.test(n=5, k=2, means=NULL,
								 gen_fun=\(n, ...) list(c(NA, rnorm(n)), rnorm(n))))
	# same errors as before
	expect_error(p_anova.test(n=1, k=3, f=.2), 'not enough observations')
	expect_error(p_slr(n=2, beta=.3, sd_x=1, sd_y=1))
})
