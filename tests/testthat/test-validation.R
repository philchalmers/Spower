context('validation')

# Simulated power compared to reference values which do not depend on Spower
# (see helper-reference.R), or to the values reported in the G*Power 3.1 manual.
# Set SPOWER_VALIDATION_REPS to a larger number for a stricter comparison.

library(Spower)

# simulation-heavy; too slow for CRAN
skip_on_cran()

R <- as.integer(Sys.getenv('SPOWER_VALIDATION_REPS', '2000'))

test_that('reference functions', {

	# null distributions known to base R
	d <- rank_dist(c(5, 6), list(pnorm, pnorm), lim=c(-8, 8))
	expect_equal(as.vector(tapply(d$prob, d$sums[,1], sum)),
				 dwilcox(0:30, 5, 6), tolerance=1e-5)
	expect_equal(signrank_dist(8, pnorm, 8), dsignrank(0:36, 8), tolerance=1e-5)
	expect_equal(ref_ks1(10, F_of_Q0=identity), .05, tolerance=1e-6)

	# G*Power 3.1 manual, examples 3.3, 7.3, 13.1, and 14.3
	expect_equal(ref_r_fisher(1929, r=.65, rho0=.60), .95, tolerance=2e-3)
	expect_equal(ref_R2_random(95, k=5, R2=.1), .662, tolerance=2e-3)
	expect_equal(ref_F(5, 89, 95 * .1/.9), .673, tolerance=2e-3)
	expect_equal(ref_F(4, 80, 90 * .05/.7, sig.level=.01), .241, tolerance=2e-3)
})

test_that('p_anova.test', {

	set.seed(1)
	Spower(p_anova.test(n=20, k=4, f=.28), replications=R, verbose=FALSE) |>
		expect_power(ref_F(3, 76, 80 * .28^2))

	# explicit means, common SD of 2, unequal group sizes
	ns <- c(20, 40, 30)
	means <- c(0, 1, 1.5)
	ncp <- sum(ns * (means - weighted.mean(means, ns))^2) / 4
	Spower(p_anova.test(n=20, k=3, means=c(0, 1, 1.5), sds=c(2, 2, 2),
						n.ratios=c(1, 2, 1.5)),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_F(2, 87, ncp))

	# two groups reduce to the t-test
	set.seed(2)
	dat <- gen_anova.test(n=15, k=2, means=c(0, .5), sds=c(1, 3))
	for(eq in c(TRUE, FALSE)){
		p <- p_anova.test(n=15, k=2, var.equal=eq, gen_fun=\(...) dat)
		expect_equal(p, t.test(DV ~ group, dat, var.equal=eq)$p.value)
	}

	# G*Power example 10.3
	Spower(p_anova.test(n=39, k=10, f=.25), replications=R, verbose=FALSE) |>
		expect_power(ref_F(9, 380, 390 * .25^2))
})

test_that('p_chisq.test', {

	gof <- function(P0) function(tabs){
		E <- sum(tabs[1,]) * P0
		pchisq(colSums((t(tabs) - E)^2 / E), length(P0) - 1, lower.tail=FALSE)
	}

	# goodness of fit with explicit probabilities
	set.seed(1)
	Spower(p_chisq.test(50, P0=c(.25, .25, .5), P=c(.4, .25, .35)),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_multinom(50, c(.4, .25, .35), gof(c(.25, .25, .5))))

	# effect size w, where all deviation from uniform is due to the first cell
	for(df in 1:3){
		p0 <- 1/(df+1)
		p1 <- p0 + .35 * sqrt(p0 * (1 - p0))
		P <- c(p1, rep((1 - p1)/df, df))
		expect_equal(sqrt(sum((P - p0)^2 / p0)), .35)
		Spower(p_chisq.test(50, w=.35, df=df), replications=R, verbose=FALSE) |>
			expect_power(ref_multinom(50, P, gof(rep(p0, df+1))))
	}

	# 2x2 test of independence, with and without the continuity correction
	indep <- function(correct) function(tabs){
		n <- sum(tabs[1,])
		num <- abs(tabs[,1]*tabs[,4] - tabs[,2]*tabs[,3])
		if(correct) num <- pmax(num - n/2, 0)
		X2 <- n * num^2 / ((tabs[,1]+tabs[,2]) * (tabs[,3]+tabs[,4]) *
						   	(tabs[,1]+tabs[,3]) * (tabs[,2]+tabs[,4]))
		pchisq(X2, 1, lower.tail=FALSE)
	}
	P <- matrix(c(.35, .15, .2, .3), 2, 2)
	suppressWarnings(	# small expected frequencies
		Spower(p_chisq.test(40, P=P), replications=R, verbose=FALSE)) |>
		expect_power(ref_multinom(40, P, indep(TRUE)))
	suppressWarnings(
		Spower(p_chisq.test(40, P=P, correct=FALSE), replications=R, verbose=FALSE)) |>
		expect_power(ref_multinom(40, P, indep(FALSE)))
})

test_that('p_mcnemar.test', {

	mcnemar <- function(correct) function(tabs){
		d <- abs(tabs[,2] - tabs[,3])
		if(correct) d <- pmax(d - 1, 0)
		pchisq(d^2 / (tabs[,2] + tabs[,3]), 1, lower.tail=FALSE)
	}

	# G*Power example 5.3 (O'Brien, 2002)
	prop <- matrix(c(.54, .32, .08, .06), 2, 2)
	set.seed(1)
	Spower(p_mcnemar.test(n=50, prop=prop), replications=R, verbose=FALSE) |>
		expect_power(ref_multinom(50, prop, mcnemar(TRUE)))
	Spower(p_mcnemar.test(n=50, prop=prop, correct=FALSE),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_multinom(50, prop, mcnemar(FALSE)))

	# odds ratio is pi_12 / pi_21
	Spower(p_mcnemar.test(n=50, OR=.25, prop.disc=.4),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_multinom(50, prop, mcnemar(TRUE)))
	big <- p_mcnemar.test(n=1e6, OR=.25, prop.disc=.4,
						  gen_fun=\(n, prop, ...) round(n * prop),
						  return_analysis=TRUE)
	expect_equal(unname(big$statistic), (240000 - 1)^2 / 400000)
})

test_that('p_kruskal.test', {

	# exact power of the test with chi-squared reference distribution
	ref <- function(ns, means){
		N <- sum(ns)
		d <- rank_dist(ns, lapply(means, \(m) \(x) pnorm(x, m)), lim=c(-7, 9),
					   ngrid=501)
		H <- 12 / (N*(N+1)) * colSums(t(d$sums)^2 / ns) - 3*(N+1)
		sum(d$prob[pchisq(H, length(ns) - 1, lower.tail=FALSE) < .05])
	}
	set.seed(1)
	Spower(p_kruskal.test(n=5, k=3, means=c(0, 1, 2)),
		   replications=R, verbose=FALSE) |>
		expect_power(ref(c(5, 5, 5), c(0, 1, 2)))
	Spower(p_kruskal.test(n=4, k=3, means=c(0, .5, 2), n.ratios=c(1, 1.5, 1)),
		   replications=R, verbose=FALSE) |>
		expect_power(ref(c(4, 6, 4), c(0, .5, 2)))
})

test_that('p_wilcox.test', {

	# two-sided p-values from the exact null distribution
	p2 <- \(lower, upper) pmin(2 * pmin(lower, upper), 1)

	# two-sample, n = 8 and 12
	d <- rank_dist(c(8, 12), list(\(x) pnorm(x, 1), pnorm), lim=c(-7, 8))
	W <- d$sums[,1] - 36
	lower <- pwilcox(W, 8, 12)
	upper <- pwilcox(W - 1, 8, 12, lower.tail=FALSE)
	set.seed(1)
	Spower(p_wilcox.test(n=8, d=1, n2_n1=1.5), replications=R, verbose=FALSE) |>
		expect_power(sum(d$prob[p2(lower, upper) < .05]))
	Spower(p_wilcox.test(n=8, d=1, n2_n1=1.5, alternative='greater'),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(d$prob[upper < .05]))
	z <- W - 48
	z <- (z - sign(z)/2) / sqrt(8 * 12 * 21 / 12)
	Spower(p_wilcox.test(n=8, d=1, n2_n1=1.5, exact=FALSE),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(d$prob[2 * pnorm(-abs(z)) < .05]))

	# signed-rank tests, n = 12 (differences have variance 2 when paired)
	V <- 0:78
	lower <- psignrank(V, 12)
	upper <- psignrank(V - 1, 12, lower.tail=FALSE)
	prob <- signrank_dist(12, \(x) pnorm(x, .8), lim=9)
	Spower(p_wilcox.test(n=12, d=.8, type='one.sample'),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(prob[p2(lower, upper) < .05]))
	Spower(p_wilcox.test(n=12, d=1, mu=.2, type='one.sample', alternative='greater'),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(prob[upper < .05]))
	prob <- signrank_dist(12, \(x) pnorm(x, .8, sqrt(2)), lim=12)
	Spower(p_wilcox.test(n=12, d=.8, type='paired'),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(prob[p2(lower, upper) < .05]))

	# G*Power example 22.1
	Spower(p_wilcox.test(n=649, d=.1, type='one.sample', alternative='greater'),
		   replications=R, verbose=FALSE) |>
		expect_power(.800)
})

test_that('p_scale', {

	# second group has SD of 3; n = 10 and 15
	N <- 25
	cdfs <- list(pnorm, \(x) pnorm(x, sd=3))
	set.seed(1)

	a <- pmin(1:N, N:1)
	d <- rank_dist(c(10, 15), cdfs, lim=c(-20, 20), score=a)
	null <- rank_dist(c(10, 15), list(pnorm, pnorm), lim=c(-8, 8), score=a)
	lower <- sapply(d$sums[,1], \(s) sum(null$prob[null$sums[,1] <= s]))
	upper <- sapply(d$sums[,1], \(s) sum(null$prob[null$sums[,1] >= s]))
	Spower(p_scale(n=10, scale=3, n2_n1=1.5), replications=R, verbose=FALSE) |>
		expect_power(sum(d$prob[2 * pmin(lower, upper) < .05]))
	# alternative refers to the scale of group 1 relative to group 2
	Spower(p_scale(n=10, scale=3, n2_n1=1.5, alternative='less'),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(d$prob[upper < .05]))

	d <- rank_dist(c(10, 15), cdfs, lim=c(-20, 20), score=(1:N - (N+1)/2)^2)
	z <- (d$sums[,1] - 10 * (N^2 - 1) / 12) /
		sqrt(10 * 15 * (N + 1) * (N^2 - 4) / 180)
	Spower(p_scale(n=10, scale=3, n2_n1=1.5, test='Mood'),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(d$prob[2 * pnorm(-abs(z)) < .05]))
	Spower(p_scale(n=10, scale=3, n2_n1=1.5, test='Mood', alternative='less'),
		   replications=R, verbose=FALSE) |>
		expect_power(sum(d$prob[pnorm(z) < .05]))
})

test_that('p_ks.test', {

	p1 <- function(n) rnorm(n, mean=.8)
	p2 <- function(n) rnorm(n)
	set.seed(1)

	# one-sample
	Spower(p_ks.test(n=10, p1=p1, parent=pnorm), replications=R, verbose=FALSE) |>
		expect_power(ref_ks1(10, F_of_Q0=\(u) pnorm(qnorm(u), mean=.8)))
	# null distribution parameters passed through ...
	Spower(p_ks.test(n=10, p1=p1, parent=pnorm, mean=.8, sd=1),
		   replications=R, verbose=FALSE) |>
		expect_power(.05)

	# two-sample, n = 8 and 12
	cdfs <- list(\(x) pnorm(x, .8), pnorm)
	Spower(p_ks.test(n=8, p1=p1, p2=p2, n2_n1=1.5),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_ks2(c(8, 12), cdfs, lim=c(-7, 8)))
	# 'greater': distribution function of group 1 lies above that of group 2
	Spower(p_ks.test(n=8, p1=p2, p2=p1, n2_n1=1.5, alternative='greater'),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_ks2(c(8, 12), rev(cdfs), lim=c(-7, 8),
							 alternative='greater'))
})

test_that('p_shapiro.test', {

	# For n = 3 the p-value has a closed form, and with exponential data the
	# ratio of the spacings has distribution function 2r / (1 + r)
	ref <- function(sig.level){
		w <- sin(asin(sqrt(.75)) + sig.level * pi/6)^2
		r0 <- (1 - sqrt(1 - 4 * (1 - .75/w))) / 2
		2*r0 / (1 + r0) + 1 - 2*(1 - r0) / (2 - r0)
	}
	set.seed(1)
	out <- Spower(p_shapiro.test(rexp(3)), replications=R, verbose=FALSE)
	expect_power(out, ref(.05))
	expect_power(update(out, sig.level=.5), ref(.5))
	Spower(p_shapiro.test(rnorm(50)), replications=R, verbose=FALSE) |>
		expect_power(.05)
})

test_that('p_r', {

	set.seed(1)
	for(alt in c('two.sided', 'greater'))
		Spower(p_r(n=50, r=.3, alternative=alt), replications=R, verbose=FALSE) |>
			expect_power(ref_r(50, .3, alternative=alt))
	Spower(p_r(n=50, r=-.3, alternative='less'), replications=R, verbose=FALSE) |>
		expect_power(ref_r(50, -.3, alternative='less'))

	# non-zero null
	Spower(p_r(n=40, r=.4, rho=.7), replications=R, verbose=FALSE) |>
		expect_power(ref_r_fisher(40, .4, .7))
	Spower(p_r(n=40, r=.4, rho=.7, alternative='less'),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_r_fisher(40, .4, .7, alternative='less'))
	# G*Power example 3.3
	Spower(p_r(n=1929, r=.65, rho=.60), replications=R, verbose=FALSE) |>
		expect_power(.95)

	# rank correlations: nominal Type I error rate when rho is the population
	# value implied by the bivariate normal distribution
	rho_s <- 6/pi * asin(.5/2)
	tau <- 2/pi * asin(.5)
	Spower(p_r(n=100, r=.5, rho=rho_s, method='spearman'),
		   replications=R, verbose=FALSE) |> expect_power(.05)
	Spower(p_r(n=100, r=.5, rho=tau, method='kendall'),
		   replications=R, verbose=FALSE) |> expect_power(.05)
})

test_that('p_slr', {

	set.seed(1)
	# G*Power example 12.3 reports .2389
	Spower(p_slr(n=100, beta=-0.0667, sd_x=7.5, sd_y=4),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_r(100, -0.0667 * 7.5/4))

	# non-zero null slope; equivalent to testing the correlation between x and
	# y - beta0 * x
	sd_e <- sqrt(4 - .5^2)
	Spower(p_slr(n=40, beta=.5, beta0=.1, sd_x=1, sd_y=2),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_r(40, .4 / sqrt(.4^2 + sd_e^2)))
})

test_that('p_lm.R2', {

	# With fixed predictors the noncentrality is computed from the generated
	# design, and should be close to the n * f2 used by G*Power
	ref <- function(n, k, R2, R2_0=0, k.R2_0=0, R2.resid=1-R2, sig.level=.05){
		X <- as.matrix(gen_lm.R2(n, k=k, R2=R2)[,-1])
		ncp <- ref_R2_ncp(X, R2=R2, R2_0=R2_0, k.R2_0=k.R2_0, R2.resid=R2.resid)
		expect_equal(ncp, n * (R2 - R2_0) / R2.resid, tolerance=.02)
		ref_F(k - k.R2_0, n - k - 1, ncp, sig.level=sig.level)
	}

	set.seed(1)
	# G*Power examples 13.1 (.673), 14.3 (.241 and .80), and 14.3b (.767)
	Spower(p_lm.R2(n=95, R2=.1, k=5), replications=R, verbose=FALSE) |>
		expect_power(ref(95, 5, R2=.1))
	Spower(p_lm.R2(n=90, R2=.3, k=9, R2_0=.25, k.R2_0=5), sig.level=.01,
		   replications=R, verbose=FALSE) |>
		expect_power(ref(90, 9, R2=.3, R2_0=.25, k.R2_0=5, sig.level=.01))
	Spower(p_lm.R2(n=242, R2=.3, k=9, R2_0=.25, k.R2_0=5), sig.level=.01,
		   replications=R, verbose=FALSE) |>
		expect_power(ref(242, 9, R2=.3, R2_0=.25, k.R2_0=5, sig.level=.01))
	Spower(p_lm.R2(n=200, R2=.16, R2_0=.1, k=12, k.R2_0=9, R2.resid=.8),
		   sig.level=.01, replications=R, verbose=FALSE) |>
		expect_power(ref(200, 12, R2=.16, R2_0=.1, k.R2_0=9, R2.resid=.8,
						 sig.level=.01))

	# random predictors (G*Power example 7.3)
	Spower(p_lm.R2(n=95, R2=.1, k=5, fixed=FALSE),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_R2_random(95, k=5, R2=.1))
	Spower(p_lm.R2(n=25, R2=.4, k=3, fixed=FALSE),
		   replications=R, verbose=FALSE) |>
		expect_power(ref_R2_random(25, k=3, R2=.4))
})

test_that('p_var.test', {

	set.seed(1)
	# one-sample (G*Power example 26.3 with n = 81)
	crit <- 1.5 * qchisq(.05, 80)
	Spower(p_var.test(n=81, vars=1, sigma2=1.5, alternative='less'),
		   replications=R, verbose=FALSE) |>
		expect_power(pchisq(crit, 80))
	crit <- qchisq(c(.025, .975), 29) / 1.8
	Spower(p_var.test(n=30, vars=1.8, sigma2=1), replications=R, verbose=FALSE) |>
		expect_power(pchisq(crit[1], 29) + 1 - pchisq(crit[2], 29))

	# two-sample F-test with n = 30 and 45
	crit <- qf(c(.025, .975), 29, 44) * 2
	Spower(p_var.test(n=30, vars=c(1, 2), n.ratios=c(1, 1.5)),
		   replications=R, verbose=FALSE) |>
		expect_power(pf(crit[1], 29, 44) + 1 - pf(crit[2], 29, 44))
	Spower(p_var.test(n=30, vars=c(1, 2), n.ratios=c(1, 1.5), alternative='less'),
		   replications=R, verbose=FALSE) |>
		expect_power(pf(2 * qf(.05, 29, 44), 29, 44))
	# G*Power example 15.3
	Spower(p_var.test(n=193, vars=c(1, 1.5)), replications=R, verbose=FALSE) |>
		expect_power(.80)

	# multi-sample statistics
	dat <- gen_var.test(n=20, vars=c(1, 2, 3), n.ratios=c(1, 2, 1))
	gen <- function(...) dat
	v <- with(dat, tapply(DV, group, var))
	nu <- c(19, 39, 19)
	K2 <- sum(nu) * log(weighted.mean(v, nu)) - sum(nu * log(v))
	expect_equal(p_var.test(20, vars=1:3, test='Bartlett', correct=FALSE, gen_fun=gen),
				 pchisq(K2, 2, lower.tail=FALSE))
	expect_equal(p_var.test(20, vars=1:3, test='Fligner', gen_fun=gen),
				 fligner.test(DV ~ group, dat)$p.value)
	dev <- with(dat, abs(DV - ave(DV, group)))
	expect_equal(p_var.test(20, vars=1:3, test='Levene', gen_fun=gen),
				 anova(lm(dev ~ dat$group))$`Pr(>F)`[1])
})

test_that('p_mauchly.test', {

	# statistic agrees with stats::mauchly.test(); p-value there includes an
	# additional second-order term
	set.seed(1)
	dat <- gen_mauchly.test(60, sigma=diag(c(1, 2, 1, 3)))
	res <- mauchlys.test(dat)
	ref <- mauchly.test(lm(dat ~ 1), X = ~ 1)
	expect_equal(res$W, unname(ref$statistic))
	expect_equal(res$p.value, ref$p.value, tolerance=.01)

	# With three measures there are two orthonormal contrasts. After rotating
	# these to be independent, W is a function of an F variate and an
	# independent beta variate
	ref <- function(n, sigma){
		C <- cbind(c(1, -1, 0)/sqrt(2), c(1, 1, -2)/sqrt(6))
		lam <- eigen(t(C) %*% sigma %*% C)$values
		wc <- exp(-qchisq(.95, 2) / ((n-1) * (1 - 12 / (12 * (n-1)))))
		integrate(\(f){
			v <- f * lam[1]/lam[2]
			pbeta(pmin(wc * (1 + v)^2 / (4*v), 1), (n-2)/2, 1/2) * df(f, n-1, n-1)
		}, 0, Inf, rel.tol=1e-8)$value
	}
	sigma <- diag(c(1, 2, 1))
	Spower(p_mauchly.test(50, sigma=sigma), replications=R, verbose=FALSE) |>
		expect_power(ref(50, sigma))
	sigma <- matrix(c(1, .8, .3, .8, 1, .5, .3, .5, 1), 3, 3)
	Spower(p_mauchly.test(20, sigma=sigma), replications=R, verbose=FALSE) |>
		expect_power(ref(20, sigma))
	CS <- matrix(.5, 3, 3) + diag(.5, 3)	# sphericity holds
	Spower(p_mauchly.test(20, sigma=CS), replications=R, verbose=FALSE) |>
		expect_power(ref(20, CS))
})

test_that('p_r.cat', {

	# G*Power example 31.3
	r <- 0.2399846
	tauX <- qnorm(389/930)
	tauY <- qnorm(370/930)

	# SE under the null
	SE0 <- sqrt(prod(pnorm(c(tauX, -tauX, tauY, -tauY)))) /
		(dnorm(tauX) * dnorm(tauY))
	expect_equal(ref_tetra(tauX, tauY, r=0), SE0, tolerance=1e-4)
	expect_equal(SE_r.cat(463, rho=0, tauX=tauX, tauY=tauY),
				 SE0 / sqrt(463), tolerance=.1)

	set.seed(1)
	Rc <- max(R %/% 4L, 500L)	# slower to estimate
	Spower(p_r.cat(n=463, r=r, tauX=tauX, tauY=tauY, score=TRUE,
				   SE.H0=SE0 / sqrt(463), alternative='greater'),
		   replications=Rc, verbose=FALSE) |>
		expect_power(.95)

	# Wald test, using the asymptotic distribution. The SE depends on the
	# estimate, so first find the smallest estimate which is significant
	se <- \(r) ref_tetra(0, .5, r=r) / sqrt(300)
	rc <- uniroot(\(r) r - qnorm(.975) * se(r), c(.01, .6))$root
	Spower(p_r.cat(n=300, r=.3, tauX=0, tauY=.5), replications=Rc, verbose=FALSE) |>
		expect_power(pnorm((.3 - rc) / se(.3)))

	# polyserial, H0 true. The Wald test is slightly liberal at this n (about
	# .06), so the number of replications is fixed
	Spower(p_r.cat(n=200, r=.4, rho=.4, tauX=c(-.5, .5)),
		   replications=500, verbose=FALSE) |>
		expect_power(.05)
})

# The direct computations should give the same p-values as the modelling functions
test_that('p_mediation matches lavaan', {

	wald <- function(fit){
		PE <- lavaan::parameterEstimates(fit)
		PE$pvalue[PE$lhs == 'ab']
	}
	set.seed(1)
	for(i in 1:10){
		dat <- gen_mediation(n=40, a=.3, b=-.4, cprime=.2, sd.X=2, sd.M=1.5,
							 sd.Y=3, dichotomous.X = i > 5)
		gen <- function(...) dat
		fit <- p_mediation(40, gen_fun=gen, return_analysis=TRUE)
		expect_equal(p_mediation(40, gen_fun=gen), wald(fit), tolerance=1e-6)
	}
	# listwise deletion
	dat$M[3] <- dat$Y[7] <- NA
	fit <- p_mediation(40, gen_fun=gen, return_analysis=TRUE)
	expect_equal(p_mediation(40, gen_fun=gen), wald(fit), tolerance=1e-6)
	# estimates used by method = 'MC'
	dat <- na.omit(dat)
	V <- lavaan::vcov(fit)[c('a', 'b'), c('a', 'b')]
	est <- Spower:::ols_slope(cbind(1, dat$M, dat$X), dat$Y)
	expect_equal(est$est, unname(lavaan::coef(fit)['b']), tolerance=1e-6)
	expect_equal(est$se^2, V['b', 'b'], tolerance=1e-6)
	expect_equal(V['a', 'b'], 0, tolerance=1e-8)

	dat$M <- dat$X
	expect_error(p_mediation(40, gen_fun=gen), 'collinear')
})

test_that('p_lm.R2 matches lm', {

	ref <- function(dat, k0 = 0){
		mod0 <- if(k0 == 0) lm(y ~ 1, dat) else lm(y ~ ., dat[, c(1, 1:k0 + 2)])
		anova(mod0, lm(y ~ ., dat))[2, 'Pr(>F)']
	}
	set.seed(1)
	for(i in 1:5){
		dat <- gen_lm.R2(30, k=5, R2=.3, R2_0=.1, k.R2_0=2, fixed.X = i > 2)
		gen <- function(...) dat
		expect_equal(p_lm.R2(30, R2=.3, k=5, gen_fun=gen), ref(dat))
		expect_equal(p_lm.R2(30, R2=.3, k=5, R2_0=.1, k.R2_0=2, gen_fun=gen),
					 ref(dat, 2))
	}
	# data that require lm()
	dat$X5 <- factor(rep(c('a', 'b', 'c'), 10))
	expect_equal(p_lm.R2(30, R2=.3, k=5, gen_fun=gen), ref(dat))
	dat$X5 <- dat$X4
	expect_equal(p_lm.R2(30, R2=.3, k=5, gen_fun=gen), ref(dat))

	# random model
	set.seed(2); p <- p_lm.R2(25, R2=.4, k=3, fixed=FALSE)
	set.seed(2); fit <- p_lm.R2(25, R2=.4, k=3, fixed=FALSE, return_analysis=TRUE)
	f <- summary(fit)$fstatistic
	expect_equal(p, unname(pf(f[1], f[2], f[3], lower.tail=FALSE)))

	# stored design follows n and k
	X1 <- gen_lm.R2(40, k=3, R2=.2)[,-1]
	X2 <- gen_lm.R2(40, k=4, R2=.2)[,-1]
	expect_equal(dim(X2), c(40, 4))
	expect_equal(gen_lm.R2(40, k=3, R2=.2)[,-1], X1)
})
