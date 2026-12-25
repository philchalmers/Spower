context('SpowerCurve')

expect_class <- function(x, class) expect_true(inherits(x, class))

test_that('SpowerCurve', {

	skip_on_cran()

    library(Spower)

	p_t.test(n=NA, d=.2) |>
		SpowerCurve(n=c(30, 90, 270), verbose=FALSE, replications=10, plotly = FALSE) -> out
	expect_class(out, 'gg')

	p_t.test(d=.2) |>
		SpowerCurve(n=c(30, 90, 270), verbose=FALSE, replications=10, plotly = FALSE) -> out
	expect_class(out, 'gg')

	p_t.test(n=NA, d=0.2) |>
	   SpowerCurve(power=c(.2, .4), interval=c(10, 1000), verbose=F, plotly = FALSE) -> out
	expect_class(out, 'gg')

	p_t.test() |>
		SpowerCurve(n=c(30, 90, 270, 550),
				   d=c(.2, .5, .8), replications=10, verbose=F, plotly = FALSE) -> out
	expect_class(out, 'gg')

	p_t.test(n=NA) |>
		SpowerCurve(d=c(.2, .5, .8), power=.80, interval=c(10, 1000), verbose=F, plotly = FALSE) -> out
	expect_class(out, 'gg')

	# constant power, two varying inputs: second uses colour, fixed var.equal is ignored
	p_t.test(n=NA, var.equal=TRUE) |>
		SpowerCurve(d=c(.5, .8), alternative=c('two.sided', 'greater'),
					power=.80, interval=c(10, 500), replications=300,
					verbose=FALSE, plotly=FALSE) -> out
	expect_class(out, 'gg')
	expect_equal(ggplot2::as_label(out$mapping$x), 'd')
	expect_equal(ggplot2::as_label(out$mapping$y), 'n')
	expect_true(is.factor(out$data$alternative))
	expect_equal(nrow(out$data), 4L)

	# p_t.test(n=250) |>
	# 	SpowerCurve(d=c(.2, .5, .6), power=.80, sig.level=NA, verbose=F) -> out
	# expect_class(out, 'gg')

	# vector sig.level is plotted by group
	gg <- SpowerCurve(p_t.test(n=NA, d=.5), n=c(20, 50), sig.level=c(.01, .05),
					  replications=10, verbose=FALSE, plotly=FALSE)
	expect_true(is.factor(gg$data$sig.level))

	# multi-output (only first used)
	p_my_t.test <- function(n, d){
		g1 <- rnorm(n)
		g2 <- rnorm(n, mean=d)
		p1 <- t.test(g1, g2, var.equal=FALSE)$p.value
		p2 <- t.test(g1, g2, var.equal=TRUE)$p.value
		c(welch=p1, ind=p2)
	}

	p_my_t.test(n=100, d=.2) |>
		SpowerCurve(n=c(30, 90, 270), verbose=FALSE, replications=10, plotly=FALSE) -> out
	expect_class(out, 'gg')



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

	p_my_t.test <- function(n, d, var.equal=FALSE, n2_n1=1, df=10, ...){
		dat <- mygen_fun(n=n, n2_n1=n2_n1, d=d, df=df, ...)
		obj <- t.test(DV ~ group, dat, var.equal=var.equal)
		obj2 <- t.test(DV ~ group, dat, var.equal=TRUE)
		c(obj$p.value, obj2$p.value) # only first used
	}

	# Solve N to get .80 power (a priori power analysis), using defaults
	gg <- p_my_t.test(d = .5) |>
		SpowerCurve(n=c(30, 60, 90), verbose=F, replications=10, plotly=F)
	expect_is(gg, 'gg')

	gg <- p_my_t.test(d = .5) |>
		SpowerCurve(n=c(30, 60, 90), verbose=F, replications=50, plotly=F,
				   parallel=TRUE, ncores=2)
	expect_is(gg, 'gg')


})

test_that('inputs evaluated in calling frame', {

	f <- function(){
		N <- 25
		dd <- c(.2, .5)
		out1 <- Spower(p_t.test(n=N*2, d=.5), replications=10, verbose=FALSE)
		out2 <- SpowerBatch(p_t.test(n=N), d=dd, replications=10, verbose=FALSE)
		out3 <- SpowerCurve(p_t.test(n=N), d=dd, replications=10, verbose=FALSE,
							plotly=FALSE)
		list(out1, out2, out3)
	}
	out <- f()
	expect_equal(attr(out[[1]], 'Spower_extra')$conditions$n, 50)
	expect_equal(as.data.frame(out[[2]])$d, c(.2, .5))
	expect_is(out[[3]], 'gg')

})
