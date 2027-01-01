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

test_that('wait.time', {
	skip_on_cran()
	time <- system.time(p_t.test(n=NA, d=.8) |>
		SpowerCurve(power=.8, interval=c(5, 100), wait.time=.15, verbose=FALSE,
					plotly=FALSE))[[3]]
	expect_gt(time, 8.5)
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

test_that('list and discrete inputs', {

	means <- list(c(0, 0, 2), c(0, 0, 0))
	batch <- p_anova.test(n=20, k=3) |>
		SpowerBatch(means=means, replications=50, verbose=FALSE)
	expect_length(batch, 2L)
	expect_gt(batch[[1]]$power, .9)
	expect_lt(batch[[2]]$power, .4)
	expect_equal(unname(as.data.frame(batch)$means), means)
	gg <- SpowerCurve(batch=batch, plotly=FALSE, verbose=FALSE)
	expect_equal(levels(gg$data$means), c('c(0, 0, 2)', 'c(0, 0, 0)'))

	# one connected line for a discrete x-axis
	gg2 <- p_t.test(n=20, d=.5) |>
		SpowerCurve(alternative=c('two.sided', 'greater'), replications=50,
					plotly=FALSE, verbose=FALSE)
	for(g in list(gg, gg2))
		expect_length(unique(ggplot2::ggplot_build(g)$data[[2]]$group), 1L)

	# solving with list inputs
	out <- p_anova.test(n=NA, k=3) |>
		SpowerBatch(means=means[1], power=.8, interval=c(3, 30), maxiter=20,
					verbose=FALSE) |> suppressWarnings()
	expect_s3_class(out[[1]], 'Spower')
})

test_that('SpowerCurve output', {

	build <- \(gg) ggplot2::ggplot_build(gg)
	set.seed(1)
	tab <- capture.output(suppressMessages(
		gg <- p_t.test() |>
			SpowerCurve(n=c(30, 60), d=c(.2, .5), target.power=.8, replications=20,
						plotly=FALSE, verbose=TRUE)))
	# one table rather than one block for each condition
	expect_false(any(grepl('Design conditions', tab)))
	expect_equal(sum(grepl('CI.low', tab)), 1L)
	expect_equal(gg$labels$y, 'Power')
	hline <- Filter(\(d) 'yintercept' %in% names(d), build(gg)$data)
	expect_equal(unique(hline[[1]]$yintercept), .8)

	# stored conditions can be reused without re-simulating
	last <- getLastSpower()
	expect_s3_class(last, 'SpowerBatch')
	gg2 <- SpowerCurve(batch=last, plotly=FALSE, verbose=FALSE)
	expect_equal(gg2$data$power, gg$data$power)
	expect_equal(gg2$data$CI.low, gg$data$CI.low)

	expect_error(SpowerCurve(p_t.test(d=.2), n=c(30, 60), target.power=80), 'between')
	expect_error(p_t.test(n=NA, d=.8) |>
		SpowerCurve(power=c(.4, .6), interval=c(5, 50), target.power=.8, maxiter=20,
					verbose=FALSE, plotly=FALSE), 'only applicable')

	# first output used, with its own interval
	p_two <- function(n, d) c(a=p_t.test(n=n, d=d), b=p_t.test(n=n, d=0))
	gg <- p_two(d=.8) |>
		SpowerCurve(n=c(30, 60), replications=50, plotly=FALSE, verbose=FALSE)
	expect_equal(gg$data$power, gg$data$power.a)
	expect_true(all(gg$data$CI.low <= gg$data$power & gg$data$power <= gg$data$CI.high))
	expect_no_error(build(gg))

	# more levels than the default palette
	expect_length(unique(Spower:::curve_colours(9)), 9L)
})
