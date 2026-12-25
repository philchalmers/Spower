context('stan')

# Not in the built package (see .Rbuildignore) as rstanarm and bayestestR
# are not listed in Suggests

test_that('call_inputs with rstanarm', {

	skip_if_not_installed('bayestestR')
	skip_if_not_installed('rstanarm')

	rope.lm <- function(n, beta0, beta1, range, sigma=1, ...){
		# generate data
		x <- matrix(rep(0:1, each=n))
		y <- beta0 + beta1 * x + rnorm(nrow(x), sd=sigma)
		dat <- data.frame(y, x)

		# run model, but tell stan_glm() to use its indoor voice
		model <- quiet(rstanarm::stan_glm(y ~ x, data = dat))
		rope <- bayestestR::rope(model, ci=1, range=range, parameters="x")
		as.numeric(rope)
	}

	out <- rope.lm(n=50, beta0=2, beta1=1, sigma=1/2, range=c(.8, 1.2)) |>
		Spower(sig.level=.95, sig.direction='above', parallel=FALSE, replications=2)

	expect_all_true(colnames(out) ==
						c("n","beta0","beta1","sigma","sig.level","power",
						  "REPLICATIONS","SIM_TIME","SEED","COMPLETED"))
})
