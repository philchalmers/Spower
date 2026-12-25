# Vignettes that take too long are precompiled

library(knitr)
setwd('vignettes')

# the dates in the vignettes reflect when the stored results were computed
for(file in list.files(pattern='\\.Rmd$')){
	lines <- readLines(file, encoding='UTF-8')
	pick <- grep('^date: ', lines)[1L]
	lines[pick] <- sprintf('date: "%s"', format(Sys.Date(), '%B %d, %Y'))
	writeLines(lines, file, useBytes=TRUE)
}

Sys.setenv(SPOWER_EVAL = TRUE)
rmarkdown::render("SpowerIntro.Rmd")
rmarkdown::render("SpowerIntro_logicals.Rmd")
rmarkdown::render("Spower_TypeSM.Rmd")
rmarkdown::render("gpower_examples.Rmd")
SimDesign::SimClean("SpowerIntro.html", "SpowerIntro_logicals.html",
					"Spower_TypeSM.html", "gpower_examples.html")
