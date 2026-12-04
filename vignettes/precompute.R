# Precomputes the case-study vignette (bootstrap and backtest take minutes,
# too long for CRAN's vignette builds). Run from the package directory,
# after installing the development version (parallel workers load the
# installed package):
#
#   R CMD INSTALL .
#   Rscript vignettes/precompute.R
#
# It knits case-study.Rmd.orig into case-study.Rmd (plain markdown with the
# results and PNG figures), which CRAN then builds without running code.

old <- setwd("vignettes")
on.exit(setwd(old))
knitr::knit("case-study.Rmd.orig", output = "case-study.Rmd")
