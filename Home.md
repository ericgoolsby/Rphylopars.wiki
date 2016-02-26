Rphylopars is an R package for conducting multivariate phylogenetic comparative analyses on datasets with missing observations and missing data. Rphylopars uses a fast linear-time algorithm and incorporate a variety of evolutionary models, including estimation of tree transformation parameters (Early-Burst, Ornstein-Uhlenbeck, lambda, kappa, delta) as well as the multivariate Ornstein-Uhlenbeck model.

## Getting Rphylopars
Rphylopars is [available on CRAN](https://cran.r-project.org/web/packages/Rphylopars/index.html) and is also under continuous development. To get the most recent version of Rphylopars, download from the "devel" branch on the Rphylopars GitHub:

`# install.packages("devtools") # (if you don't already have devtools installed)`<br>
`require(devtools)`<br>
`install_github("ericgoolsby/Rphylopars",ref = "devel",dependencies = TRUE)`

`# Un-comment and run the following if the above code doesn't work`<br>
`# library(RCurl)`<br>
`# library(httr)`<br>
`# set_config( config( ssl_verifypeer = 0L ) )`<br>
`# install_github("ericgoolsby/Rphylopars",ref = "devel",dependencies = TRUE)`
