Rphylopars is [available on CRAN](https://cran.r-project.org/web/packages/Rphylopars/index.html) and is also under continuous development. To get the most recent version of Rphylopars, download from the Rphylopars GitHub.
First, install the `devtools` package if don't have it already:

`install.packages("devtools")`

then install Rphylopars from GitHub:
```
require(devtools)
install_github("ericgoolsby/Rphylopars",dependencies = TRUE)
```

if the above code doesn't work, run the following:
```
library(RCurl)
library(httr)
set_config( config( ssl_verifypeer = 0L ) )
install_github("ericgoolsby/Rphylopars",dependencies = TRUE)
```