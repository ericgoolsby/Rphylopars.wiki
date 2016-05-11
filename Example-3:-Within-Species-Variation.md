Like the models described in Felsenstein (2008) and Bruggeman et al. (2009), `Rphylopars` can directly incorporate raw individual-level data (multiple within-species observations). To demonstrate this feature, we simulate a 10-species dataset with 3 traits and multiple observations per species, with 50 data points missing completely at random. In this example, each species has 3 intraspecific observations, but note that there is no requirement for the number of within-species observations to be identical across species (i.e., any species may have 0, 1, or more observations).
```{r}
set.seed(1) # Set the seed for reproducible results
trait_cov <- matrix(c(4,2,2.2,2,3,1.5,2.2,1.5,2.5),nrow = 3,ncol = 3)
trait_cov # Phylogenetic trait covariance
within_species_cov <- diag(c(2,6,4))
within_species_cov # Simulated within-species covariance
tree <- pbtree(n = 100)
sim_data_intra <- simtraits(v = trait_cov,intraspecific = within_species_cov,tree = tree,
            nreps = 3,nmissing = 50)
```
Note that the simulated within-species (phenotypic) covariance matrix is a diagonal matrix, so that within-species observations are uncorrelated. We may fit a model assuming no within-species correlation by setting `pheno_correlated=FALSE` (by default, `pheno_correlated=TRUE`). `Rphylopars` automatically detects multiple within-species observations and estimates within-species covariance (`pheno_correlated=TRUE`). Here again, AIC or BIC can be used to pick the best-supported model (correlated or uncorrelated within-species observations).
```{r}
p_BM_uncorrelated_pheno <- phylopars(trait_data = sim_data_intra$trait_data,
                           tree = sim_data_intra$tree,pheno_correlated = FALSE)
p_BM_correlated_pheno <- phylopars(trait_data = sim_data_intra$trait_data,
                           tree = sim_data_intra$tree,pheno_correlated = TRUE)

BIC(p_BM_correlated_pheno)
BIC(p_BM_uncorrelated_pheno)

p_BM_uncorrelated_pheno # best supported model by BIC
```
Next, we simulate a dataset under the same conditions as above, but with correlated within-species (phenotypic) observations.
That is, the simulated within-species (phenotypic) covariance matrix is a full (non-diagonal) matrix.
```{r}
set.seed(1) # Set the seed for reproducible results
trait_cov <- matrix(c(4,2,2.2,2,3,1.5,2.2,1.5,2.5),nrow = 3,ncol = 3)
trait_cov # Phylogenetic trait covariance
within_species_cov <- matrix(c(2,1.5,1.8,1.5,6,3.5,1.8,3.5,4),nrow = 3,ncol = 3)
within_species_cov # Simulated within-species covariance
tree <- pbtree(n = 100)
sim_data_intra <- simtraits(v = trait_cov,intraspecific = within_species_cov,tree = tree,
            nreps = 3,nmissing = 50)

p_BM_uncorrelated_pheno <- phylopars(trait_data = sim_data_intra$trait_data,
                           tree = sim_data_intra$tree,pheno_correlated = FALSE)
p_BM_correlated_pheno <- phylopars(trait_data = sim_data_intra$trait_data,
                           tree = sim_data_intra$tree,pheno_correlated = TRUE)

BIC(p_BM_correlated_pheno)
BIC(p_BM_uncorrelated_pheno)

p_BM_correlated_pheno  # best supported model by BIC
```

Models with within-species variation can also incorporate alternative evolutionary models by setting `model` to the desired evolutionary model (e.g., `"OU"`, `"EB"`, `"mvOU"`).

### References
Bruggeman, J., Heringa, J. & Brandt, B.W. (2009) Phylopars: estimation of missing parameter
values using phylogeny. Nucleic acids research, 37, W179-W184.

Clavel, J., Escarguel, G. & Merceron, G. (2015) mvmorph: an r package for fitting multivariate
261 evolutionary models to morphometric data. Methods in Ecology and Evolution, 6, 131-1319.

Felsenstein, J. (2008) Comparative methods with sampling error and withinspecies variation: Contrasts revisited and revised. The American Naturalist, 171, 713-725.

Freckleton, R.P. (2012) Fast likelihood calculations for comparative analyses. Methods in Ecology
and Evolution, 3, 940-947.

Hansen, T.F. (1997) Stabilizing selection and the comparative analysis of adaptation. Evolution, 51, 1341-1351.

Harmon, L.J., Losos, J.B., Jonathan Davies, T., Gillespie, R.G., Gittleman, J.L., Bryan Jennings, W., 276
Kozak, K.H., McPeek, M.A., Moreno-Roark, F., Near, T.J., Purvis, A., Ricklefs, R.E., Schluter, D.,
Schulte II, J.A., Seehausen, O., Sidlauskas, B.L., Torres-Carvajal, O., Weir, J.T. & Mooers, A. (2010) Early bursts of body size and shape evolution are rare in comparative data. Evolution, 64, 2385-2396.

Pagel, M. (1997) Inferring evolutionary processes from phylogenies. Zoologica Scripta, 26, 331-348.

Pagel, M. (1999) Inferring the historical patterns of biological evolution. Nature, 401, 877-884.

Revell, L.J. (2010) Phylogenetic signal and linear regression on species data. Methods in Ecology and Evolution, 1, 319-329.