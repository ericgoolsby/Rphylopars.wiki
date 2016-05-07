### Simulate data
Start by simulating data for 2 traits on a phylogenetic tree with 10 species, and 3 intraspecific observations for each species-trait combination, but with 10 individual data points randomly missing.
First, set the seed for reproducible results:

`set.seed(1)`

The following simulates a tree with 10 species (according to a pure-birth process),
2 traits and 2 individuals per species. 10 values are then masked as missing.
```
sim_data <- simtraits(ntaxa=10, ntraits=2, nreps=3, nmissing=10)
sim_data$trait_data
plot(sim_data$tree)
```

### Fit evolutionary models
Fit a Brownian motion model of evolution that incorporates intraspecific (or "phenotypic") variation, and assuming within-species observations are uncorrelated.

`PPE_pheno_uncorr <- phylopars(trait_data = sim_data$trait_data,tree = sim_data$tree,model = "BM",pheno_correlated = FALSE)`

Now, fit the same model, except this time assume that within-species observations are correlated.

`PPE_pheno_corr <- phylopars(trait_data = sim_data$trait_data,tree = sim_data$tree,model = "BM",pheno_correlated = TRUE)`

**NOTE:** If your data consists of species means rather than intraspecific observations, or if you wish to run analyses _without_ incorporating intraspecific variation, set `pheno_error=FALSE` and `pheno_correlated=FALSE` (which is done automatically if the number of intraspecific observations is less than or equal to 1 for all species).

### Model selection
Compare the log-likelihood, AIC, or BIC of the two models:

`logLik(PPE_pheno_uncorr)`<br>
`logLik(PPE_pheno_corr)`

`AIC(PPE_pheno_uncorr)`<br>
`AIC(PPE_pheno_corr)`

`BIC(PPE_pheno_uncorr)`<br>
`BIC(PPE_pheno_corr)`

The uncorrelated model appears to explain the data better without overfitting, so we proceed with `PPE_pheno_uncorr`.

### 

### Ancestral state reconstruction and missing data imputation
Using the uncorrelated model, examine the results of ancestral state reconstruction (number correspond to node numbers on the phylogenetic tree in "postorder")

`PPE_pheno_uncorr$anc_recon`<br>
`plot(PPE_pheno_uncorr$tree)`<br>
`nodelabels()`