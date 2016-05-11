### Multivariate Brownian motion with missing data (no within-species variation)
First we demonstrate fitting a simple Brownian motion model on a dataset with 20 species and 3 traits, simulated with the `simtraits` function. We simulate trait evolution with covariance stored in the variable `trait_cov` and phylogenetic tree stored in the variable `tree`. We also simulate randomly missing data by removing 10 values at random by setting `nmissing = 10`.
```{r}
set.seed(21) # Set the seed for reproducible results
trait_cov <- matrix(c(4,2,2.2,2,3,1.5,2.2,1.5,2.5),nrow = 3,ncol = 3)
trait_cov # Phylogenetic trait covariance
tree <- pbtree(n = 20)
sim_data <- simtraits(v = trait_cov,tree = tree,nmissing = 10)
```
The function `simtraits` returns a list with 4 elements: `trait_data` (a data frame with species names in the first column, and trait values in the remaining columns), `tree` (the phylogenetic tree), `sim_tree` (the phylogenetic tree transformed according to the evolutionary model on which simulations were performed; if `model="BM"`, `sim_tree` and `tree` are identical), and `original_X` (the original species trait values, prior to removing any observations).
```{r}
sim_data$trait_data # Note that 10 observations are missing completely at random
```
The `simtraits` function automatically generates a pure-birth phylogeny with `ntaxa` species (via the `pbtree` function in `phytools`) if the  `tree` argument is left empty. Likewise, `simtraits` also automatically simulates Brownian motion evolution under random covariance among `ntaxa` traits if the argument `v` is left empty.

Finally, fit the multivariate Brownian motion model using the `phylopars` function:
```{r}
p_BM <- phylopars(trait_data = sim_data$trait_data,tree = sim_data$tree)
p_BM # Estimated trait covariance
trait_cov # Simulated trait covariance
```
We can see that the trait covariance estimated by `phylopars` is reasonably close to our simulation parameters (`trait_cov`).

### Missing data imputation, ancestral state reconstruction, and 95% confidence intervals
The `phylopars` function automatically reconstructs the ancestral states, imputes missing data, and computes species means according to the evolutionary model (Bruggeman et al. 2009). Reconstruction and imputation variances are also provided, the square root of which can be used to compute 95% confidence intervals for the estimates, as is illustrated below for the above dataset.
```{r,R.options=list(max.print=20)}
sim_data$trait_data[,2:4] # Original data with missing values
p_BM$anc_recon[1:20,] # Data with imputed species means
p_BM$anc_var[1:20,] # Variances for each estimate
p_BM$anc_recon[1:20,] - sqrt(p_BM$anc_var[1:20,])*1.96 # Lower 95% CI
p_BM$anc_recon[1:20,] + sqrt(p_BM$anc_var[1:20,])*1.96 # Upper 95% CI
```
Row names of the first `1:nspecies` rows correspond to species names, and the remaining row names correspond to node numbers on a postorder reordering of the tree (`reorder(tree,"postorder")`).
```{r,R.options=list(max.print=20)}
plot.phylo(reorder(tree,"postorder"))
nodelabels()
p_BM$anc_recon[21:39,] # Reconstructed ancestral states for each trait
p_BM$anc_var[21:39,] # Variances for each estimate
p_BM$anc_recon[21:39,] - sqrt(p_BM$anc_var[21:39,])*1.96 # Lower 95% CI
p_BM$anc_recon[21:39,] + sqrt(p_BM$anc_var[21:39,])*1.96 # Upper 95% CI

```

### Phylogenetic signal (Pagel's lambda)
We may test for phylogenetic signal in the data by finding the tree transformation parameter `lambda` that maximizes the likelihood of the comparative model (Pagel 1997,1999; Revell 2010). To estimate Pagel's lambda, simply include the argument `model="BM"`:
```{r}
p_lambda <- phylopars(trait_data = sim_data$trait_data,
            tree = sim_data$tree,model = "lambda")
p_lambda # Estimated trait covariance and Pagel's lambda
```
Now we fit a model assuming a star phylogeny, which is the null hypothesis when testing for significant phylogenetic signal under Pagel's lambda (i.e., `lambda=0`).
```{r}
p_star <- phylopars(trait_data = sim_data$trait_data,tree = sim_data$tree,model = "star")
p_star # Estimated trait covariance, fixed Pagel's lambda = 0
```
Now we use the likelihood ratio to test for phylogenetic signal:
```{r}
chi_square <- as.double(2*(logLik(p_lambda) - # 2*(logLik_alt - logLik_null)
              logLik(p_star))) 
degrees_freedom <- p_lambda$npars - p_star$npars # df = difference in # model parameters
pchisq(q = chi_square,df = degrees_freedom,lower.tail = FALSE) # p-value
```
The test is significant (`p<0.05`), suggesting significant phylogenetic signal in the phylogenetic residuals (Revell 2010). NOTE: this method jointly fits a single `lambda` parameter for all traits (and their covariances), as opposed to fitting a different `lambda` for each trait (Freckleton 2012). When applied to a single trait, this method is identical to the `phylosig` function in `phytools`, except that 1) `phytools` fits models by maximum likelihood whereas `Rphylopars` uses restricted maximum likelihood (which can be overridden by setting `REML=FALSE` in the `phylopars` function), and 2) `lambda` is constrained between 0 and 1 in `Rphylopars` whereas `phytools` does not set the upper limit of Pagel's lambda to 1.

### Alternative evolutionary models: Ornstein-Uhlenbeck, Early-Burst
Next we fit two alternative (non-Brownian) evolutionary models: Ornstein-Uhlenbeck (Hansen 1997) and Early-Burst (Harmon et al. 2010). As with Pagel's lambda, we fit a single tree transformation parameter jointly to all traits, rather than fitting trait-specific parameters.
This means that the same alpha (for OU) or rate (for EB) is shared across all traits.
For the OU model, this is like a multivariate OU where the alpha matrix is diagonal and with
identical values across the diagonal.
```{r}
p_OU <- phylopars(trait_data = sim_data$trait_data,tree = sim_data$tree,model = "OU")
p_OU # Estimated trait covariance, OU alpha, and stationary covariance
```
The phylogenetic trait variance-covariance is the $\boldsymbol{\Sigma}$ matrix of the OU process, and
the stationary covariance is that same matrix divided by `2*alpha`.
```{r}
p_EB <- phylopars(trait_data = sim_data$trait_data,tree = sim_data$tree,model = "EB")
p_EB # Estimated trait covariance and EB rate parameter
```
Now we may perform model selection via information-based metrics such as AIC and BIC.
```{r}
AIC(p_BM)
AIC(p_OU)
AIC(p_EB)

BIC(p_BM)
BIC(p_OU)
BIC(p_EB)
```
Because a lower score indicates a better fit, Brownian motion is the best-supported model by both AIC and BIC.

Now we simulate a new dataset under an OU model and perform model selection among BM, EB, and OU models.
```{r}
set.seed(2) # Set the seed for reproducible results
trait_cov <- matrix(c(4,2,2.2,2,3,1.5,2.2,1.5,2.5),nrow = 3,ncol = 3)
tree <- pbtree(n = 30)
sim_data_OU <- simtraits(v = trait_cov,tree = tree,
            nmissing=10,model = "OU",parameters = list(alpha = 1.5))

p_BM <- phylopars(trait_data = sim_data_OU$trait_data,tree = sim_data_OU$tree,model = "BM")
p_EB <- phylopars(trait_data = sim_data_OU$trait_data,tree = sim_data_OU$tree,model = "EB")
p_OU <- phylopars(trait_data = sim_data_OU$trait_data,tree = sim_data_OU$tree,model = "OU")

BIC(p_BM)
BIC(p_OU)
BIC(p_EB)
```
Here, the OU model has a lower score, so OU is selected as the best-supported evolutionary model.

# Multivariate Ornstein-Uhlenbeck
We may also fit the multivariate Ornstein-Uhlenbeck model (`model="mvOU"`), which fits an alpha matrix (i.e., the adaptation rate parameter) to the data.
(In the previous section, this matrix was constrained to be proportional to the identity matrix.)
The alpha matrix can be a full matrix, in which case it influences both phylogenetic
correlation between species and correlated evolution between traits.
Alternatively, the alpha matrix can be assumed to be diagonal (by setting `full_alpha=FALSE` with `model="mvOU"`),
which represents adaptation acting on individual traits only, and in which case alpha influences
phylogenetic correlation between species but not correlations between traits.

```{r}
p_mvOU <- phylopars(trait_data = sim_data_OU$trait_data,tree = sim_data_OU$tree,model = "mvOU")
p_mvOU # Multivariate OU model (with alpha as full matrix)

p_mvOU_diag <- phylopars(trait_data = sim_data_OU$trait_data,tree = sim_data_OU$tree,
               model = "mvOU",full_alpha = FALSE)
p_mvOU_diag # Multivariate OU model (with diagonal alpha)
```
Here, the stationary covariance matrix is a multivariate generalization of $\boldsymbol{\Sigma}$ divided by `2*alpha` (see Supplement 1 of Clavel et. al 2015).

Again, we may perform model selection using AIC or BIC.
```{r}
BIC(p_BM)
BIC(p_OU)
BIC(p_EB)
BIC(p_mvOU)
BIC(p_mvOU_diag)
```
Consistent with simulated conditions, the jointly fit OU model `p_OU` is best-supported
(with a shared alpha scalar for all traits, that is, a diagonal alpha matrix where all diagonal
entries are equal).

To simulate evolution under a multivariate Ornstein-Uhlenbeck model, refer to the `mvSIM` function in the `mvMORPH` package.
