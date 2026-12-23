# SimpleMating: R package for cross optimization based on relationship matrix <img align="right" width="300" height="250" src="https://github.com/marcopxt/Miscellaneous/blob/main/ppt.png"> 


## Paper

Title: SimpleMating: R-package for prediction and optimization of breeding crosses using genomic selection  
DOI: https://doi.org/10.1002/tpg2.20533

## Synopsis

SimpleMating provides an easy way to implement cross-prediction based on markers/pedigree and BLUP data and optimize Mating crosses based on a relationship matrix (A or G).

## Vignettes
A detailed example of the application of **SimpleMating** is given in this [[vignette]](https://htmlpreview.github.io/?https://github.com/Resende-Lab/SimpleMating/blob/main/doc/Vignette.html)

> **New in version 1.0.1: polyploids.** Usefulness of crosses for any even ploidy, step by step with 100 hexaploid (6x) parents simulated with AlphaSimR: how to build each input, phased and unphased parents (with linkage disequilibrium), and the correlation between loci within a cross. See the [[6x vignette]](https://htmlpreview.github.io/?https://github.com/HernandesPeres/SimpleMating/blob/main/doc/Polyploid.html) and [Module 3](#module-3-polyploids-and-orthogonal-variances-in-simplemating) below.


## Installation

SimpleMating will be at CRAN soon. However, you can download and use it from our Github repository.

Run it in R:

```{r}

library(devtools)
install_github('HernandesPeres/SimpleMating') # current version: 1.0.1 (December, 23rd, 2026)

# with the vignettes (the 6x vignette needs AlphaSimR)
# install_github('HernandesPeres/SimpleMating', build_vignettes = TRUE)
# vignette('Polyploid', package = 'SimpleMating')

```


## Dataset available

Two groups of datasets are available to implement the analyses as toy examples. We created a vignette with examples of how to use **SimpleMating**. The two groups of datasets are:

**lines_**: two traits were simulated from a homozygous population (only homozygous loci can be found). We have a genetic map, markers (coded 0,1,2), BLUP values, and markers additive effects for all candidates to be parents.   

**generic_**: two traits controlled by additive and dominant effects were simulated.  We have a genetic map, markers (coded 0,1,2), haplotypes (coded 0,1), BLUP values, markers effects (additive and dominance effects), and pedigree information for all candidates to be parents. 

## Citation
To cite this R package:  

```{r}

Peixoto, M. A., Amadeu, R.R., Bhering, L. L., Ferrão, L. F. V., Munoz, P. R., & Resende, M. F. R. (2024).
SimpleMating: R-package for prediction and optimization of breeding crosses using genomic selection.
The Plant Genome, e20533.https://doi.org/10.1002/tpg2.20533

```

***  

The **SimpleMating** R package relies on three modules. The first one is to create a criterion that represents the performance of each pair of parents in a given crossing plan. The second module of **SimpleMating** creates a mating plan based on the criterion and constrains the individuals' relationship based on a predetermined cut-off. The third module (new in version 1.0.1) extends the criteria of the first module to polyploids of any even ploidy. 

## Module 1: Criteria Estimation in `SimpleMating` 

The first module of the package is the generation of a criterion that represents the performance of the crosses in-between each individual who is a candidate to be a parent in the population. The functions here implemented allow the user to predict *mid parental value* (targeting only additive traits), *total genetic value* (targetting traits controlled by genes with additive and dominance inheritance), and *usefulness* (additive and/or dominance controlled traits). 
The *usefulness* concept has been shown to work pretty well in the definition of such an aspect, as proposed by Schnell and Utz (1976). Here, the implementation required the markers' effects, the markers' position in the genome (or a linkage disequilibrium matrix), and the dosage matrix for each one of the candidates to be parents.  
In the absence of markers, the *mean parental average* can be calculated and used as input in the second part of the implementation (see getMPV() function) and use the pedigree information to build a relationship matrix. In addition, the user may use the function getTGV() to get the total genetic value of the progeny. And the user can use the functions getUsefA(), getUsefAD(), getUsefA_mt(), and getUsefAD_mt() to estimate usefulness.

All options before stated (mean parental average, total genetic value, and usefulness) are the input for the second module of the package.


## Module 2: Optimization and Mating Allocation in `SimpleMating` 

The step after getting the performance of each cross is to use the second module of **SimpleMating** to create a mating plan based on mate allocation. The algorithm here developed maximizes the given criterion (mean parental average, total genetic value, or usefulness), and adds a cut-off in the inbreeding between individuals. This cut-off is based on the level of covariance between a pair of individuals, which can be derived from a relationship matrix based on markers (G) or pedigree (A). After the cut-off based on inbreeding, the mate allocation is done by restricting the number of crosses that each parent is part of (maximum and minimum number), and the total number of crosses.

A data frame with four columns is required for this module. It encompasses Parent 1, Parent 2, a target Criterion (Y), and a covariance between individuals (K). 

A detailed example of the application of **SimpleMating** is given in this [[vignette]](https://htmlpreview.github.io/?https://github.com/Resende-Lab/SimpleMating/blob/main/doc/Vignette.html)

## Module 3: Polyploids and orthogonal variances in `SimpleMating`

Version 1.0.1 extends the prediction of crosses to autopolyploids. `getTGV()`, `getUsefAD()` and `getUsefAD_mt()` now work for **any even ploidy** (2x, 4x, 6x, 8x, ...) through the argument `ploidy`, and the new function `getLocusCor()` gives the correlation between loci within a cross. Diploids are the same model with `ploidy = 2`, so the calls of the previous versions still work.

A step-by-step example with 100 hexaploid parents is given in the [[6x vignette]](https://htmlpreview.github.io/?https://github.com/HernandesPeres/SimpleMating/blob/main/doc/Polyploid.html).

### Model

The genetic value is $G = \sum_j a_j x_j + d_j x_j(m - x_j)$, where $x_j$ is the dosage (0 to $m$) of locus $j$ and $m$ is the ploidy. The model assumes random bivalent pairing, no double reduction and the Haldane map function.

- **Mean of the cross (exact):** with parent dosages $x_1$, $x_2$ and $X = x_1 + x_2$, $E[x] = X/2$ and $E[x(m-x)] = mX/2 - X^2/4 - [x_1(m-x_1) + x_2(m-x_2)]/(4(m-1))$. For diploids this is the usual Falconer formula.
- **Variance within the family (Orth):** following Bonk et al. (2016), generalised to any ploidy, the genetic variance of the family is split into two parts that are uncorrelated (orthogonal) within the family:

$$Var_A = (a + Kd)^\top (C_1 + C_2)(a + Kd), \qquad K = \mathrm{diag}(m - X)$$

$$Var_D = d^\top (4\,C_1 \circ C_2 + R_1 + R_2)\,d$$

$C_k$ is the covariance between loci of the dosages of the gametes of parent $k$ (from its haplotypes and the genetic map) and $R_k$ is the same for the dominance within the gamete. $Var_A + Var_D$ is the exact genetic variance of the family, and $Var_A$ is the variance of the regression of $G$ on the dosages within the family (the same definition of `varA` and `varD` in `AlphaSimR::genParam()`).
- **Usefulness:** $UC = Mean + i\,\sqrt{Var_A + Var_D}$.

The marker effects keep the coding of AlphaSimR and of the previous versions: additive covariate $(x - m/2)(2/m)$ and dominance covariate $x(m - x)(2/m)^2$. The effects of AlphaSimR (`SP$traits[[1]]@addEff`, `@domEff`) are used as they are.

### Phased and unphased parents

- `Method = "Phased"` (haplotypes): the variance is exact.
- `Method = "NonPhased"` (dosages): the variance of each locus is exact, but the covariance between loci depends on the unknown phase. It is approximated with the linkage disequilibrium (LD) of the population, $C_{ij} \approx r_{ij}\,\rho_{ij}\sqrt{C_{ii}C_{jj}}$. The new argument `ldMat` gives $\rho$: dosages of a reference population (recommended; the correlation is computed within each chromosome), `NULL` (default; computed from the individuals in `Markers`), a correlation matrix between markers, or `0` (no covariance between loci). Phased parents are always better.

### Input data

| Argument | What it must contain |
|---|---|
| `Markers` (`"Phased"`) | haplotypes coded 0/1, **`ploidy` rows per parent** named `<ID>_1`, ..., `<ID>_m` (e.g. `AlphaSimR::pullQtlHaplo()`) |
| `Markers` (`"NonPhased"`) | dosages from 0 to `ploidy`, one row per parent (e.g. `AlphaSimR::pullQtlGeno()`) |
| `Map.In` | chromosome, position **in cM** and marker id, one row per column of `Markers` |
| `addEff`, `domEff` | one effect per marker, in the order of the columns of `Markers` |
| `ploidy` | even number (2, 4, 6, ...) |
| `ldMat` | only for `"NonPhased"` (see above) |

`linkDes` is not an LD matrix: it replaces the genetic map with a matrix of recombination frequencies between markers.

### Example

```{r}

usef <- getUsefAD(MatePlan = plan, Markers = Haplo, addEff = addEff, domEff = domEff,
                  K = K, Map.In = Map.In, Method = "Phased", ploidy = 6)

# unphased parents, LD from a reference population
usefLD <- getUsefAD(MatePlan = plan, Markers = Dosage, addEff = addEff, domEff = domEff,
                    K = K, Map.In = Map.In, Method = "NonPhased", ploidy = 6,
                    ldMat = DosageRef)

# correlation between loci within a cross (heatmaps with plot = TRUE)
lc <- getLocusCor(Parent1 = "P1", Parent2 = "P2", Markers = Haplo, Map.In = Map.In,
                  ploidy = 6, plot = TRUE)

```

### New function: `getLocusCor()`

Covariance or correlation between the additive ($x$) and dominance ($x(m-x)$) covariates of the loci in the progeny of one cross, computed from the haplotypes of the parents, for any ploidy. It returns the joint matrix of Bonk et al. (2016) and the orthogonal matrix used for $Var_A$ and $Var_D$ (same loci in both blocks; loci whose dominance deviation does not segregate in the cross, e.g. simplex x nulliplex, have zero variance). With `plot = TRUE` it draws both matrices as heatmaps, titled with the cross (names of the parents).

### Speed

The variances are computed in C++ (`src/usefPoly.cpp`). With a genetic map the cost is linear in the number of markers per cross (recursion along the map), and only the loci that segregate in the cross are used. Diploid example data (4,950 crosses): `getUsefAD()` Phased 7.2 s to 0.6 s, NonPhased 9.0 s to 0.9 s, `getUsefAD_mt()` 9.6 s to 0.65 s. 200 parents, 10,000 markers and 19,900 crosses: about 13 s (4x) and 23 s (6x), phased.

### What changed from version 0.2.x

| Function | Change |
|---|---|
| `getUsefAD()`, `getUsefAD_mt()` | any even ploidy (`ploidy`); `Var_A` and `Var_D` are now the orthogonal parts above and add up to the variance of the family (before, `Var_D` was $d^\top(\Sigma \circ \Sigma)d$ and the covariance between additive and dominance was left out) |
| `getUsefAD()`, `getUsefAD_mt()` | bug fix: with more than one chromosome, the haplotypes of chromosome 1 were used for every chromosome |
| `getUsefAD()`, `getUsefAD_mt()` | `"NonPhased"`: exact variance per locus plus the LD approximation (new argument `ldMat`); before, `Var_D` was inflated |
| `getUsefAD_mt()` | `Scale = TRUE`: the weights are divided by the standard deviation of the cross means of each trait, so the mean and the variance of the index are in the same scale |
| `getTGV()` | exact mean for any even ploidy (same values for diploids); the old formula was wrong for polyploids (e.g. tetraploid duplex x duplex) |
| `getLocusCor()` | new |
| all | same arguments and output columns; `Mean` (and `Y` of `getTGV()` with one trait) is now a numeric vector |

### Validation

The results were checked against the exact enumeration of the gametes for 2x, 4x and 6x, the worked examples of Bonk et al. (2016), and families simulated with AlphaSimR (4x, 8 crosses with 6,000 progeny each; ratio simulated/predicted of 0.99 to 1.00 for the mean, $Var_A$ and $Var_D$). The tests are in `tests/testthat`.


***

If you have any questions about the analyses, please, contact me!  

Marco Antonio Peixoto  
Email: deamorimpeixotom@ufl.edu  
Page: https://marcopxt.github.io/  

For questions about the polyploid module (Module 3, version 1.0.1):  

HernandesPeres  
Email: hernandes.p.p@hotmail.com  
GitHub: https://github.com/HernandesPeres  


<br>



## Bibliography


- Akdemir & Sánchez (2016). Efficient breeding by genomic mating. Frontiers in Genetics. https://doi.org/10.3389/fgene.2016.00210  

- Allier et al. (2019). Usefulness criterion and post-selection parental contributions in multi-parental crosses: Application to polygenic trait introgression. G3: Genes, Genomes, Genetics. https://doi.org/10.1534/g3.119.400129  

- Bonk et al. (2016). Mendelian sampling covariability of marker effects and genetic values. Genetics Selection Evolution. https://gsejournal.biomedcentral.com/articles/10.1186/s12711-016-0214-0  

- Gaynor et al. (2021). AlphaSimR: an R package for breeding program simulations. G3: Genes, Genomes, Genetics. https://doi.org/10.1093/g3journal/jkaa017  

- Lehermeier (2017). Genetic gain increases by applying the usefulness criterion with improved variance prediction in the selection of crosses. Genetics. https://doi.org/10.1534/genetics.117.300403  

- Schnell & Utz (1976). F1 Leistung und Elternwahl in der Zuchtung von Selbstbefruchtern. Ber Arbeitstag Arbeitsgem Saatzuchtleiter. 

- Toro & Varona (2010). A note on mate allocation for dominance handling in genomic selection. Genetics Selection Evolution. https://doi.org/10.1186/1297-9686-42-33   

- Varona et al. (2018). Non-additive effects in genomic selection. Frontiers in Genetics. https://doi.org/10.3389/fgene.2018.00078  

- Wolfe et al. (2021). Genomic mating in outbred species: Predicting cross usefulness with additive and total genetic covariance matrices. Genetics. https://doi.org/10.1093/genetics/iyab122  

