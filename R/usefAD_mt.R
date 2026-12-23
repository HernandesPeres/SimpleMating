#########################################
#
# Package: SimpleMating
#
# File: getUsefAD_mt.R
# Contains: getUsefAD_mt
#
# Written by Marco Antonio Peixoto
#
# First version: Mar-2022
# Last update: Dec-2026 (any even ploidy; orthogonal within-family variances)
#
# License: GPL-3
#
##########################################
#'
#' Prediction of usefulness for a set of crosses (Multi additive/dominance traits)
#'
#' @description
#' Predicts usefulness component for a set of crosses for a selection index of
#' several traits controlled by additive and dominance effects, for diploids
#' and autopolyploids of any even ploidy. The cross mean is exact for any
#' ploidy and the progeny variance of the index follows Bonk et al. (2016),
#' generalised to any even ploidy, split in two orthogonal parts within the
#' family (see \code{\link{getUsefAD}} for details). The genetic map is used to
#' built a recombination map for the population (Haldane map function). Two methods are implemented, one that uses phased haplotypes and another that uses non phased genotypes (dosages).
#' Weights should be given.
#'
#' @details
#' The index effects are \eqn{a_I = A w} and \eqn{d_I = D w}, with \eqn{A} and
#' \eqn{D} the matrices of marker effects and \eqn{w} the weights. When
#' \code{Scale = TRUE}, the mean of each trait is standardized across the crosses
#' (as in \code{scale()}) and the weights are divided by the standard deviation
#' of the cross means of each trait, so that the mean (\code{Total.gv}) and the
#' variances of the index are in the same units.
#'
#' @param MatePlan data frame with the two columns indicating the crosses.
#' @param Markers matrix with markers information for all candidate parents. If \code{Method = "NonPhased"}, dosages coded from 0 to \code{ploidy} (0,1,2 for diploids), one row per individual. If \code{Method = "Phased"}, phased haplotypes coded as 0 and 1, with \code{ploidy} rows per individual named \code{<ID>_<homolog>} (e.g. \code{ID1_1}, \code{ID1_2}, ...). Missing values should be coded as NA (imputed by the marker mean).
#' @param addEff matrix with additive marker effects for each trait (mxn, where 'm' is the number of individuals and 'n' represents the number of traits).
#' @param domEff matrix with dominance markers effects for each trait (mxn, where 'm' is the number of individuals and 'n' represents the number of traits).
#' @param K relationship matrix.
#' @param Map.In data frame with the mapping information, i.e., Chromosome containing the locus, genetic map position, and unique identifier for locus.
#' @param linkDes matrix with the recombination frequencies between SNPs (size equal to the total number of SNPs), used as \eqn{r = 1 - 2\,linkDes}. This is optional, and it should be used only if the information on the genetic map is not available. In this case \code{Map.In} gives the chromosome and the SNP id.
#' @param propSel Value representing the proportion of the selected individuals.
#' @param Weights Row vector containing the weights for each trait
#' @param Scale boolean. Scale the trait or not. Default is TRUE.
#' @param Method Which method should be used to calculates the progeny variances. The implemented methods are Phased and NonPhased.
#' @param ploidy Data ploidy, an even number (2, 4, 6, ...). Default=2.
#' @param n_threads Indicates the number of threads internally used in rcpp. Default=1.
#' @param display_progress Display the progress bar (only for large mating plans). Default is TRUE.
#' @param ldMat Only for \code{Method = "NonPhased"}: linkage disequilibrium used to approximate the covariance between loci of unphased parents. \code{NULL} (default): correlation between the dosages of the individuals in \code{Markers}, within chromosome. A matrix of dosages (individuals in rows, the same markers and order as the columns of \code{Markers}) of a reference population: the correlation is computed from it, within chromosome (recommended; only the blocks of each chromosome are computed). A \code{p x p} correlation matrix between markers. \code{0}: no covariance between loci.
#' 
#' @return A list. The first element is a data frame with the index mean
#' (\code{Total.gv}), additive and dominance (orthogonal) variances of the index,
#' standard deviations, and usefulness for each cross presented in the
#' MatePlan. The second element is a data frame (Parent1, Parent2, Y =
#' usefulness, K) to be used in the optimization.
#'
#' @author Marco Antonio Peixoto, \email{marco.peixotom@@gmail.com}
#'
#' @examples
#' \dontrun{
#' # 1. Loading the dataset
#' data(generic_GenMap) # Genetic Map
#'
#' data(generic_MrkEffects) # Additive effects
#'
#' data(generic_Geno) # Markers
#'
#' data(generic_Phasedgeno) # Phased haplotypes
#'
#'
#' # 2. Parents
#' Parents <- rownames(generic_Geno)
#'
#' # 3.Creating the mating plan
#' plan <- planCross(TargetPop = Parents,
#'                   MateDesign = "half")
#'
#' # 4. Creating relationship matrix based on markers
#' relMat <- (generic_Geno %*% t(generic_Geno)) / ncol(generic_Geno)
#'
#' # 5.Calculating the usefulness using 'Phased' method
#' usefPhased <- getUsefAD_mt(MatePlan = plan,
#'                            Markers = generic_Phasedgeno,
#'                            addEff = generic_MrkEffects[, 1:2],
#'                            domEff = generic_MrkEffects[, 3:4],
#'                            Map.In = generic_GenMap,
#'                            K = relMat,
#'                            propSel = 0.05,
#'                            Weights = c(0.2, 0.3),
#'                            Method = "Phased")
#'
#' head(usefPhased[[1]] ,10)
#'
#' head(usefPhased[[2]] ,10)
#'
#' # 6.Calculating the usefulness using 'NonPhased' method
#' usefNonPhased <- getUsefAD_mt(MatePlan = plan,
#'                               Markers = generic_Geno,
#'                               addEff = generic_MrkEffects[, 1:2],
#'                               domEff = generic_MrkEffects[, 3:4],
#'                               Map.In = generic_GenMap,
#'                               K = relMat,
#'                               propSel = 0.05,
#'                               Weights = c(0.2, 0.3),
#'                               Method = "NonPhased")
#'
#'
#' head(usefNonPhased[[1]], 10)
#'
#' head(usefNonPhased[[2]], 10)
#' }
#'
#' @references \emph{Lehermeier, C., de los Campos, TeyssC(dre, S., & SchC6n, C. C. (2017). Genetic gain increases by applying the usefulness criterion with improved variance prediction in selection of crosses. Genetics, 207(4), 1651-1661.}
#' @references \emph{Bonk, S., Reichelt, M., Teuscher, F., Segelke, D., & Reinsch, N. (2016). Mendelian sampling covariability of marker effects and genetic values. Genetics Selection Evolution, 48(1), 1-11.}
#' @references \emph{Wolfe, M. D., Chan, A. W., Kulakow, P., Rabbi, I., & Jannink, J. L. (2021). Genomic mating in outbred species: predicting cross usefulness with additive and total genetic covariance matrices. Genetics, 219(3), iyab122.}
#' @references \emph{Peixoto, Amadeu, Bhering, Ferrao, Munoz, & Resende Jr. (2024). SimpleMating:  R-package for prediction and optimization of breeding crosses using genomic selection. The Plant Genome, e20533.https://doi.org/10.1002/tpg2.20533}
#'
#' @importFrom stats dnorm
#' @importFrom stats qnorm
#' @importFrom stats na.omit
#' @importFrom stats dist
#' @importFrom stats setNames
#' @importFrom utils setTxtProgressBar txtProgressBar
#'
#' @export


getUsefAD_mt <- function(MatePlan, Markers, addEff, domEff, K, Map.In, linkDes=NULL, propSel = 0.05, Weights = NULL, Scale = TRUE, Method = "Phased", ploidy = 2, n_threads = 1, display_progress = TRUE, ldMat = NULL) {
  
  if (!("data.frame" %in% class(MatePlan))) {
    stop("Argument 'MatePlan' is not a data frame.\n")
  }
  
  if (!is.matrix(Markers)) {
    stop("Markers is not a matrix.\n")
  }
  
  if (!is.numeric(propSel) || propSel <= 0 || propSel >= 1) {
    stop("Argument 'propSel' must be a numeric value within the range (0, 1).\n")
  }
  
  if(is.null(linkDes) & is.null(Map.In)){
    stop("You should give at least one of them, linkage desiquilibrium matrix or the map information. \n")
  }
  
  EffA <- as.matrix(addEff)
  EffD <- as.matrix(domEff)
  storage.mode(EffA) <- storage.mode(EffD) <- "double"
  
  if (is.null(Weights) || ncol(EffA) != length(Weights) || ncol(EffD) != length(Weights)) {
    stop("Number of columns in addEff must match length of Weights.\n")
  }
  if (nrow(EffA) != ncol(Markers) || nrow(EffD) != ncol(Markers)) {
    stop("'addEff' and 'domEff' must have one row per marker (column of 'Markers').\n")
  }
  Weights <- as.numeric(Weights)
  
  MatePlan <- data.frame(Parent1 = as.character(MatePlan[, 1]),
                         Parent2 = as.character(MatePlan[, 2]),
                         stringsAsFactors = FALSE)
  MatePlan$Cross.ID <- paste0(MatePlan$Parent1, "_", MatePlan$Parent2)
  
  # Markers, parents, map and linkage
  st <- .orthSetup(MatePlan, Markers, Map.In, linkDes, Method, ploidy, ldMat)
  
  # Exact mean of each trait (any ploidy)
  Mean.tgv <- .orthMean(st$Dos, EffA, EffD, st$P1, st$P2, st$m)
  
  # Scale if requested (same units for the mean and the variance of the index)
  if (Scale) {
    sdT <- apply(Mean.tgv, 2, stats::sd)
    sdT[is.na(sdT) | sdT < .Machine$double.eps] <- 1
    wEff <- Weights / sdT
    Mean.idx <- sweep(Mean.tgv, 2, colMeans(Mean.tgv), "-") %*% wEff
  } else {
    wEff <- Weights
    Mean.idx <- Mean.tgv %*% wEff
  }
  MatePlan$Total.gv <- as.vector(round(Mean.idx, digits = 5))
  
  # Orthogonal within-family variances of the index
  vv <- .orthVar(st$G, st$m, st$phased, st$P1, st$P2, st$prep,
                 EffA %*% wEff, EffD %*% wEff,
                 rDense = st$rDense, n_threads = n_threads,
                 display_progress = display_progress)
  MatePlan$Var_A <- round(vv$Var_A, 5)
  MatePlan$sdA <- round(sqrt(vv$Var_A), 5)
  MatePlan$Var_D <- round(vv$Var_D, 5)
  MatePlan$sdD <- round(sqrt(vv$Var_D), 5)
  
  # Usefulness
  selin <- dnorm(qnorm(1 - propSel)) / propSel
  MatePlan$Usefulness <- round(MatePlan$Total.gv + selin * sqrt(vv$Var_A + vv$Var_D), 5)
  MatePlan <- MatePlan[, c("Cross.ID", "Parent1", "Parent2", "Total.gv", "Var_A",
                           "sdA", "Var_D", "sdD", "Usefulness")]
  
  # Organizing the outputs to return
  .usefOutput(MatePlan, K)
}
