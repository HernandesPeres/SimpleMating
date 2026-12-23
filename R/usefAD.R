#########################################
#
# Package: SimpleMating
#
# File: getUsefAD.R
# Contains: getUsefAD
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
#'  Prediction of usefulness for a set of crosses (Single additive/dominance trait)
#'
#' @description
#' Predicts usefulness component for a set of crosses for one trait controlled
#' by additive and dominance effects, for diploids and autopolyploids of any
#' even ploidy. The cross mean is exact for any ploidy and the progeny variance
#' follows Bonk et al. (2016), generalised to any even ploidy, and split in two
#' orthogonal parts within the family: \code{Var_A}, the variance of the
#' within-family regression of the genetic value on the progeny dosages, and
#' \code{Var_D}, the variance of the dominance deviations. The genetic map is used to
#' built a recombination map for the population (Haldane map function). Two methods are implemented, one that uses phased haplotypes and another that uses non phased genotypes (dosages).
#'
#' @details
#' Model: \eqn{G = \sum_j a_j x_j + d_j w_j}, with \eqn{x_j} the dosage
#' (0 to \eqn{m}, the ploidy) and \eqn{w_j = x_j (m - x_j)}. Effects are given
#' in the scaled coding of AlphaSimR and previous versions of SimpleMating:
#' additive covariate \eqn{(x - m/2)(2/m)} and dominance covariate
#' \eqn{x(m - x)(2/m)^2} (for diploids, -1/0/1 and 0/1/0). Assumptions:
#' random bivalent pairing, no double reduction, no crossover interference.
#'
#' Within a cross, with \eqn{X} the sum of the parental dosages,
#' \eqn{K = m - X}, \eqn{C_k} the gamete covariance matrix of parent \eqn{k}
#' and \eqn{R_k} the within-gamete dominance covariance (zero for diploids):
#' \deqn{Var_A = (a + Kd)' (C_1 + C_2) (a + Kd)}
#' \deqn{Var_D = d' (4 C_1 \circ C_2 + R_1 + R_2) d}
#' Both parts are uncorrelated within the family and \eqn{Var_A + Var_D} is the
#' exact family variance. With \code{Method = "Phased"} and a genetic map the
#' computation is linear in the number of markers per cross.
#'
#' With \code{Method = "NonPhased"} the linkage phase of the parents is
#' unknown. The diagonal of the gamete covariances is exact; the covariance
#' between loci \eqn{i} and \eqn{j} is approximated by
#' \eqn{r_{ij} \rho_{ij} \sqrt{C_{ii} C_{jj}}} (and
#' \eqn{(r_{ij} \rho_{ij})^2 \sqrt{R_{ii} R_{jj}}} for dominance), where
#' \eqn{\rho} is the population correlation between dosages (see \code{ldMat}).
#' This is an approximation: phased parents give the exact variance.
#' Note that \code{linkDes} is not a linkage disequilibrium matrix: it replaces
#' the genetic map (recombination frequencies); linkage disequilibrium enters
#' only through \code{ldMat}.
#'
#' @param MatePlan data frame with the two columns indicating the crosses.
#' @param Markers matrix with markers information for all candidate parents. If \code{Method = "NonPhased"}, dosages coded from 0 to \code{ploidy} (0,1,2 for diploids), one row per individual. If \code{Method = "Phased"}, phased haplotypes coded as 0 and 1, with \code{ploidy} rows per individual named \code{<ID>_<homolog>} (e.g. \code{ID1_1}, \code{ID1_2}, ...). Missing values should be coded as NA (imputed by the marker mean).
#' @param addEff column vector with additive marker effects for the trait.
#' @param domEff column vector with dominance markers effects for the trait.
#' @param K relationship matrix.
#' @param Map.In data frame with the mapping information, i.e., Chromosome containing the locus, genetic map position (cM), and unique identifier for locus. One row per marker (column of \code{Markers}).
#' @param linkDes matrix with the recombination frequencies between SNPs (size equal to the total number of SNPs), used as \eqn{r = 1 - 2\,linkDes}. This is optional, and it should be used only if the information on the genetic map is not available. In this case \code{Map.In} gives the chromosome and the SNP id.
#' @param propSel Value representing the proportion of the selected individuals. Default is 0.05.
#' @param Method Which method should be used to calculates the progeny variances. The implemented methods are Phased and NonPhased.
#' @param ploidy Data ploidy, an even number (2, 4, 6, ...). Default=2.
#' @param n_threads Indicates the number of threads internally used in rcpp. Default=1.
#' @param display_progress Display the progress bar (only for large mating plans). Default is TRUE.
#' @param ldMat Only for \code{Method = "NonPhased"}: linkage disequilibrium used to approximate the covariance between loci of unphased parents. \code{NULL} (default): correlation between the dosages of the individuals in \code{Markers}, within chromosome. A matrix of dosages (individuals in rows, the same markers and order as the columns of \code{Markers}) of a reference population: the correlation is computed from it, within chromosome (recommended; only the blocks of each chromosome are computed). A \code{p x p} correlation matrix between markers. \code{0}: no covariance between loci.
#'
#' @return A list. The first element is a data frame with means, additive and
#' dominance (orthogonal) variances, standard deviations, and usefulness for
#' each cross presented in the MatePlan. The second element is a data frame
#' (Parent1, Parent2, Y = usefulness, K) to be used in the optimization.
#'
#' @author Marco Antonio Peixoto, \email{marco.peixotom@@gmail.com}
#'
#' @examples
#' \dontrun{
#' # 1.Loading the dataset.
#' data(generic_GenMap) # Genetic Map
#'
#' data(generic_MrkEffects) # Additive effects
#'
#' data(generic_Geno) # Markers
#'
#' data(generic_Phasedgeno) # Phased haplotypes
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
#' # 5.Calculating the usefulness using Phased method
#' usefPhased <- getUsefAD(MatePlan = plan,
#'                         Markers = generic_Phasedgeno,
#'                         addEff = generic_MrkEffects[, 1],
#'                         domEff = generic_MrkEffects[, 3],
#'                         Map.In = generic_GenMap,
#'                         K = relMat,
#'                         propSel = 0.05,
#'                         Method = "Phased")
#'
#' head(usefPhased[[1]], 10)
#'
#' head(usefPhased[[2]], 10)
#'
#' # 6.Calculating the usefulness using 'NonPhased' method
#' usefNonPhased <- getUsefAD(MatePlan = plan,
#'                            Markers = generic_Geno,
#'                            addEff = generic_MrkEffects[, 1],
#'                            domEff = generic_MrkEffects[, 3],
#'                            Map.In = generic_GenMap,
#'                            K = relMat,
#'                            propSel = 0.05,
#'                            Method = "NonPhased" )
#'
#'
#' head(usefNonPhased[[1]], 10)
#'
#' head(usefNonPhased[[2]], 10)
#'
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


getUsefAD <- function(MatePlan, Markers, addEff, domEff, K, Map.In, linkDes=NULL, propSel = 0.05, Method = "Phased", ploidy = 2, n_threads = 1, display_progress = TRUE, ldMat = NULL) {
  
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
  
  addEff <- as.numeric(as.matrix(addEff)[, 1])
  domEff <- as.numeric(as.matrix(domEff)[, 1])
  if (length(addEff) != ncol(Markers) || length(domEff) != ncol(Markers)) {
    stop("'addEff' and 'domEff' must have one value per marker (column of 'Markers').\n")
  }
  
  MatePlan <- data.frame(Parent1 = as.character(MatePlan[, 1]),
                         Parent2 = as.character(MatePlan[, 2]),
                         stringsAsFactors = FALSE)
  MatePlan$Cross.ID <- paste0(MatePlan$Parent1, "_", MatePlan$Parent2)
  
  # Markers, parents, map and linkage
  st <- .orthSetup(MatePlan, Markers, Map.In, linkDes, Method, ploidy, ldMat)
  
  # Exact mean of the cross (any ploidy)
  Mean.tgv <- .orthMean(st$Dos, addEff, domEff, st$P1, st$P2, st$m)
  MatePlan$Mean <- round(as.numeric(Mean.tgv[, 1]), digits = 5)
  
  # Orthogonal within-family variances
  vv <- .orthVar(st$G, st$m, st$phased, st$P1, st$P2, st$prep, addEff, domEff,
                 rDense = st$rDense, n_threads = n_threads,
                 display_progress = display_progress)
  MatePlan$Var_A <- vv$Var_A
  MatePlan$sdA <- round(sqrt(vv$Var_A), 5)
  MatePlan$Var_D <- vv$Var_D
  MatePlan$sdD <- round(sqrt(vv$Var_D), 5)
  
  # Usefulness
  selin <- dnorm(qnorm(1 - propSel)) / propSel
  MatePlan$Usefulness <- round(MatePlan$Mean + selin * sqrt(MatePlan$Var_A + MatePlan$Var_D), 5)
  MatePlan <- MatePlan[, c("Cross.ID", "Parent1", "Parent2", "Mean", "Var_A",
                           "sdA", "Var_D", "sdD", "Usefulness")]
  
  # Organizing the outputs to return
  .usefOutput(MatePlan, K)
}
