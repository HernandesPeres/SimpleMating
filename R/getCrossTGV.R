#########################################
#
# Package: SimpleMating
#
# File: getTGV.R
# Contains: getTGV
#
# Written by Marco Antonio Peixoto
#
# First version: Mar-2022
# Last update: Dec-2026 (exact mean for any even ploidy)
#
# License: GPL-3
#
#########################################

#' Estimates the total genetic value for a set of crosses
#'
#' @description
#' The total genetic value for a set of crosses is estimated following the formulae proposed by Falconer and Mackay (1996) for diploids, generalised to autopolyploids of any even ploidy. It uses the markers and the markers effects
#' (additive and dominance effects). For more than one trait, the total genetic value is estimated by an index, a linear combination among the traits. Weights should be informed for each trait in this later case. The relationship matrix
#' (K) here presented as an argument for creating the output as the input for the optimization function (selectCrosses).
#'
#' @param MatePlan data frame with two columns indicating the crosses.
#' @param Markers matrix with markers information for all candidate parents,
#' coded as dosages from 0 to \code{ploidy} (0,1,2 for diploids).
#' @param addEff column vector (for one trait) or a matrix (for more than one trait) with additive marker effects.
#' @param domEff column vector (for one trait) or a matrix (for more than one trait) with dominance markers effects.
#' @param K relationship matrix between all candidates to parents.
#' @param ploidy data ploidy, an even number (2, 4, 6, ...). Default=2.
#' @param Weights vector with the weights for each trait. Only used when more than one trait is given.
#' @param Scale Boolean. If TRUE, the trait values will be scaled. The default is TRUE. It is only used when more than one trait is given.
#'
#' @details
#' The mean of the cross is exact for any even ploidy \eqn{m}, under random
#' bivalent pairing and no double reduction. Effects are given in the scaled
#' coding of AlphaSimR and \code{\link{getUsefAD}}: additive covariate
#' \eqn{(x - m/2)(2/m)} and dominance covariate \eqn{x(m - x)(2/m)^2}. With
#' \eqn{X = x_1 + x_2} the sum of the parental dosages at a locus,
#' \deqn{E[x] = X/2, \quad E[x(m - x)] = mX/2 - X^2/4 - \frac{x_1(m - x_1) + x_2(m - x_2)}{4(m - 1)}.}
#' For diploids this is Falconer's \eqn{a(p_1 + p_2 - 1) + d(p_1 + p_2 - 2p_1p_2)}.
#'
#' @return A data frame with all possible crosses from the MatePlan (Parent1 and Parent2), their total genetic value (Y), and covariance from the relationship matrix (K).
#'
#' @author Marco Antonio Peixoto, \email{marco.peixotom@@gmail.com}
#'
#' @examples
#' \dontrun{
#' # 1. Loading the data
#' data(generic_MrkEffects) # Additive effects
#' data(generic_Geno) # Markers
#'
#' # 2. Parents
#' Parents <- rownames(generic_Geno)
#'
#' # 3. Creating the mating plan
#' CrossPlan <- planCross(TargetPop = Parents,
#'                        MateDesign = "half")
#'
#' # 4. Creating relationship matrix
#' relMat <- (generic_Geno %*% t(generic_Geno)) / ncol(generic_Geno)
#'
#' # 4. Single trait
#' ST_tgv <- getTGV(MatePlan = CrossPlan,
#'                  Markers = generic_Geno,
#'                  addEff = generic_MrkEffects[, 1],
#'                  domEff = generic_MrkEffects[, 3],
#'                  K = relMat)
#'
#' head(ST_tgv, 20)
#'
#' # 5. Multi trait
#' MT_tgv <- getTGV(MatePlan = CrossPlan,
#'                  Markers = generic_Geno,
#'                  addEff = generic_MrkEffects[, 1:2],
#'                  domEff = generic_MrkEffects[, 3:4],
#'                  K = relMat,
#'                  Weights = c(0.8, 0.2))
#'
#' head(MT_tgv, 20)
#' }
#'
#' @references \emph{Falconer, DS & Mackay TFC (1996). Introduction to quantitative genetics. Pearson Education India.}
#' @references \emph{Peixoto, Amadeu, Bhering, Ferrao, Munoz, & Resende Jr. (2025). SimpleMating:  R-package for prediction and optimization of breeding crosses using genomic selection. The Plant Genome, e20533.https://doi.org/10.1002/tpg2.20533}
#'
#' @importFrom stats na.omit
#' @export


getTGV <- function (MatePlan, Markers, addEff, domEff, K, ploidy = 2, 
                    Weights = NULL, Scale = TRUE) 
{
  # Input validation
  if (!("data.frame" %in% class(MatePlan))) {
    stop("Argument 'MatePlan' is not a data frame.\n")
  }
  
  gnames <- unique(c(MatePlan[, 1], MatePlan[, 2]))
  if (!any(gnames %in% rownames(Markers))) {
    stop("Some individuals from 'MatePlan' are missing in 'Markers'.\n")
  }
  
  if (!is.matrix(Markers)) {
    stop("Markers is not a matrix.\n")
  }
  
  if (is.null(K)) {
    stop("No relationship matrix provided.\n")
  }
  
  # Create Cross.ID
  MatePlan$Cross.ID <- paste0(MatePlan[, 1], "_", MatePlan[, 
                                                           2])
  colnames(MatePlan) <- c("Parent1", "Parent2", "Cross.ID")
  
  ploidy <- .checkPloidy(ploidy)
  
  # Impute missing markers using Rcpp
  Markers <- imputeMarkersCpp(Markers)
  if (min(Markers) < 0 || max(Markers) > ploidy) {
    stop(sprintf("'Markers' must contain dosages coded from 0 to ploidy (%d).\n", ploidy))
  }
  
  # Get parent indices
  parent1_idx <- match(MatePlan$Parent1, rownames(Markers))
  parent2_idx <- match(MatePlan$Parent2, rownames(Markers))
  
  # Check for missing parents
  if (any(is.na(parent1_idx)) || any(is.na(parent2_idx))) {
    stop("Some parents not found in Markers matrix.\n")
  }
  
  # Compute TGV based on whether Weights are provided
  if (!is.null(Weights)) {
    
    # Multiple traits case
    EffA <- as.matrix(addEff)
    EffD <- as.matrix(domEff)
    if (ncol(EffA) != length(Weights)) {
      stop("Number of columns in addEff must match length of Weights.\n")
    }
    # Compute TGV for all traits using Rcpp
    Mean.tgv <- getTGVcpp(Markers, EffA, EffD, parent1_idx, 
                          parent2_idx, ploidy)
    
    # Scale if requested
    if (Scale) {
      Mean.tgv <- scale(Mean.tgv) %*% Weights
    }
    else {
      Mean.tgv <- Mean.tgv %*% Weights
    }
    MatePlan$Y <- as.vector(round(Mean.tgv, digits = 5))
  }
  
  # Single trait case
  else {
    EffA <- as.matrix(addEff)
    EffD <- as.matrix(domEff)
    
    # Compute TGV using Rcpp
    Mean.tgv <- getTGVcpp(Markers, EffA, EffD, parent1_idx, 
                          parent2_idx, ploidy)
    MatePlan$Y <- round(as.numeric(Mean.tgv[, 1]), digits = 5)
  }
  
  # Melt K matrix using optimized function
  KCriterion <- meltK_cpp(K, namesK = colnames(K))
  
  # Remove duplicates from KCriterion before merging
  KCriterion <- KCriterion[!duplicated(KCriterion$Cross.ID), 
  ]
  
  # Merge with K criterion
  Matingplan <- merge(MatePlan, KCriterion[, c("Cross.ID", 
                                               "K")], by = "Cross.ID")
  Matingplan <- Matingplan[, -1]
  rownames(Matingplan) <- NULL
  cat(paste0("TGVs predicted for ", nrow(Matingplan), " crosses. \n"))
  return(Matingplan)
}



