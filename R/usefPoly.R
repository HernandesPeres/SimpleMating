#########################################
#
# Package: SimpleMating
#
# File: usefPoly.R
# Contains: internal helpers for the any-ploidy (orthogonal) usefulness
#           engine, and getLocusCor
#
# The engine is written in src/usefPoly.cpp. Model, for an autopolyploid of
# even ploidy m (m = 2 is the diploid case):
#
#   G = sum_j a_j x_j + d_j w_j,  x_j = dosage (0..m),  w_j = x_j (m - x_j)
#
# Within a full-sib family the genetic variance is split in two orthogonal
# parts (Fisher's within-family regression of G on the progeny dosages):
#
#   Var_A = a*' Sxx a*,         a* = a + K d,  K = diag(m - X)
#   Var_D = d' (4 C1 o C2 + R1 + R2) d
#
# Var_A + Var_D equals the exact variance a'Sxx a + 2 a'Sxw d + d'Sww d
# (Bonk et al. 2016 for m = 2), and Cov(additive part, dominance part) = 0.
# Assumptions: random bivalent pairing, no double reduction, Haldane map.
#
# Effects follow the AlphaSimR / SimpleMating scaled coding:
#   additive covariate  (x - m/2) (2/m)     -> a = addEff * 2/m
#   dominance covariate x (m - x) (2/m)^2   -> d = domEff * (2/m)^2
# For m = 2 this is the usual -1/0/1 and 0/1/0 coding.
#
# License: GPL-3
#
##########################################

# ---- checks ------------------------------------------------------------------

#' @noRd
.checkPloidy <- function(ploidy) {
  if (!is.numeric(ploidy) || length(ploidy) != 1L || is.na(ploidy) ||
      ploidy < 2 || ploidy %% 2 != 0) {
    stop("Argument 'ploidy' must be an even number (2, 4, 6, ...).\n")
  }
  as.integer(ploidy)
}

#' @noRd
.checkMethod <- function(Method) {
  if (!is.character(Method) || length(Method) != 1L ||
      !Method %in% c("Phased", "NonPhased")) {
    stop("Argument 'Method' must be 'Phased' or 'NonPhased'.\n")
  }
  Method
}

# ---- haplotypes ------------------------------------------------------------------

# Parent id from a haplotype row name '<ID>_<homolog>' (last underscore, so
# ids containing '_' are kept intact).
#' @noRd
.haploIDs <- function(rn) sub("_[^_]*$", "", rn)

# Groups the haplotype rows by parent (m consecutive rows per parent).
#' @noRd
.splitHaplo <- function(Markers, ploidy) {
  rn <- rownames(Markers)
  if (is.null(rn)) {
    stop("Phased 'Markers' must have row names as <ID>_<homolog> (e.g. 'P1_1', 'P1_2', ...).\n")
  }
  ids <- .haploIDs(rn)
  uid <- unique(ids)
  grp <- match(ids, uid)
  tab <- tabulate(grp, nbins = length(uid))
  if (any(tab != ploidy)) {
    bad <- uid[tab != ploidy]
    stop(sprintf(paste0("Each parent must have exactly ploidy = %d haplotype rows named ",
                        "<ID>_<homolog>. Check: %s\n"),
                 ploidy, paste(utils::head(bad, 5), collapse = ", ")))
  }
  ord <- order(grp, seq_along(grp))
  list(H = Markers[ord, , drop = FALSE], ids = uid)
}

#' `getDiplotypes`
#' Dosages (number of copies of the counted allele) from phased haplotypes.
#' Each parent has `ploidy` rows named <ID>_<homolog>.
#' @noRd
getDiplotypes <- function(Markers, ploidy = 2) {
  sp <- .splitHaplo(Markers, ploidy)
  dos <- rowsum(sp$H, rep(seq_along(sp$ids), each = ploidy), reorder = FALSE)
  rownames(dos) <- sp$ids
  dos
}

# ---- map and linkage ----------------------------------------------------------------

# Builds the marker order and the recombination structure.
#   * Map.In with 3 columns (chr, position in cM, marker id): Haldane map,
#     markers sorted by position within chromosome (O(p) engine).
#   * linkDes given: Map.In gives (chr, marker id) and r = 1 - 2 * linkDes
#     (as in previous versions of SimpleMating), dense per chromosome.
#' @noRd
.orthPrep <- function(Map.In, Markers, linkDes = NULL) {
  p <- ncol(Markers)
  if (is.null(Map.In)) stop("Argument 'Map.In' must be given (chromosome, position (cM) and marker id; or chromosome and marker id when 'linkDes' is used).\n")
  Map.In <- as.data.frame(Map.In, stringsAsFactors = FALSE)
  if (nrow(Map.In) != p) stop("The number of rows in 'Map.In' must match the number of markers (columns of 'Markers').\n")
  idCol <- if (ncol(Map.In) >= 3) 3 else 2
  ids <- as.character(Map.In[, idCol])
  mnames <- colnames(Markers)
  # markers are matched by name when possible, otherwise by position
  mapIdx <- seq_len(p)
  if (!is.null(mnames) && !anyDuplicated(ids) && all(mnames %in% ids)) {
    mapIdx <- match(mnames, ids)
  }
  Map.In <- Map.In[mapIdx, , drop = FALSE]
  ids <- ids[mapIdx]
  chr <- Map.In[, 1]
  chrF <- factor(chr, levels = unique(chr))
  if (is.null(linkDes)) {
    if (ncol(Map.In) < 3) stop("'Map.In' must have three columns (chromosome, position in cM, marker id) when 'linkDes' is not given.\n")
    posM <- as.numeric(Map.In[, 2]) / 100
    if (anyNA(posM)) stop("Map positions in 'Map.In' must be numeric (cM) and without NA.\n")
    ord <- order(as.integer(chrF), posM, seq_len(p))
  } else {
    linkDes <- as.matrix(linkDes)
    if (nrow(linkDes) != p || ncol(linkDes) != p) stop("'linkDes' must be a square matrix with one row/column per marker.\n")
    posM <- rep(0, p)
    ord <- order(as.integer(chrF), seq_len(p))
  }
  chrO <- as.integer(chrF)[ord]
  brk <- which(diff(chrO) != 0)
  chrStart <- c(0L, brk)                     # 0-based
  chrEnd <- c(brk, p)                        # exclusive
  rBlocks <- list()
  if (!is.null(linkDes)) {
    rBlocks <- lapply(seq_along(chrStart), function(k) {
      jj <- ord[(chrStart[k] + 1):chrEnd[k]]
      1 - 2 * linkDes[mapIdx[jj], mapIdx[jj], drop = FALSE]
    })
  }
  list(ord = ord, pos = posM[ord], chrStart = as.integer(chrStart),
       chrEnd = as.integer(chrEnd), rBlocks = rBlocks, dense = !is.null(linkDes),
       chr = chrF[ord], ids = ids[ord], mapIdx = mapIdx)
}

# Dense r = 1 - 2c blocks (for unphased parents with LD, or getLocusCor).
#' @noRd
.rBlocks <- function(prep) {
  if (prep$dense) return(prep$rBlocks)
  lapply(seq_along(prep$chrStart), function(k) {
    pc <- prep$pos[(prep$chrStart[k] + 1):prep$chrEnd[k]]
    exp(-2 * abs(outer(pc, pc, "-")))
  })
}

# Population dosage correlation per chromosome (unphased parents).
# ldMat: NULL -> computed from the dosages 'Dos' (individuals in Markers, or a
# reference population), within chromosome; a p x p correlation matrix ->
# given by the user (same marker order as the columns of 'Markers').
# (ldMat = 0, no LD, is handled before.)
#' @noRd
.ldBlocks <- function(Dos, prep, ldMat = NULL) {
  nb <- length(prep$chrStart)
  lapply(seq_len(nb), function(k) {
    jj <- prep$ord[(prep$chrStart[k] + 1):prep$chrEnd[k]]
    if (is.null(ldMat)) {
      X <- Dos[, jj, drop = FALSE]
      rho <- suppressWarnings(stats::cor(X))
      rho[is.na(rho)] <- 0
      diag(rho) <- 1
    } else {
      rho <- ldMat[jj, jj, drop = FALSE]
    }
    rho
  })
}

# TRUE for a square symmetric matrix with unit diagonal (a correlation matrix).
#' @noRd
.isCorMatrix <- function(M) {
  nrow(M) == ncol(M) && all(abs(diag(M) - 1) < 1e-8) &&
    isTRUE(all.equal(M, t(M), check.attributes = FALSE, tolerance = 1e-8))
}

# ---- engine wrappers ---------------------------------------------------------------

# Exact family means (user coding), one column per trait.
#' @noRd
.orthMean <- function(Dos, EffA, EffD, P1, P2, ploidy) {
  crossMeanPolyCpp(Dos, as.matrix(EffA), as.matrix(EffD),
                   as.integer(P1), as.integer(P2), as.integer(ploidy))
}

# Orthogonal variances for a vector of (index) effects.
#   G: phased haplotypes grouped by parent (m rows each) or dosages
#   addEff, domEff: user coding (AlphaSimR scaled)
#' @noRd
.orthVar <- function(G, ploidy, phased, P1, P2, prep, addEff, domEff,
                     rDense = NULL, n_threads = 1, display_progress = FALSE) {
  m <- ploidy
  a <- as.numeric(addEff) * 2 / m
  d <- as.numeric(domEff) * (2 / m)^2
  if (is.null(rDense)) rDense <- if (prep$dense) prep$rBlocks else list()
  o <- prep$ord
  Go <- G[, o, drop = FALSE]
  storage.mode(Go) <- "double"
  n <- length(P1)
  run <- function(idx) {
    crossVarPolyCpp(Go, as.integer(m), phased, as.integer(P1[idx]), as.integer(P2[idx]),
                    prep$chrStart, prep$chrEnd, prep$pos, a[o], d[o],
                    rDense, as.integer(n_threads))
  }
  if (!display_progress || n < 2000) {
    res <- run(seq_len(n))
  } else {
    chunks <- split(seq_len(n), cut(seq_len(n), 20, labels = FALSE))
    pb <- utils::txtProgressBar(min = 0, max = length(chunks), style = 3)
    out <- vector("list", length(chunks))
    for (k in seq_along(chunks)) {
      out[[k]] <- run(chunks[[k]])
      utils::setTxtProgressBar(pb, k)
    }
    close(pb)
    res <- list(Var_A = unlist(lapply(out, `[[`, "Var_A")),
                Var_D = unlist(lapply(out, `[[`, "Var_D")),
                Var_A_only = unlist(lapply(out, `[[`, "Var_A_only")))
  }
  res$Var_A <- pmax(res$Var_A, 0)
  res$Var_D <- pmax(res$Var_D, 0)
  res
}

# Prepares markers, parents, map and LD for getUsefAD / getUsefAD_mt.
#' @noRd
.orthSetup <- function(MatePlan, Markers, Map.In, linkDes, Method, ploidy, ldMat) {
  m <- .checkPloidy(ploidy)
  Method <- .checkMethod(Method)
  phased <- Method == "Phased"
  if (is.null(linkDes) && is.null(Map.In)) {
    stop("You should give at least one of them, linkage desiquilibrium matrix or the map information. \n")
  }
  Markers <- imputeMarkersCpp(Markers)
  rng <- range(Markers)
  if (phased) {
    if (rng[1] < 0 || rng[2] > 1) stop("With Method = 'Phased', 'Markers' must contain haplotypes coded as 0/1 (one row per homolog).\n")
    sp <- .splitHaplo(Markers, m)
    G <- sp$H
    pnames <- sp$ids
    Dos <- rowsum(G, rep(seq_along(pnames), each = m), reorder = FALSE)
    rownames(Dos) <- pnames
  } else {
    if (rng[1] < 0 || rng[2] > m) stop(sprintf("With Method = 'NonPhased', 'Markers' must contain dosages coded from 0 to ploidy (%d).\n", m))
    G <- Markers
    pnames <- rownames(Markers)
    Dos <- Markers
  }
  gnames <- unique(c(MatePlan[, 1], MatePlan[, 2]))
  if (!any(gnames %in% pnames)) stop("Some individuals from 'MatePlan' are missing in 'Markers'.\n")
  P1 <- match(MatePlan[, 1], pnames)
  P2 <- match(MatePlan[, 2], pnames)
  if (anyNA(P1) || anyNA(P2)) stop("Some parents not found in Markers matrix.\n")

  prep <- .orthPrep(Map.In, Markers, linkDes)
  rDense <- if (prep$dense) prep$rBlocks else list()
  if (!phased) {
    noLD <- is.numeric(ldMat) && length(ldMat) == 1L && ldMat == 0
    if (noLD) {
      rDense <- list()
    } else {
      ldDos <- Dos                       # default: LD from the individuals in Markers
      if (!is.null(ldMat)) {
        ldMat <- as.matrix(ldMat)
        storage.mode(ldMat) <- "double"
        if (ncol(ldMat) != ncol(Markers)) {
          stop("'ldMat' must have one column per marker (same order as 'Markers'), or be 0.\n")
        }
        if (.isCorMatrix(ldMat)) {
          ldDos <- NULL                  # LD (correlation) matrix given by the user
        } else {
          ldDos <- imputeMarkersCpp(ldMat) # dosages of a reference population
          if (min(ldDos) < 0 || max(ldDos) > m) {
            stop(sprintf(paste0("'ldMat' must be 0, a correlation matrix between markers, or dosages ",
                                "(0 to %d) of a reference population with the same markers as 'Markers'.\n"), m))
          }
          ldMat <- NULL
        }
      }
      rB <- .rBlocks(prep)
      rho <- .ldBlocks(ldDos, prep, ldMat)
      rDense <- Map(`*`, rB, rho)
    }
  } else if (!is.null(ldMat)) {
    warning("'ldMat' is only used with Method = 'NonPhased'; it was ignored.\n")
  }
  list(m = m, phased = phased, G = G, Dos = Dos, P1 = P1, P2 = P2,
       prep = prep, rDense = rDense)
}

# Common tail of getUsefAD / getUsefAD_mt: sorting, K merge and message.
#' @noRd
.usefOutput <- function(MatePlan, K) {
  MatePlan <- MatePlan[order(MatePlan$Cross.ID), , drop = FALSE]
  MatePlan <- MatePlan[order(MatePlan$Usefulness, decreasing = TRUE), , drop = FALSE]
  rownames(MatePlan) <- NULL

  melted_rel <- meltK_cpp(K, namesK = colnames(K))
  par_K <- data.frame(Cross.ID = paste0(melted_rel$Parent2, "_", melted_rel$Parent1),
                      K = melted_rel$K)

  df <- merge(MatePlan, par_K, by = "Cross.ID")
  crosses2opt <- list(MatePlan)
  crosses2opt[[2]] <- data.frame(Parent1 = df$Parent1,
                                 Parent2 = df$Parent2,
                                 Y = df$Usefulness,
                                 K = df$K)
  crosses2opt[[2]] <- crosses2opt[[2]][order(crosses2opt[[2]]$Y, decreasing = TRUE), ]
  rownames(crosses2opt[[2]]) <- NULL
  cat(paste0("Usefulness predicted for ", nrow(MatePlan), " crosses. \n"))
  crosses2opt
}

# ---- getLocusCor -------------------------------------------------------------------

#' Locus-by-locus covariance or correlation within a cross (any ploidy)
#'
#' @description
#' Computes, for one bi-parental cross, the covariance (or correlation)
#' between loci of the additive covariates (dosage, \eqn{x}) and of the
#' digenic dominance covariates (\eqn{w = x(m - x)}) among the progeny, from
#' the phased haplotypes of the two parents. It returns the joint matrix of
#' Bonk et al. (2016), generalised to any even ploidy, and the
#' orthogonal (block-diagonal) version in which the additive block uses the
#' dosages and the dominance block uses the dominance deviations
#' \eqn{w - Kx}, which are uncorrelated with every dosage within the family.
#'
#' Model: autopolyploid of even ploidy \eqn{m} (\eqn{m = 2} is the diploid
#' case), random bivalent pairing, no double reduction, Haldane map.
#'
#' @param Parent1,Parent2 identifiers of the two parents (row names of
#'   \code{Markers} without the \code{_<homolog>} suffix).
#' @param Markers phased haplotypes coded 0/1, with \code{ploidy} rows per
#'   individual named \code{<ID>_<homolog>} (e.g. \code{P1_1, P1_2}).
#' @param Map.In data frame with chromosome, genetic position (cM) and marker
#'   id, one row per column of \code{Markers}. When \code{linkDes} is given,
#'   chromosome and marker id are enough.
#' @param ploidy even ploidy level. Default is 2.
#' @param linkDes optional matrix of recombination frequencies between
#'   markers (\eqn{r = 1 - 2\,linkDes}), used instead of the map positions,
#'   as in \code{\link{getUsefAD}}.
#' @param Loci optional vector of marker ids (or column indices) to keep.
#'   Default is all markers. For large panels choose a region, since the
#'   output matrices are dense.
#' @param Output \code{"cor"} (default) for correlations or \code{"cov"} for
#'   covariances. Correlations involving a locus with zero variance are
#'   \code{NA}.
#' @param plot logical. If \code{TRUE}, draws the joint matrix (top) and the
#'   orthogonal matrix (bottom) as heatmaps, with the cross (names of the two
#'   parents) as title. Both have the same loci in the additive and dominance
#'   blocks. Zero entries are left blank, as in Bonk et al. (2016).
#'   Default is \code{FALSE}.
#'
#' @return A list with
#' \describe{
#'   \item{aa}{additive-additive block, \eqn{Cov(x_i, x_j)}.}
#'   \item{ad}{additive-dominance block, \eqn{Cov(x_i, w_j)}.}
#'   \item{dd}{dominance-dominance block, \eqn{Cov(w_i, w_j)}.}
#'   \item{joint}{the joint matrix \code{[aa ad; t(ad) dd]} (Bonk et al. 2016).}
#'   \item{dseg}{dominance deviations block,
#'     \eqn{W_d = 4 C_1 \circ C_2 + R_1 + R_2}, i.e. \eqn{Cov(w_i - K_i x_i, w_j - K_j x_j)}.}
#'   \item{orth}{block-diagonal orthogonal matrix \code{[aa 0; 0 dseg]}, with
#'     the same loci in both blocks.}
#'   \item{keep}{loci whose dominance deviation segregates in the cross. For
#'     the other loci the progeny has only two consecutive dosages (e.g.
#'     simplex x nulliplex), so \eqn{w} is a linear function of \eqn{x}
#'     within the family: their dominance deviation has zero variance (blank
#'     in the plot) and their dominance effect is fully in \eqn{a + Kd}.}
#'   \item{X}{sum of the parental dosages per locus.}
#'   \item{K}{\eqn{m - X}, the within-family regression of \eqn{w} on \eqn{x}.}
#'   \item{plots}{only when \code{plot = TRUE}: list with the two
#'     \code{ggplot} objects (\code{joint} and \code{orth}). The list is then
#'     returned invisibly.}
#' }
#' The family variance for effects \eqn{a} and \eqn{d} (in the \eqn{x, w}
#' coding) is \eqn{(a + Kd)' aa (a + Kd) + d' dseg\, d}, which is equal to
#' \eqn{a' aa\, a + 2 a' ad\, d + d' dd\, d}.
#'
#' @references \emph{Bonk, S., Reichelt, M., Teuscher, F., Segelke, D., & Reinsch, N. (2016). Mendelian sampling covariability of marker effects and genetic values. Genetics Selection Evolution, 48(1), 1-11.}
#'
#' @examples
#' \dontrun{
#' data(generic_Phasedgeno)  # rows named <ID>_1, <ID>_2
#' data(generic_GenMap)
#' cc <- getLocusCor(Parent1 = "29988", Parent2 = "30069",
#'                   Markers = generic_Phasedgeno, Map.In = generic_GenMap,
#'                   Loci = generic_GenMap[1:40, 3], plot = TRUE)
#' }
#'
#' @export
getLocusCor <- function(Parent1, Parent2, Markers, Map.In, ploidy = 2,
                        linkDes = NULL, Loci = NULL, Output = c("cor", "cov"),
                        plot = FALSE) {
  Output <- match.arg(Output)
  m <- .checkPloidy(ploidy)
  if (!is.matrix(Markers)) stop("Markers is not a matrix.\n")
  Markers <- imputeMarkersCpp(Markers)
  if (min(Markers) < 0 || max(Markers) > 1) stop("'Markers' must contain phased haplotypes coded as 0/1.\n")
  sp <- .splitHaplo(Markers, m)
  i1 <- match(as.character(Parent1), sp$ids)
  i2 <- match(as.character(Parent2), sp$ids)
  if (is.na(i1) || is.na(i2)) stop("'Parent1' and/or 'Parent2' not found in 'Markers'.\n")

  prep <- .orthPrep(Map.In, Markers, linkDes)
  rB <- .rBlocks(prep)
  sel <- seq_along(prep$ord)              # positions in the sorted order
  if (!is.null(Loci)) {
    if (is.numeric(Loci)) {
      keepCols <- match(Loci, prep$ord)   # column indices of 'Markers'
    } else {
      keepCols <- match(as.character(Loci), prep$ids)
    }
    if (anyNA(keepCols)) stop("Some 'Loci' were not found.\n")
    sel <- sort(keepCols)
  }

  H1 <- sp$H[(i1 - 1) * m + seq_len(m), prep$ord, drop = FALSE]
  H2 <- sp$H[(i2 - 1) * m + seq_len(m), prep$ord, drop = FALSE]
  storage.mode(H1) <- storage.mode(H2) <- "double"
  p <- length(sel)
  C1 <- C2 <- R1 <- R2 <- matrix(0, p, p)
  for (k in seq_along(prep$chrStart)) {
    blk <- (prep$chrStart[k] + 1):prep$chrEnd[k]
    s <- which(sel %in% blk)
    if (!length(s)) next
    jj <- sel[s]
    loc <- jj - prep$chrStart[k]
    mo <- crossMomentsCpp(H1[, jj, drop = FALSE], H2[, jj, drop = FALSE],
                          rB[[k]][loc, loc, drop = FALSE])
    C1[s, s] <- mo$C1; C2[s, s] <- mo$C2
    R1[s, s] <- mo$R1; R2[s, s] <- mo$R2
  }
  X <- colSums(H1[, sel, drop = FALSE]) + colSums(H2[, sel, drop = FALSE])
  Kv <- m - X
  aa <- C1 + C2
  Wd <- 4 * C1 * C2 + R1 + R2
  ad <- sweep(aa, 2, Kv, "*")
  dd <- sweep(sweep(aa, 1, Kv, "*"), 2, Kv, "*") + Wd
  keep <- which(diag(Wd) > 1e-10)
  joint <- rbind(cbind(aa, ad), cbind(t(ad), dd))
  # same loci in both blocks; loci whose dominance deviation does not segregate
  # (not in 'keep') have zero variance (blank in the plot)
  orth <- matrix(0, 2 * p, 2 * p)
  orth[seq_len(p), seq_len(p)] <- aa
  orth[p + seq_len(p), p + seq_len(p)] <- Wd

  nm <- prep$ids[sel]
  dimnames(aa) <- dimnames(ad) <- dimnames(dd) <- dimnames(Wd) <- list(nm, nm)
  jn <- c(paste0("add:", nm), paste0("dom:", nm))
  dimnames(joint) <- list(jn, jn)
  dimnames(orth) <- list(jn, jn)
  names(X) <- names(Kv) <- nm

  if (Output == "cor") {
    jc <- .safeCor(joint)
    aa <- jc[seq_len(p), seq_len(p), drop = FALSE]
    ad <- jc[seq_len(p), p + seq_len(p), drop = FALSE]
    dd <- jc[p + seq_len(p), p + seq_len(p), drop = FALSE]
    joint <- jc
    Wd <- .safeCor(Wd)
    orth <- .safeCor(orth)
  }
  out <- list(aa = aa, ad = ad, dd = dd, joint = joint, dseg = Wd, orth = orth,
              keep = unname(keep), X = X, K = Kv)
  if (!isTRUE(plot)) return(out)

  lim <- function(M) if (Output == "cor") 1 else max(abs(M), 1e-12, na.rm = TRUE)
  out$plots <- list(
    joint = .tileLocusCor(joint, p, lim(joint), paste(Parent1, "x", Parent2), box = FALSE),
    orth = .tileLocusCor(orth, p, lim(orth), NULL, box = TRUE))
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
  print(out$plots$joint, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(out$plots$orth, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid::popViewport()
  invisible(out)
}

# Heatmap of a locus matrix with an additive block (first p rows/columns)
# and a dominance block; zero tiles are blank (as in Bonk et al. 2016).
#' @noRd
.tileLocusCor <- function(M, p, lim, title = NULL, box = FALSE) {
  jet <- grDevices::colorRampPalette(c("#00007F", "#0000FF", "#007FFF", "#00FFFF",
                                       "#7FFF7F", "#FFFF00", "#FF7F00", "#FF0000",
                                       "#7F0000"))(256)
  M <- unname(M)
  M[abs(M) < 1e-12] <- NA
  n <- nrow(M)
  df <- data.frame(row = rep(seq_len(n), times = n),
                   col = rep(seq_len(n), each = n),
                   val = as.vector(M))
  hasDom <- n > p
  brk <- if (hasDom) c(p / 2, p + (n - p) / 2) + 0.5 else p / 2 + 0.5
  lab <- if (hasDom) c("add", "dom") else "add"
  g <- ggplot(df, aes(x = .data$col, y = .data$row, fill = .data$val)) +
    geom_tile() +
    scale_fill_gradientn(colours = jet, limits = c(-lim, lim), na.value = "white",
                         name = NULL) +
    scale_x_continuous(breaks = brk, labels = lab, expand = c(0, 0), position = "top") +
    scale_y_reverse(breaks = brk, labels = lab, expand = c(0, 0)) +
    coord_fixed() +
    labs(x = NULL, y = NULL, title = title) +
    theme_bw(base_size = 12) +
    theme(panel.grid = element_blank(),
          axis.ticks = element_blank(),
          axis.text = element_text(size = 11, face = "bold"),
          axis.text.y = element_text(angle = 90, hjust = 0.5),
          legend.key.height = grid::unit(1.2, "cm"),
          legend.key.width = grid::unit(0.3, "cm"),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  if (hasDom && !box) {
    g <- g + geom_vline(xintercept = p + 0.5, linewidth = 0.6) +
      geom_hline(yintercept = p + 0.5, linewidth = 0.6)
  }
  if (box) {
    g <- g + annotate("rect", xmin = 0.5, xmax = p + 0.5, ymin = 0.5, ymax = p + 0.5,
                      fill = NA, colour = "black", linewidth = 0.4)
    if (hasDom) {
      g <- g + annotate("rect", xmin = p + 0.5, xmax = n + 0.5, ymin = p + 0.5,
                        ymax = n + 0.5, fill = NA, colour = "black", linewidth = 0.4)
    }
  }
  g
}

# Correlation from a covariance matrix; NA for zero-variance entries.
#' @noRd
.safeCor <- function(S, tol = 1e-10) {
  s <- sqrt(pmax(diag(S), 0))
  R <- S / outer(s, s)
  R[s < tol, ] <- NA
  R[, s < tol] <- NA
  R <- pmin(pmax(R, -1), 1)
  R
}
