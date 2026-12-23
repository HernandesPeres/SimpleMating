# Exact progeny distribution by enumeration of all gametes
# (random bivalent pairing, no double reduction, Haldane map). Small p only.

.matchings <- function(v) {
  if (length(v) == 0) return(list(list()))
  out <- list(); a <- v[1]
  for (b in v[-1]) for (mm in .matchings(setdiff(v, c(a, b)))) out[[length(out) + 1]] <- c(list(c(a, b)), mm)
  out
}

.agg <- function(V, P) {
  key <- apply(V, 1, paste, collapse = ",")
  s <- tapply(P, key, sum)
  list(v = do.call(rbind, lapply(strsplit(names(s), ","), as.numeric)), p = as.numeric(s))
}

.gam_dist <- function(H, pos) {
  m <- nrow(H); p <- ncol(H)
  cc <- 0.5 * (1 - exp(-2 * diff(pos)))
  st <- as.matrix(expand.grid(rep(list(1:2), p)))
  pr <- apply(st, 1, function(s) 0.5 * prod(ifelse(diff(s) != 0, cc, 1 - cc)))
  Ms <- .matchings(1:m); V <- NULL; P <- NULL
  for (M in Ms) {
    cur <- list(v = matrix(0, 1, p), p = 1)
    for (pair in M) {
      vals <- t(apply(st, 1, function(s) H[cbind(pair[s], 1:p)]))
      ij <- expand.grid(i = seq_len(nrow(cur$v)), j = seq_len(nrow(vals)))
      cur <- .agg(cur$v[ij$i, , drop = FALSE] + vals[ij$j, , drop = FALSE], cur$p[ij$i] * pr[ij$j])
    }
    V <- rbind(V, cur$v); P <- c(P, cur$p / length(Ms))
  }
  .agg(V, P)
}

# Exact moments of (x, w) in the progeny of H1 x H2 (one chromosome, pos in Morgan)
exact_cross <- function(H1, H2, pos) {
  m <- nrow(H1); g1 <- .gam_dist(H1, pos); g2 <- .gam_dist(H2, pos)
  ij <- expand.grid(i = seq_along(g1$p), j = seq_along(g2$p))
  X <- g1$v[ij$i, , drop = FALSE] + g2$v[ij$j, , drop = FALSE]
  P <- g1$p[ij$i] * g2$p[ij$j]
  Z <- cbind(X, X * (m - X)); mu <- colSums(Z * P)
  Zc <- sweep(Z, 2, mu); S <- crossprod(Zc * sqrt(P))
  list(mu = mu, S = S, X = X, P = P)
}

# Phased haplotype matrix in SimpleMating format (<ID>_<homolog> row names)
as_haplo <- function(..., ids = NULL) {
  L <- list(...)
  m <- nrow(L[[1]])
  if (is.null(ids)) ids <- paste0("P", seq_along(L))
  H <- do.call(rbind, L)
  rownames(H) <- paste0(rep(ids, each = m), "_", seq_len(m))
  colnames(H) <- paste0("snp", seq_len(ncol(H)))
  H
}

quiet <- function(expr) {
  out <- NULL
  utils::capture.output(out <- expr)
  out
}
