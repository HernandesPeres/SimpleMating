# Unphased parents (dosages)

sim_pop <- function(m, nP = 8, p = 30, seed = 3) {
  set.seed(seed)
  Hap <- matrix(rbinom(nP * m * p, 1, 0.4), nP * m, p)
  ids <- paste0("P", seq_len(nP))
  rownames(Hap) <- paste0(rep(ids, each = m), "_", seq_len(m))
  colnames(Hap) <- paste0("snp", seq_len(p))
  Dos <- rowsum(Hap, rep(ids, each = m), reorder = FALSE)
  K <- diag(nP); dimnames(K) <- list(ids, ids)
  list(Hap = Hap, Dos = Dos, ids = ids, K = K, addEff = rnorm(p), domEff = rnorm(p),
       plan = data.frame(Parent1 = rep(ids, times = nP), Parent2 = rep(ids, each = nP))[
         rep(ids, times = nP) < rep(ids, each = nP), ])
}

test_that("NonPhased without LD equals Phased for unlinked loci (exact diagonals)", {
  for (m in c(2, 4, 6)) {
    s <- sim_pop(m)
    mapSep <- data.frame(chr = seq_len(ncol(s$Hap)), pos = 0, id = colnames(s$Hap))
    uP <- quiet(getUsefAD(s$plan, s$Hap, s$addEff, s$domEff, s$K, mapSep, Method = "Phased", ploidy = m))[[1]]
    uN <- quiet(getUsefAD(s$plan, s$Dos, s$addEff, s$domEff, s$K, mapSep, Method = "NonPhased", ploidy = m, ldMat = 0))[[1]]
    uN <- uN[match(uP$Cross.ID, uN$Cross.ID), ]
    expect_equal(uN$Var_A, uP$Var_A, tolerance = 1e-10)
    expect_equal(uN$Var_D, uP$Var_D, tolerance = 1e-10)
    expect_equal(uN$Mean, uP$Mean)
  }
})

test_that("NonPhased: identity LD matrix equals no LD, and LD is used when given", {
  s <- sim_pop(4)
  map <- data.frame(chr = rep(1:2, each = 15), pos = rep(seq(0, 28, by = 2), 2), id = colnames(s$Hap))
  u0 <- quiet(getUsefAD(s$plan, s$Dos, s$addEff, s$domEff, s$K, map, Method = "NonPhased", ploidy = 4, ldMat = 0))[[1]]
  uI <- quiet(getUsefAD(s$plan, s$Dos, s$addEff, s$domEff, s$K, map, Method = "NonPhased", ploidy = 4,
                        ldMat = diag(ncol(s$Dos))))[[1]]
  uL <- quiet(getUsefAD(s$plan, s$Dos, s$addEff, s$domEff, s$K, map, Method = "NonPhased", ploidy = 4))[[1]]
  expect_equal(uI$Var_A, u0$Var_A, tolerance = 1e-10)
  expect_equal(uI$Var_D, u0$Var_D, tolerance = 1e-10)
  expect_false(isTRUE(all.equal(uL$Var_A, u0$Var_A)))
  expect_true(all(uL$Var_A >= 0 & uL$Var_D >= 0))
})

test_that("crosses between fully homozygous parents have zero variance", {
  Dos <- rbind(A = c(0, 2, 2, 0), B = c(2, 2, 0, 0))
  colnames(Dos) <- paste0("s", 1:4)
  map <- data.frame(chr = 1, pos = c(0, 5, 10, 15), id = colnames(Dos))
  K <- diag(2); dimnames(K) <- list(c("A", "B"), c("A", "B"))
  u <- quiet(getUsefAD(data.frame(P1 = "A", P2 = "B"), Dos, rnorm(4), rnorm(4), K, map,
                       Method = "NonPhased"))[[1]]
  expect_equal(u$Var_A, 0)
  expect_equal(u$Var_D, 0)
})

test_that("NonPhased with LD follows r*rho*sqrt(Cii*Cjj) (and its square for dominance)", {
  m <- 4
  s <- sim_pop(m, nP = 6, p = 20, seed = 9)
  map <- data.frame(chr = rep(1:2, each = 10), pos = rep(seq(0, 45, by = 5), 2), id = colnames(s$Dos))
  set.seed(2); rho <- matrix(runif(400, -0.6, 0.6), 20); rho <- (rho + t(rho)) / 2; diag(rho) <- 1
  u <- quiet(getUsefAD(s$plan, s$Dos, s$addEff, s$domEff, s$K, map, Method = "NonPhased",
                       ploidy = m, ldMat = rho))[[1]]
  a <- s$addEff * 2 / m; d <- s$domEff * (2 / m)^2
  same <- outer(map$chr, map$chr, "==")
  r <- exp(-2 * abs(outer(map$pos / 100, map$pos / 100, "-"))) * same
  Mx <- r * rho
  cdiag <- function(x) x * (m - x) / (4 * (m - 1))
  rdiag <- function(x) {          # exact: 0, 2/9, 0 for x = 1, 2, 3 (m = 4)
    n <- x * (m - x)
    num <- (m - 1) * (m - 3) * n + 3 * (m - 1) * n * (x - 1) * (m - x - 1) - (m - 3) * n^2
    pmax(num / (16 * (m - 1)^2 * (m - 3)), 0)
  }
  expect_equal(rdiag(0:4), c(0, 0, 2 / 9, 0, 0))
  for (k in seq_len(nrow(u))) {
    x1 <- s$Dos[u$Parent1[k], ]; x2 <- s$Dos[u$Parent2[k], ]
    s1 <- sqrt(cdiag(x1)); s2 <- sqrt(cdiag(x2)); t1 <- sqrt(rdiag(x1)); t2 <- sqrt(rdiag(x2))
    C1 <- Mx * tcrossprod(s1); C2 <- Mx * tcrossprod(s2)
    R1 <- Mx^2 * tcrossprod(t1); R2 <- Mx^2 * tcrossprod(t2)
    as <- a + (m - x1 - x2) * d
    expect_equal(u$Var_A[k], max(drop(as %*% (C1 + C2) %*% as), 0), tolerance = 1e-10)
    expect_equal(u$Var_D[k], max(drop(d %*% (4 * C1 * C2 + R1 + R2) %*% d), 0), tolerance = 1e-10)
  }
})

test_that("ldMat accepts dosages of a reference population", {
  m <- 4
  s <- sim_pop(m, nP = 6, p = 20, seed = 4)
  map <- data.frame(chr = rep(1:2, each = 10), pos = rep(seq(0, 45, by = 5), 2), id = colnames(s$Dos))
  set.seed(8)
  ref <- matrix(sample(0:m, 50 * 20, TRUE), 50, 20, dimnames = list(NULL, colnames(s$Dos)))
  rho <- suppressWarnings(cor(ref)); rho[is.na(rho)] <- 0; diag(rho) <- 1
  run <- function(ld) quiet(getUsefAD(s$plan, s$Dos, s$addEff, s$domEff, s$K, map,
                                      Method = "NonPhased", ploidy = m, ldMat = ld))[[1]]
  uRef <- run(ref); uRho <- run(rho)
  expect_equal(uRef$Var_A, uRho$Var_A, tolerance = 1e-10)
  expect_equal(uRef$Var_D, uRho$Var_D, tolerance = 1e-10)
  # the individuals in Markers as reference == default (NULL)
  expect_equal(run(s$Dos)$Var_A, run(NULL)$Var_A, tolerance = 1e-10)
  # wrong inputs
  expect_error(run(ref[, 1:10]), "one column per marker")
  expect_error(run(ref + 10), "reference population")
})
