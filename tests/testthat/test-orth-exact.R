# Orthogonal any-ploidy engine against the exact enumeration of gametes

test_that("mean, variance and Var_A (within-family BLP) are exact for m = 2, 4, 6", {
  set.seed(7)
  for (m in c(2, 4, 6)) for (rep in 1:2) {
    p <- 4
    H1 <- matrix(rbinom(m * p, 1, 0.5), m); H2 <- matrix(rbinom(m * p, 1, 0.5), m)
    pos <- sort(runif(p, 0, 0.5))                    # Morgan
    ex <- exact_cross(H1, H2, pos)
    a <- rnorm(p); d <- rnorm(p)                     # (x, w) coding
    G <- drop(ex$X %*% a + (ex$X * (m - ex$X)) %*% d)
    muG <- sum(G * ex$P); vG <- sum((G - muG)^2 * ex$P)
    Xc <- sweep(ex$X, 2, colSums(ex$X * ex$P))
    Sxx <- crossprod(Xc * sqrt(ex$P))
    e <- eigen(Sxx, symmetric = TRUE); ok <- e$values > 1e-10   # pseudo-inverse
    beta <- e$vectors[, ok, drop = FALSE] %*% (crossprod(e$vectors[, ok, drop = FALSE],
              crossprod(Xc * ex$P, G - muG)) / e$values[ok])
    vBLP <- sum((Xc %*% beta)^2 * ex$P)

    Hap <- as_haplo(H1, H2)
    map <- data.frame(chr = 1, pos = pos * 100, id = colnames(Hap))
    addEff <- a * m / 2; domEff <- d * (m / 2)^2      # AlphaSimR scaled coding
    K <- diag(2); dimnames(K) <- list(c("P1", "P2"), c("P1", "P2"))
    plan <- data.frame(Parent1 = "P1", Parent2 = "P2")
    u <- quiet(getUsefAD(plan, Hap, addEff, domEff, K, map, ploidy = m))[[1]]

    expect_equal(u$Var_A + u$Var_D, vG, tolerance = 1e-10)
    expect_equal(u$Var_A, vBLP, tolerance = 1e-8)
    expect_equal(u$Mean, round(muG - sum(addEff), 5), tolerance = 1e-8)

    # dense path (recombination-fraction matrix) == O(p) map path
    cc <- 0.5 * (1 - exp(-2 * abs(outer(pos, pos, "-"))))
    u2 <- quiet(getUsefAD(plan, Hap, addEff, domEff, K, map[, c(1, 3)], linkDes = cc, ploidy = m))[[1]]
    expect_equal(u2$Var_A, u$Var_A, tolerance = 1e-10)
    expect_equal(u2$Var_D, u$Var_D, tolerance = 1e-10)
  }
})

test_that("getLocusCor reproduces the exact joint covariance of (x, w)", {
  set.seed(11)
  for (m in c(2, 4, 6)) {
    p <- 4
    H1 <- matrix(rbinom(m * p, 1, 0.5), m); H2 <- matrix(rbinom(m * p, 1, 0.5), m)
    pos <- sort(runif(p, 0, 0.4))
    ex <- exact_cross(H1, H2, pos)
    Hap <- as_haplo(H1, H2)
    map <- data.frame(chr = 1, pos = pos * 100, id = colnames(Hap))
    cv <- getLocusCor("P1", "P2", Hap, map, ploidy = m, Output = "cov")
    expect_equal(unname(cv$joint), unname(ex$S), tolerance = 1e-10)
    # orthogonal decomposition: a*' aa a* + d' dseg d = total
    a <- rnorm(p); d <- rnorm(p); as <- a + cv$K * d
    tot <- drop(c(a, d) %*% cv$joint %*% c(a, d))
    expect_equal(drop(as %*% cv$aa %*% as + d %*% cv$dseg %*% d), tot, tolerance = 1e-10)
    # correlations: unit diagonal where the locus segregates, NA otherwise
    cr <- getLocusCor("P1", "P2", Hap, map, ploidy = m)
    dg <- diag(cr$joint)
    expect_true(all(is.na(dg) | abs(dg - 1) < 1e-12))
    expect_true(all(abs(cr$joint[!is.na(cr$joint)]) <= 1))
  }
})

test_that("getLocusCor(plot = TRUE) draws and returns the two heatmaps", {
  set.seed(3)
  m <- 6; p <- 8
  Hap <- as_haplo(matrix(rbinom(m * p, 1, 0.5), m), matrix(rbinom(m * p, 1, 0.5), m))
  map <- data.frame(chr = 1, pos = seq(0, 35, by = 5), id = colnames(Hap))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  vis <- withVisible(getLocusCor("P1", "P2", Hap, map, ploidy = m, plot = TRUE))
  expect_false(vis$visible)
  expect_named(vis$value$plots, c("joint", "orth"))
  expect_s3_class(vis$value$plots$joint, "ggplot")
  expect_identical(vis$value$plots$joint$labels$title, "P1 x P2")
  expect_null(vis$value$plots$orth$labels$title)
  cv <- getLocusCor("P1", "P2", Hap, map, ploidy = m, Output = "cov", plot = TRUE)
  expect_s3_class(cv$plots$orth, "ggplot")
})

test_that("orth keeps the same loci in the additive and dominance blocks", {
  m <- 6
  # loci: 1 x 0 and 5 x 6 (dominance deviation does not segregate), 2 x 0, 3 x 3
  H1 <- rbind(c(1,1,1,1), c(0,1,1,1), c(0,1,0,1), c(0,1,0,0), c(0,1,0,0), c(0,0,0,0))
  H2 <- rbind(c(0,1,0,1), c(0,1,0,1), c(0,1,0,1), c(0,1,0,0), c(0,1,0,0), c(0,1,0,0))
  Hap <- as_haplo(H1, H2)
  map <- data.frame(chr = 1, pos = c(0, 10, 20, 30), id = colnames(Hap))
  cv <- getLocusCor("P1", "P2", Hap, map, ploidy = m, Output = "cov")
  p <- 4
  expect_equal(dim(cv$orth), c(2 * p, 2 * p))
  expect_identical(dimnames(cv$orth), dimnames(cv$joint))
  expect_identical(cv$keep, c(3L, 4L))
  # w is linear in x at loci 1 and 2: Var(w) = K^2 Var(x), deviation variance 0
  expect_equal(diag(cv$dd)[1:2], cv$K[1:2]^2 * diag(cv$aa)[1:2], ignore_attr = TRUE)
  expect_equal(unname(diag(cv$orth)[p + 1:2]), c(0, 0))
  # dominance block of orth = dseg; off-diagonal blocks = 0
  expect_equal(unname(cv$orth[p + 1:p, p + 1:p]), unname(cv$dseg))
  expect_true(all(cv$orth[1:p, p + 1:p] == 0))
  cr <- getLocusCor("P1", "P2", Hap, map, ploidy = m)
  expect_true(all(is.na(cr$orth[p + 1:2, ])))
  expect_false(anyNA(cr$orth[p + 3:4, p + 3:4]))
})
