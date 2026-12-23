# getTGV: exact cross mean for any even ploidy

tgv_setup <- function(Dos) {
  ids <- rownames(Dos)
  K <- diag(length(ids)); dimnames(K) <- list(ids, ids)
  list(K = K, plan = data.frame(Parent1 = ids[1], Parent2 = ids[2]))
}

test_that("diploid getTGV equals Falconer's formula", {
  set.seed(5)
  p <- 50
  Dos <- matrix(sample(0:2, 3 * p, TRUE), 3, p, dimnames = list(c("A", "B", "C"), NULL))
  a <- rnorm(p); d <- rnorm(p)
  K <- diag(3); dimnames(K) <- list(rownames(Dos), rownames(Dos))
  plan <- data.frame(Parent1 = c("A", "A", "B"), Parent2 = c("B", "C", "C"))
  tg <- quiet(getTGV(plan, Dos, a, d, K))
  falc <- function(i, j) { p1 <- Dos[i, ] / 2; p2 <- Dos[j, ] / 2; sum(a * (p1 + p2 - 1) + d * (p1 + p2 - 2 * p1 * p2)) }
  ref <- mapply(falc, tg$Parent1, tg$Parent2)
  expect_equal(tg$Y, round(unname(ref), 5))
  expect_true(is.numeric(tg$Y) && is.null(dim(tg$Y)))
})

test_that("tetraploid duplex x duplex dominance mean is 5/6, not 1/2", {
  Dos <- matrix(2, 2, 1, dimnames = list(c("A", "B"), "s1"))
  s <- tgv_setup(Dos)
  tg <- quiet(getTGV(s$plan, Dos, addEff = 0, domEff = 1, K = s$K, ploidy = 4))
  expect_equal(tg$Y, round(5 / 6, 5))
})

test_that("getTGV equals the exact enumeration mean and getUsefAD for m = 4, 6", {
  set.seed(21)
  for (m in c(4, 6)) {
    p <- 3
    H1 <- matrix(rbinom(m * p, 1, 0.5), m); H2 <- matrix(rbinom(m * p, 1, 0.5), m)
    pos <- sort(runif(p, 0, 0.3))
    ex <- exact_cross(H1, H2, pos)
    addEff <- rnorm(p); domEff <- rnorm(p)
    a <- addEff * 2 / m; d <- domEff * (2 / m)^2
    G <- drop(ex$X %*% a + (ex$X * (m - ex$X)) %*% d)
    muUser <- sum(G * ex$P) - sum(addEff)
    Dos <- rbind(P1 = colSums(H1), P2 = colSums(H2))
    s <- tgv_setup(Dos)
    tg <- quiet(getTGV(s$plan, Dos, addEff, domEff, s$K, ploidy = m))
    expect_equal(tg$Y, round(muUser, 5), tolerance = 1e-8)
    Hap <- as_haplo(H1, H2)
    map <- data.frame(chr = 1, pos = pos * 100, id = colnames(Hap))
    u <- quiet(getUsefAD(s$plan, Hap, addEff, domEff, s$K, map, ploidy = m))[[1]]
    expect_equal(tg$Y, u$Mean)
  }
})

test_that("getTGV input checks", {
  Dos <- matrix(c(0, 4, 2, 3), 2, 2, dimnames = list(c("A", "B"), NULL))
  s <- tgv_setup(Dos)
  expect_error(quiet(getTGV(s$plan, Dos, c(1, 1), c(1, 1), s$K, ploidy = 3)), "even")
  expect_error(quiet(getTGV(s$plan, Dos, c(1, 1), c(1, 1), s$K, ploidy = 2)), "dosages")
})
