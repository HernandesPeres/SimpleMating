# Bonk et al. (2016) matings, 16 markers 1 cM apart

s2v <- function(s) as.numeric(strsplit(gsub(" ", "", s), "")[[1]] == "A")
M1 <- list(rbind(s2v("AAAABBBBBBAAAABB"), s2v("AABBAAAABBAABBAA")),
           rbind(s2v("AAAAAAAAAABBBBBA"), s2v("BBBBAAABBBAAABBB")))
M2 <- list(rbind(s2v("AAAAAAAAAABBBBBA"), s2v("BBBBAAABBBAAABBB")),
           rbind(s2v("AABBBBBAAABBBAAA"), s2v("BBBBAAABBBBBABBB")))
pos <- (0:15) * 0.01
a <- c(1.0, -0.6, 0.8, 0.4, -0.5, 0.9, -0.2, 0.7, 0.3, -0.8, 0.6, 0.5, -0.4, 1.0, 0.2, -0.3)
d <- 0.5 * abs(a)

bonk_sigma <- function(Hs, Hd, pos) {
  p <- length(pos)
  th <- 0.5 * (1 - exp(-2 * abs(outer(pos, pos, "-"))))
  LD <- function(H) {
    het <- H[1, ] != H[2, ]; s <- ifelse(H[1, ] == 1, 1, -1)
    list(D = outer(het * s, het * s) * (1 - 2 * th) / 4, p = colMeans(H))
  }
  S <- LD(Hs); Dm <- LD(Hd)
  Saa <- S$D + Dm$D
  Sdd <- 16 * S$D * Dm$D + 4 * S$D * outer(1 - 2 * Dm$p, 1 - 2 * Dm$p) +
    4 * Dm$D * outer(1 - 2 * S$p, 1 - 2 * S$p)
  Sad <- 2 * S$D * matrix(1 - 2 * Dm$p, p, p, byrow = TRUE) +
    2 * Dm$D * matrix(1 - 2 * S$p, p, p, byrow = TRUE)
  list(Saa = Saa, Sad = Sad, Sdd = Sdd)
}

fam_var <- function(H1, H2, m) {
  Hap <- as_haplo(H1, H2)
  map <- data.frame(chr = 1, pos = pos * 100, id = colnames(Hap))
  K <- diag(2); dimnames(K) <- list(c("P1", "P2"), c("P1", "P2"))
  u <- quiet(getUsefAD(data.frame(P1 = "P1", P2 = "P2"), Hap, a * m / 2, d * (m / 2)^2,
                       K, map, ploidy = m))[[1]]
  u$Var_A + u$Var_D
}

test_that("diploid covariances match Bonk et al. (2016) closed forms", {
  for (M in list(M1, M2)) {
    b <- bonk_sigma(M[[1]], M[[2]], pos)
    Hap <- as_haplo(M[[1]], M[[2]])
    map <- data.frame(chr = 1, pos = pos * 100, id = colnames(Hap))
    cv <- getLocusCor("P1", "P2", Hap, map, ploidy = 2, Output = "cov")
    # Bonk codes x - 1 and 2w - 1
    expect_equal(unname(cv$aa), b$Saa, tolerance = 1e-12)
    expect_equal(unname(cv$ad), b$Sad / 2, tolerance = 1e-12)
    expect_equal(unname(cv$dd), b$Sdd / 4, tolerance = 1e-12)
  }
})

test_that("family variances of the worked example (diploid and tetraploid)", {
  expect_equal(round(fam_var(M1[[1]], M1[[2]], 2), 3), 1.477)
  expect_equal(round(fam_var(M2[[1]], M2[[2]], 2), 3), 3.513)
  expect_equal(round(fam_var(rbind(M1[[1]], M1[[2]]), rbind(M2[[1]], M2[[2]]), 4), 3), 10.000)
})
