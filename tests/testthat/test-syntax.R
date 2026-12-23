# The usefulness functions keep the syntax and the output of previous versions

data(generic_GenMap, package = "SimpleMating")
data(generic_Geno, package = "SimpleMating")
data(generic_Phasedgeno, package = "SimpleMating")
data(generic_MrkEffects, package = "SimpleMating")

Parents <- rownames(generic_Geno)[1:10]
plan <- quiet(planCross(TargetPop = Parents, MateDesign = "half"))
relMat <- (generic_Geno %*% t(generic_Geno)) / ncol(generic_Geno)
cols1 <- c("Cross.ID", "Parent1", "Parent2", "Mean", "Var_A", "sdA", "Var_D", "sdD", "Usefulness")
cols2 <- c("Parent1", "Parent2", "Y", "K")

test_that("getUsefAD keeps the call syntax and the output structure", {
  uP <- quiet(getUsefAD(MatePlan = plan, Markers = generic_Phasedgeno,
                        addEff = generic_MrkEffects[, 1], domEff = generic_MrkEffects[, 3],
                        Map.In = generic_GenMap, K = relMat, propSel = 0.05, Method = "Phased"))
  uN <- quiet(getUsefAD(MatePlan = plan, Markers = generic_Geno,
                        addEff = generic_MrkEffects[, 1], domEff = generic_MrkEffects[, 3],
                        Map.In = generic_GenMap, K = relMat, propSel = 0.05, Method = "NonPhased"))
  for (u in list(uP, uN)) {
    expect_type(u, "list")
    expect_length(u, 2)
    expect_identical(names(u[[1]]), cols1)
    expect_identical(names(u[[2]]), cols2)
    expect_equal(nrow(u[[1]]), nrow(plan))
    expect_false(is.unsorted(rev(u[[1]]$Usefulness)))
    expect_true(all(u[[1]]$Var_A >= 0 & u[[1]]$Var_D >= 0))
    expect_true(is.numeric(u[[1]]$Mean) && is.null(dim(u[[1]]$Mean)))
  }
  # the diploid mean is the same as getTGV
  tgv <- quiet(getTGV(MatePlan = plan, Markers = generic_Geno, addEff = generic_MrkEffects[, 1],
                      domEff = generic_MrkEffects[, 3], K = relMat))
  key <- function(a, b) paste(pmin(a, b), pmax(a, b))
  m1 <- uP[[1]]$Mean[match(key(tgv$Parent1, tgv$Parent2), key(uP[[1]]$Parent1, uP[[1]]$Parent2))]
  expect_equal(m1, round(as.numeric(tgv$Y), 5), tolerance = 1e-6)
  # usefulness = mean + i * sqrt(Var_A + Var_D)
  i <- dnorm(qnorm(1 - 0.05)) / 0.05
  expect_equal(uP[[1]]$Usefulness, uP[[1]]$Mean + i * sqrt(uP[[1]]$Var_A + uP[[1]]$Var_D), tolerance = 1e-4)
})

test_that("getUsefAD is invariant to the order of the markers", {
  set.seed(1); o <- sample(ncol(generic_Phasedgeno))
  u1 <- quiet(getUsefAD(plan, generic_Phasedgeno, generic_MrkEffects[, 1], generic_MrkEffects[, 3],
                        relMat, generic_GenMap))[[1]]
  u2 <- quiet(getUsefAD(plan, generic_Phasedgeno[, o], generic_MrkEffects[o, 1], generic_MrkEffects[o, 3],
                        relMat, generic_GenMap[o, ]))[[1]]
  u2 <- u2[match(u1$Cross.ID, u2$Cross.ID), ]
  expect_equal(u2$Var_A, u1$Var_A, tolerance = 1e-10)
  expect_equal(u2$Var_D, u1$Var_D, tolerance = 1e-10)
  expect_equal(u2$Mean, u1$Mean)
})

test_that("getUsefAD_mt keeps the call syntax and the output structure", {
  colsMt <- sub("^Mean$", "Total.gv", cols1)
  for (sc in c(TRUE, FALSE)) {
    u <- quiet(getUsefAD_mt(MatePlan = plan, Markers = generic_Phasedgeno,
                            addEff = generic_MrkEffects[, 1:2], domEff = generic_MrkEffects[, 3:4],
                            Map.In = generic_GenMap, K = relMat, propSel = 0.05,
                            Weights = c(0.8, 0.2), Scale = sc, Method = "Phased"))
    expect_identical(names(u[[1]]), colsMt)
    expect_identical(names(u[[2]]), cols2)
    expect_equal(nrow(u[[1]]), nrow(plan))
  }
  # one trait with weight 1 and no scaling == single-trait function
  u1 <- quiet(getUsefAD_mt(plan, generic_Phasedgeno, generic_MrkEffects[, c(1, 2)], generic_MrkEffects[, c(3, 4)],
                           relMat, generic_GenMap, Weights = c(1, 0), Scale = FALSE))[[1]]
  u0 <- quiet(getUsefAD(plan, generic_Phasedgeno, generic_MrkEffects[, 1], generic_MrkEffects[, 3],
                        relMat, generic_GenMap))[[1]]
  u1 <- u1[match(u0$Cross.ID, u1$Cross.ID), ]
  expect_equal(u1$Total.gv, u0$Mean)
  expect_equal(u1$Var_A, round(u0$Var_A, 5))
  expect_equal(u1$Usefulness, u0$Usefulness, tolerance = 1e-4)
  expect_error(quiet(getUsefAD_mt(plan, generic_Phasedgeno, generic_MrkEffects[, 1:2], generic_MrkEffects[, 3:4],
                                  relMat, generic_GenMap)), "Weights")
})

test_that("input checks", {
  expect_error(quiet(getUsefAD(plan, generic_Phasedgeno, generic_MrkEffects[, 1], generic_MrkEffects[, 3],
                               relMat, generic_GenMap, ploidy = 3)), "even")
  expect_error(quiet(getUsefAD(plan, generic_Phasedgeno, generic_MrkEffects[, 1], generic_MrkEffects[, 3],
                               relMat, generic_GenMap, ploidy = 4)), "haplotype rows")
  expect_error(quiet(getUsefAD(plan, generic_Geno, generic_MrkEffects[, 1], generic_MrkEffects[, 3],
                               relMat, generic_GenMap, Method = "Phased")), "0/1")
  expect_error(quiet(getUsefAD(plan, generic_Geno, generic_MrkEffects[, 1], generic_MrkEffects[, 3],
                               relMat, generic_GenMap, Method = "Other")), "Method")
})

test_that("ids with underscores are parsed by the last underscore", {
  H <- generic_Phasedgeno[1:4, 1:50]
  rownames(H) <- c("A_x_1", "A_x_2", "A_1", "A_2")         # 'A' is a prefix of 'A_x'
  map <- generic_GenMap[1:50, ]
  K <- diag(2); dimnames(K) <- list(c("A_x", "A"), c("A_x", "A"))
  u <- quiet(getUsefAD(data.frame(P1 = "A_x", P2 = "A"), H, generic_MrkEffects[1:50, 1],
                       generic_MrkEffects[1:50, 3], K, map))[[1]]
  cv <- getLocusCor("A_x", "A", H, map, Output = "cov")
  a <- generic_MrkEffects[1:50, 1]; d <- generic_MrkEffects[1:50, 3]
  as <- a + cv$K * d
  expect_equal(u$Var_A, drop(as %*% cv$aa %*% as), tolerance = 1e-10)
  expect_equal(u$Var_D, drop(d %*% cv$dseg %*% d), tolerance = 1e-10)
})
