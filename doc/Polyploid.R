## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  eval = requireNamespace("AlphaSimR", quietly = TRUE)
)


## -----------------------------------------------------------------------------
library(SimpleMating)
library(AlphaSimR)

founders <- runMacs(nInd = 500, nChr = 3, segSites = 300, ploidy = 6)
SP <- SimParam$new(founders)
SP$addTraitAD(nQtlPerChr = 300, mean = 10, var = 1, meanDD = 0.3, varDD = 0.2)

refPop  <- newPop(founders)   # reference population (500 individuals)
parents <- refPop[1:100]      # 100 candidate parents


## -----------------------------------------------------------------------------
Haplo  <- pullQtlHaplo(parents)   # 600 x 900 (100 parents x 6 homologs)
Dosage <- pullQtlGeno(parents)    # 100 x 900, values 0 to 6

qtlMap <- getQtlMap(trait = 1)
Map.In <- data.frame(chr = qtlMap$chr,
                     pos = qtlMap$pos * 100,   # Morgan -> cM
                     id  = qtlMap$id)

addEff <- SP$traits[[1]]@addEff
domEff <- SP$traits[[1]]@domEff

Z <- scale(Dosage, scale = FALSE)
K <- tcrossprod(Z) / ncol(Z)

Haplo[1:7, 1:5]
head(Map.In, 3)
all(colnames(Haplo) == Map.In$id)   # markers in the same order


## -----------------------------------------------------------------------------
plan <- planCross(TargetPop = parents@id, MateDesign = "half")

usef <- getUsefAD(MatePlan = plan,
                  Markers = Haplo,
                  addEff = addEff,
                  domEff = domEff,
                  K = K,
                  Map.In = Map.In,
                  propSel = 0.05,
                  Method = "Phased",
                  ploidy = 6,
                  display_progress = FALSE)

head(usef[[1]], 10)


## -----------------------------------------------------------------------------
DosRef <- pullQtlGeno(refPop)   # 500 x 900, same markers as Dosage

usefLD <- getUsefAD(MatePlan = plan,
                    Markers = Dosage,
                    addEff = addEff,
                    domEff = domEff,
                    K = K,
                    Map.In = Map.In,
                    Method = "NonPhased",
                    ploidy = 6,
                    ldMat = DosRef,
                    display_progress = FALSE)

usefNoLD <- getUsefAD(MatePlan = plan, Markers = Dosage, addEff = addEff,
                      domEff = domEff, K = K, Map.In = Map.In,
                      Method = "NonPhased", ploidy = 6, ldMat = 0,
                      display_progress = FALSE)

head(usefLD[[1]], 5)


## -----------------------------------------------------------------------------
ids <- usef[[1]]$Cross.ID
pick <- function(u, col) u[[1]][match(ids, u[[1]]$Cross.ID), col]

data.frame(ldMat = c("DosRef (with LD)", "0 (no LD)"),
           cor_Var_A = c(cor(pick(usef, "Var_A"), pick(usefLD, "Var_A")),
                         cor(pick(usef, "Var_A"), pick(usefNoLD, "Var_A"))),
           cor_Usefulness = c(cor(pick(usef, "Usefulness"), pick(usefLD, "Usefulness")),
                              cor(pick(usef, "Usefulness"), pick(usefNoLD, "Usefulness"))))


## ----locus-cor, fig.width = 5.5, fig.height = 9.5, fig.alt = "Heatmaps of the correlation between 30 segregating loci of chromosome 1 in the progeny of the best cross: joint additive and dominance matrix (top) and orthogonal matrix (bottom)."----
best <- usef[[1]][1, ]   # cross with the highest usefulness

# first 30 loci that segregate in this cross (heterozygous in a parent)
het  <- Dosage[best$Parent1, ] %% 6 != 0 | Dosage[best$Parent2, ] %% 6 != 0
loci <- Map.In$id[het][1:30]

lc <- getLocusCor(Parent1 = best$Parent1,
                  Parent2 = best$Parent2,
                  Markers = Haplo,
                  Map.In = Map.In,
                  ploidy = 6,
                  Loci = loci,
                  plot = TRUE)

