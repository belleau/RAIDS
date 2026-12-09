### Unit tests for ancestryAnalysis_internal.R functions

library(RAIDS)
library(withr)
library(gdsfmt)


#############################################################################
### Tests specificSNVColKeep() results
#############################################################################

context("specificSNVColKeep() results")


test_that("specificSNVColKeep() must return the same object when specificSNV is NULL", {

    pRAIDS <- RAIDSparam(fileReferenceGDS=test_path("fixtures",
                                                    "1KG_Test.gds"))

    result <- RAIDS:::specificSNVColKeep(pRAIDS)

    expect_identical(result, pRAIDS)
})


test_that("specificSNVColKeep() must return the reference index of each SNV", {

    fileRef <- system.file("extdata/tests/ex1_good_small_1KG.gds",
                                package="RAIDS")

    gdsRef <- openfn.gds(fileRef)
    snpChr <- read.gdsn(index.gdsn(gdsRef, "snp.chromosome"))
    snpPos <- read.gdsn(index.gdsn(gdsRef, "snp.position"))
    closefn.gds(gdsRef)

    set.seed(4235)
    selected <- sample(seq_along(snpPos), 100)

    ## The last 10 positions are not in the Reference GDS
    df <- data.frame(snp.chromosome=c(snpChr[selected], rep(1, 10)),
                        snp.position=c(snpPos[selected],
                                        1987486 + 10 + seq_len(10)))

    pRAIDS <- RAIDSparam(fileReferenceGDS=fileRef, specificSNV=df)

    result <- specificSNV(RAIDS:::specificSNVColKeep(pRAIDS))

    expect_true("snvKeep" %in% colnames(result))
    expect_equal(nrow(result), 110)
    expect_equal(result$snvKeep, c(selected, rep(-1L, 10)))
    expect_true(noOpenGDS())
})


test_that("specificSNVColKeep() must return the index in the snp.KeepDefault SNVs", {

    fileRef <- local_reference_copy()

    gdsRef <- openfn.gds(fileRef, readonly=FALSE)
    snpChr <- read.gdsn(index.gdsn(gdsRef, "snp.chromosome"))
    snpPos <- read.gdsn(index.gdsn(gdsRef, "snp.position"))
    keep <- seq(1, length(snpPos), by=2)
    add.gdsn(gdsRef, "snp.KeepDefault", keep)
    closefn.gds(gdsRef)

    ## Positions 1, 5, 10 and 20 in the kept SNVs
    ## The last one is not in the kept SNVs
    selected <- c(keep[c(1, 5, 10, 20)], 2)
    df <- data.frame(snp.chromosome=snpChr[selected],
                        snp.position=snpPos[selected])

    pRAIDS <- RAIDSparam(fileReferenceGDS=fileRef, specificSNV=df)

    result <- specificSNV(RAIDS:::specificSNVColKeep(pRAIDS))

    expect_equal(result$snvKeep, c(1L, 5L, 10L, 20L, -1L))
    expect_true(noOpenGDS())
})


test_that("specificSNVColKeep() must accept chromosomes with the 'chr' prefix", {

    fileRef <- system.file("extdata/tests/ex1_good_small_1KG.gds",
                                package="RAIDS")

    gdsRef <- openfn.gds(fileRef)
    snpChr <- read.gdsn(index.gdsn(gdsRef, "snp.chromosome"))
    snpPos <- read.gdsn(index.gdsn(gdsRef, "snp.position"))
    closefn.gds(gdsRef)

    selected <- c(12, 3456, 7890)
    df <- data.frame(snp.chromosome=paste0("chr", snpChr[selected]),
                        snp.position=snpPos[selected])

    pRAIDS <- RAIDSparam(fileReferenceGDS=fileRef, specificSNV=df)

    result <- specificSNV(RAIDS:::specificSNVColKeep(pRAIDS))

    expect_equal(result$snvKeep, selected)
    expect_equal(result$snp.chromosome, snpChr[selected])
})


test_that("specificSNVColKeep() must remove the duplicated SNVs", {

    fileRef <- system.file("extdata/tests/ex1_good_small_1KG.gds",
                                package="RAIDS")

    gdsRef <- openfn.gds(fileRef)
    snpChr <- read.gdsn(index.gdsn(gdsRef, "snp.chromosome"))
    snpPos <- read.gdsn(index.gdsn(gdsRef, "snp.position"))
    closefn.gds(gdsRef)

    selected <- c(100, 200, 100, 300, 200)
    df <- data.frame(snp.chromosome=snpChr[selected],
                        snp.position=snpPos[selected])

    pRAIDS <- RAIDSparam(fileReferenceGDS=fileRef, specificSNV=df)

    result <- specificSNV(RAIDS:::specificSNVColKeep(pRAIDS))

    expect_equal(nrow(result), 3)
    expect_equal(result$snvKeep, c(100L, 200L, 300L))
})


test_that("specificSNVColKeep() must not change an existing snvKeep column", {

    fileRef <- system.file("extdata/tests/ex1_good_small_1KG.gds",
                                package="RAIDS")

    df <- data.frame(snp.chromosome=c(1, 1), snp.position=c(10, 20),
                        snvKeep=c(5L, 8L))

    pRAIDS <- RAIDSparam(fileReferenceGDS=fileRef, specificSNV=df)

    result <- RAIDS:::specificSNVColKeep(pRAIDS)

    expect_identical(result, pRAIDS)
})


#############################################################################
### Tests syntheticJSD() results
#############################################################################

context("syntheticJSD() results")


## Create the syntheticQ data.frame used by syntheticJSD()
## Each row is a synthetic profile with the admixture proportions
## of the synthetic profile (ag), of its origin (.p) and of the
## ground truth (.gs)
makeSyntheticQ <- function(nbRow, ag) {
    randomProp <- function() {
        m <- matrix(runif(nbRow * length(ag)), nrow=nbRow)
        return(m / rowSums(m))
    }
    res <- data.frame(randomProp(), randomProp(), randomProp())
    colnames(res) <- c(ag, paste0(ag, ".p"), paste0(ag, ".gs"))
    return(res)
}


test_that("syntheticJSD() must return the JSD between each pair of proportions", {

    fileRef <- system.file("extdata/tests/ex1_good_small_1KG.gds",
                                package="RAIDS")
    pRAIDS <- RAIDSparam(fileReferenceGDS=fileRef)

    ag <- c("agEUR", "agEAS", "agAMR", "agAFR", "agSAS")

    set.seed(312)
    syntheticQ <- makeSyntheticQ(nbRow=4, ag=ag)

    result <- quietly(RAIDS:::syntheticJSD(syntheticQ=syntheticQ,
                                            pRAIDS=pRAIDS))

    pairJSD <- function(a, b) {
        vapply(seq_len(nrow(a)), function(i) {
            unname(philentropy::JSD(rbind(a[i, ], b[i, ]), unit="log2"))
        }, numeric(1))
    }
    qSyn <- as.matrix(syntheticQ[, ag])
    qPos <- as.matrix(syntheticQ[, paste0(ag, ".p")])
    qGs <- as.matrix(syntheticQ[, paste0(ag, ".gs")])

    expect_equal(result[, colnames(syntheticQ)], syntheticQ)
    expect_equal(result$JSDSynVsPos, pairJSD(qSyn, qPos))
    expect_equal(result$JSDPosVsGs, pairJSD(qPos, qGs))
    expect_equal(result$JSDSynVsGs, pairJSD(qSyn, qGs))
    expect_true(noOpenGDS())
})


test_that("syntheticJSD() must return an error when there is only one synthetic profile", {

    fileRef <- system.file("extdata/tests/ex1_good_small_1KG.gds",
                                package="RAIDS")
    pRAIDS <- RAIDSparam(fileReferenceGDS=fileRef)

    ag <- c("agEUR", "agEAS", "agAMR", "agAFR", "agSAS")

    set.seed(312)
    syntheticQ <- makeSyntheticQ(nbRow=1, ag=ag)

    expect_error(RAIDS:::syntheticJSD(syntheticQ=syntheticQ, pRAIDS=pRAIDS),
        "Can't run syntheticJSD with only one synthetic data.", fixed=TRUE)
    expect_true(noOpenGDS())
})


#############################################################################
### Tests computePmatrix() results
#############################################################################

context("computePmatrix() results")


test_that("computePmatrix() must create the P matrix files", {

    pRAIDS <- local_admixture_pRAIDS()
    pathOut <- withr::local_tempdir()

    result <- quietly(RAIDS:::computePmatrix(pathOut=pathOut, pRAIDS=pRAIDS))

    ## The demo has 2 groups of synthetic profiles
    expect_equal(result, c(1L, 2L))
    expect_setequal(list.files(file.path(pathOut, "matP")),
                    c("ex1.P.in", "ex1.syn.1.P.in", "ex1.syn.2.P.in"))

    ## One row per pruned SNV and one column per ancestry group
    matP <- read.table(file.path(pathOut, "matP", "ex1.P.in"))
    expect_equal(dim(matP), c(61, 5))
    expect_true(all(matP >= 0 & matP <= 1))
    expect_true(noOpenGDS())
})


#############################################################################
### Tests skfrGreedyLDPrune() results
#############################################################################

context("skfrGreedyLDPrune() results")


test_that("skfrGreedyLDPrune() C++ kernel must match the R loop", {

    set.seed(12)
    nS <- 60
    nP <- 300
    ## blocks of correlated SNVs on 3 chromosomes
    base <- matrix(rbinom(nS * 30, 2, 0.4), nS, 30)
    G <- base[, rep(seq_len(30), each=10)]
    flip <- matrix(runif(nS * nP) < 0.15, nS, nP)
    G[flip] <- rbinom(sum(flip), 2, 0.4)
    Z <- RAIDS:::skfrImputeAndScale(G)
    chr <- rep(c(1, 2, 3), each=100)
    pos <- as.numeric(rep(seq_len(100), 3) * 20000 + sample(0:999, nP, TRUE))
    priority <- runif(nP)

    for (r2 in c(0.1, 0.5, 0.8)) {
        for (win in c(50, 500, 5000)) {
            cpp <- RAIDS:::skfrGreedyLDPrune(Z, chr, pos, r2, win)
            rl  <- RAIDS:::skfrGreedyLDPrune(Z, chr, pos, r2, win,
                                             useCpp=FALSE)
            expect_identical(cpp, rl)
            cpp <- RAIDS:::skfrGreedyLDPrune(Z, chr, pos, r2, win, priority)
            rl  <- RAIDS:::skfrGreedyLDPrune(Z, chr, pos, r2, win, priority,
                                             useCpp=FALSE)
            expect_identical(cpp, rl)
        }
    }
    expect_true(any(!cpp))
})


#############################################################################
### Tests runSKFRSelection() results
#############################################################################

context("runSKFRSelection() results")


test_that("runSKFRSelection() must not depend on chunkSize", {

    set.seed(7)
    pops <- rep(c("AFR", "AMR", "EAS", "EUR", "SAS"), each=25)
    nB <- 120
    base <- runif(nB, 0.05, 0.95)
    f <- sapply(seq_len(5), function(i)
                pmin(pmax(base + rnorm(nB, 0, 0.15), 0.02), 0.98))
    G0 <- sapply(seq_len(nB), function(j)
                rbinom(length(pops), 2, f[j, match(pops, unique(pops))]))
    G <- G0[, rep(seq_len(nB), each=5)]
    flip <- matrix(runif(length(G)) < 0.1, nrow(G))
    G[flip] <- rbinom(sum(flip), 2, 0.5)
    G[matrix(runif(length(G)) < 0.01, nrow(G))] <- 3L
    nP <- ncol(G)
    chr <- rep(c(1, 2), each=nP / 2)
    pos <- unlist(lapply(1:2, function(i) sort(sample(1e5:3e7, nP / 2))))
    args <- list(G=G, snpId=paste0("s", seq_len(nP)), chr=chr, pos=pos,
                 cM=pos / 1e6, popLab=pops, k=5L, s=200L, nInit=3L,
                 pruneR2=0.5)

    res <- lapply(c(1e6, 41, 1), function(cs) {
        set.seed(1)
        do.call(RAIDS:::runSKFRSelection, c(args, list(chunkSize=cs)))
    })
    resPre <- lapply(c(1e6, 41), function(cs) {
        set.seed(1)
        do.call(RAIDS:::runSKFRSelection,
                c(args, list(chunkSize=cs, prefilter=150L)))
    })

    expect_true(length(res[[1]]) > 0)
    expect_identical(res[[1]], res[[2]])
    expect_identical(res[[1]], res[[3]])
    expect_identical(resPre[[1]], resPre[[2]])
    expect_error(do.call(RAIDS:::runSKFRSelection,
                            c(args, list(chunkSize=0))),
                    "chunkSize must be a single positive number")
})


test_that("runSKFRSelection() with pruneWinCM must match pruneWinKb on a linear map", {

    set.seed(7)
    pops <- rep(c("AFR", "AMR", "EAS", "EUR", "SAS"), each=25)
    nB <- 120
    base <- runif(nB, 0.05, 0.95)
    f <- sapply(seq_len(5), function(i)
                pmin(pmax(base + rnorm(nB, 0, 0.15), 0.02), 0.98))
    G0 <- sapply(seq_len(nB), function(j)
                rbinom(length(pops), 2, f[j, match(pops, unique(pops))]))
    G <- G0[, rep(seq_len(nB), each=5)]
    flip <- matrix(runif(length(G)) < 0.1, nrow(G))
    G[flip] <- rbinom(sum(flip), 2, 0.5)
    nP <- ncol(G)
    chr <- rep(c(1, 2), each=nP / 2)
    pos <- unlist(lapply(1:2, function(i) sort(sample(1e5:3e7, nP / 2))))
    args <- list(G=G, snpId=paste0("s", seq_len(nP)), chr=chr, pos=pos,
                 cM=pos / 1e6, popLab=pops, k=5L, s=200L, nInit=3L,
                 pruneR2=0.5)

    ## 1 cM = 1 Mb: a 0.5 cM window is the 500 kb window
    set.seed(1)
    resKb <- do.call(RAIDS:::runSKFRSelection, args)
    set.seed(1)
    resCM <- do.call(RAIDS:::runSKFRSelection, c(args, list(pruneWinCM=0.5)))
    expect_true(length(resKb) > 0)
    expect_identical(resCM, resKb)

    ## 1 cM = 10 Mb: a 0.5 cM window is a 5000 kb light pruning window
    ## (the bins change too, so only the light pruning counts are compared)
    args10 <- args
    args10$cM <- pos / 1e7
    expect_message(do.call(RAIDS:::runSKFRSelection,
                    c(args10, list(pruneWinCM=0.5, verbose=TRUE))),
                    "window 0.5 cM")
    expect_message(do.call(RAIDS:::runSKFRSelection,
                    c(args10, list(pruneWinKb=5000, verbose=TRUE))),
                    "window 5000 kb")
    lightKept <- function(a) {
        m <- character(0)
        withCallingHandlers(do.call(RAIDS:::runSKFRSelection,
                                    c(a, list(verbose=TRUE))),
            message=function(x) {
                m <<- c(m, conditionMessage(x))
                invokeRestart("muffleMessage")
            })
        as.integer(sub(".*: ([0-9]+) SNPs kept\n?$", "\\1",
                       grep("^Light pruning", m, value=TRUE)))
    }
    expect_identical(lightKept(c(args10, list(pruneWinCM=0.5))),
                     lightKept(c(args10, list(pruneWinKb=5000))))

    expect_error(do.call(RAIDS:::runSKFRSelection,
                            c(args, list(pruneWinCM=0))),
                    "pruneWinCM must be NA or a single positive number")
})


test_that("runSKFRSelection() with pruneWinCM must not depend on chunkSize", {

    set.seed(11)
    pops <- rep(c("AFR", "EAS", "EUR"), each=30)
    nB <- 80
    base <- runif(nB, 0.05, 0.95)
    f <- sapply(seq_len(3), function(i)
                pmin(pmax(base + rnorm(nB, 0, 0.15), 0.02), 0.98))
    G0 <- sapply(seq_len(nB), function(j)
                rbinom(length(pops), 2, f[j, match(pops, unique(pops))]))
    G <- G0[, rep(seq_len(nB), each=5)]
    flip <- matrix(runif(length(G)) < 0.1, nrow(G))
    G[flip] <- rbinom(sum(flip), 2, 0.5)
    G[matrix(runif(length(G)) < 0.01, nrow(G))] <- 3L
    nP <- ncol(G)
    chr <- rep(c(1, 2), each=nP / 2)
    pos <- unlist(lapply(1:2, function(i) sort(sample(1e5:3e7, nP / 2))))
    ## non-linear map with a few local inversions of the cM order
    cM <- (pos / 1e6)^1.3 / 10 + rnorm(nP, 0, 0.01)
    args <- list(G=G, snpId=paste0("s", seq_len(nP)), chr=chr, pos=pos,
                 cM=cM, popLab=pops, k=3L, s=150L, nInit=3L,
                 pruneR2=0.5, pruneWinCM=0.5)

    res <- lapply(c(1e6, 37, 1), function(cs) {
        set.seed(1)
        do.call(RAIDS:::runSKFRSelection, c(args, list(chunkSize=cs)))
    })
    expect_true(length(res[[1]]) > 0)
    expect_identical(res[[1]], res[[2]])
    expect_identical(res[[1]], res[[3]])
})


#############################################################################
### Tests skfrGDSGenoReader() and skfrReadByIndex() results
#############################################################################

context("skfrGDSGenoReader() results")


test_that("skfrGDSGenoReader() must return the genotypes of snpgdsGetGeno()", {

    local_close_all_gds()

    gds <- SNPRelate::snpgdsOpen(system.file("extdata/tests",
                        "ex1_good_small_1KG.gds", package="RAIDS"))
    withr::defer(SNPRelate::snpgdsClose(gds))
    snpId <- read.gdsn(index.gdsn(gds, "snp.id"))
    sampleId <- read.gdsn(index.gdsn(gds, "sample.id"))

    set.seed(2)
    index <- sort(sample(length(snpId), 300))
    sampleSel <- rep(c(TRUE, FALSE, TRUE), length.out=length(sampleId))
    reader <- RAIDS:::skfrGDSGenoReader(gds, index, sampleSel)

    j <- c(250L, 3L, 120L, 4L, 299L)
    expected <- SNPRelate::snpgdsGetGeno(gds, sample.id=sampleId[sampleSel],
                        snp.id=snpId[index[j]], snpfirstdim=FALSE,
                        verbose=FALSE)
    expected <- expected[, match(snpId[index[j]], snpId[sort(index[j])])]
    expected[is.na(expected)] <- 3L

    expect_equal(dim(reader(j)), c(sum(sampleSel), length(j)))
    expect_equal(unname(reader(j)), unname(expected))
    ## a single SNV must still be returned as a samples x 1 matrix
    expect_equal(dim(reader(3L)), c(sum(sampleSel), 1L))
    expect_equal(as.vector(reader(3L)), as.vector(expected[, 2]))
})


test_that("skfrReadByIndex() must return the values in the order of index", {

    local_close_all_gds()

    gds <- openfn.gds(system.file("extdata/tests", "ex1_good_small_1KG.gds",
                                    package="RAIDS"))
    withr::defer(closefn.gds(gds))
    pos <- read.gdsn(index.gdsn(gds, "snp.position"))
    index <- c(500L, 2L, 10999L, 37L)

    expect_equal(RAIDS:::skfrReadByIndex(index.gdsn(gds, "snp.position"),
                                            index, length(pos)), pos[index])
})
