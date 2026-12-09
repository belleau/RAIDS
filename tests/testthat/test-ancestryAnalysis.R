### Unit tests for ancestryAnalysis.R functions

library(RAIDS)
library(withr)
library(gdsfmt)


#############################################################################
### Tests pruningProfile2() results
#############################################################################

context("pruningProfile2() results")


## Create a RAIDSparam object with a Profile GDS file that has not been pruned
## The Profile GDS file is copied in a temporary directory
local_pruning_pRAIDS <- function(specificSNV=NULL, env=parent.frame()) {
    pathProfile <- withr::local_tempdir(.local_envir=env)

    file.copy(system.file("extdata/tests/ex1_demo.gds", package="RAIDS"),
                file.path(pathProfile, "ex1.gds"))

    ped <- data.frame(Name.ID="ex1", Case.ID="Patient_h11",
                        Diagnosis="Cancer", Sample.Type="Primary Tumor",
                        Source="Databank B", row.names="ex1",
                        stringsAsFactors=FALSE)

    studyDF <- data.frame(study.id="MYDATA", study.desc="Description",
                            study.platform="PLATFORM", stringsAsFactors=FALSE)

    fileRef <- system.file("extdata/tests/ex1_good_small_1KG.gds",
                                package="RAIDS")

    return(RAIDSparam(studyDF=studyDF, pedStudy=ped,
                        pathProfileGDS=pathProfile, fileReferenceGDS=fileRef,
                        specificSNV=specificSNV))
}


## Return the information about the SNVs genotyped (or not) in the profile
getGenotypedSNV <- function(genotyped=TRUE) {
    gdsProfile <- openfn.gds(system.file("extdata/tests/ex1_demo.gds",
                                            package="RAIDS"))
    geno <- read.gdsn(index.gdsn(gdsProfile, "geno.ref"))
    closefn.gds(gdsProfile)

    gdsRef <- openfn.gds(system.file("extdata/tests/ex1_good_small_1KG.gds",
                                        package="RAIDS"))
    snpInfo <- data.frame(
        snp.id=read.gdsn(index.gdsn(gdsRef, "snp.id")),
        snp.chromosome=read.gdsn(index.gdsn(gdsRef, "snp.chromosome")),
        snp.position=read.gdsn(index.gdsn(gdsRef, "snp.position")),
        stringsAsFactors=FALSE)
    closefn.gds(gdsRef)

    if (genotyped) {
        return(snpInfo[which(geno != 3), ])
    }
    return(snpInfo[which(geno == 3), ])
}

## Return the pruned SNVs saved in the Profile GDS file
getPruned <- function(pRAIDS) {
    gdsProfile <- openfn.gds(file.path(pathProfileGDS(pRAIDS), "ex1.gds"))
    pruned <- read.gdsn(index.gdsn(gdsProfile, "pruned.study"))
    closefn.gds(gdsProfile)
    return(pruned)
}


test_that("pruningProfile2() must keep only specific SNVs when snvKeep is already computed", {

    set.seed(1)
    snpInfo <- getGenotypedSNV()
    specific <- snpInfo[sort(sample(seq_len(nrow(snpInfo)), 50)), ]

    pRAIDS <- local_pruning_pRAIDS(specificSNV=specific[,
                                        c("snp.chromosome", "snp.position")])
    pRAIDS <- RAIDS:::specificSNVColKeep(pRAIDS)

    result <- quietly(pruningProfile2(pRAIDS))
    pruned <- getPruned(pRAIDS)

    expect_s4_class(result, "RAIDSparam")
    expect_true(length(pruned) > 0)
    expect_true(all(pruned %in% specific$snp.id))
    expect_true(noOpenGDS())
})


test_that("pruningProfile2() must compute snvKeep and keep only specific SNVs", {

    local_close_all_gds()

    set.seed(1)
    snpInfo <- getGenotypedSNV()
    specific <- snpInfo[sort(sample(seq_len(nrow(snpInfo)), 50)), ]

    pRAIDS <- local_pruning_pRAIDS(specificSNV=specific[,
                                        c("snp.chromosome", "snp.position")])

    result <- quietly(pruningProfile2(pRAIDS))
    pruned <- getPruned(pRAIDS)

    expect_true("snvKeep" %in% colnames(specificSNV(result)))
    expect_true(length(pruned) > 0)
    expect_true(all(pruned %in% specific$snp.id))
    expect_true(noOpenGDS())
})


test_that("pruningProfile2() must return an error when no specific SNV is genotyped", {

    local_close_all_gds()

    snpInfo <- getGenotypedSNV(genotyped=FALSE)

    pRAIDS <- local_pruning_pRAIDS(specificSNV=snpInfo[seq_len(5),
                                        c("snp.chromosome", "snp.position")])
    pRAIDS <- RAIDS:::specificSNVColKeep(pRAIDS)

    expect_error(quietly(pruningProfile2(pRAIDS)),
        "In pruningSample, the sample ex1 doesn't have SNPs after filters",
        fixed=TRUE)
    expect_true(noOpenGDS())
})


#############################################################################
### Tests pruningSKFR() results
#############################################################################

context("pruningSKFR() results")


test_that("pruningSKFR() must save a subset of the genotyped SNVs", {

    local_close_all_gds()

    pRAIDS <- local_pruning_pRAIDS()

    set.seed(121)
    result <- quietly(pruningSKFR(pRAIDS, s=500L, nInit=5L))
    pruned <- getPruned(pRAIDS)

    expect_s4_class(result, "RAIDSparam")
    expect_true(length(pruned) > 0)
    expect_true(all(pruned %in% getGenotypedSNV()$snp.id))
    expect_true(noOpenGDS())
})


test_that("pruningSKFR() must only keep SNVs present in the genetic map", {

    local_close_all_gds()

    snpInfo <- getGenotypedSNV()
    mapCM <- snpInfo[seq(1, nrow(snpInfo), by=2), ]
    mapCM$cM <- mapCM$snp.position / 1e6

    pRAIDS <- local_pruning_pRAIDS()

    set.seed(121)
    result <- quietly(pruningSKFR(pRAIDS, mapCM=mapCM, s=500L, nInit=5L))
    pruned <- getPruned(pRAIDS)

    expect_true(length(pruned) > 0)
    expect_true(all(pruned %in% mapCM$snp.id))
    expect_true(noOpenGDS())
})


test_that("pruningSKFR() must give the same SNVs when the user sets the same seed", {

    local_close_all_gds()

    pRAIDS <- local_pruning_pRAIDS()

    set.seed(3)
    quietly(pruningSKFR(pRAIDS, s=500L, nInit=5L))
    pruned1 <- getPruned(pRAIDS)
    after1 <- runif(1)

    set.seed(3)
    quietly(pruningSKFR(pRAIDS, s=500L, nInit=5L))
    pruned2 <- getPruned(pRAIDS)
    after2 <- runif(1)

    expect_identical(pruned1, pruned2)
    expect_identical(after1, after2)

    ## the function must not reset the seed: with another user seed, the
    ## random stream after the call must differ
    set.seed(4)
    quietly(pruningSKFR(pRAIDS, s=500L, nInit=5L))
    after3 <- runif(1)
    expect_false(identical(after1, after3))
    expect_true(noOpenGDS())
})


## Copy the test Reference GDS file and add a "gmap.1kg.sp" folder where
## only the SNVs with an even index have a genetic position
local_reference_with_gmap <- function(env=parent.frame()) {
    pathRef <- withr::local_tempdir(.local_envir=env)
    fileRef <- file.path(pathRef, "ref_gmap.gds")
    file.copy(system.file("extdata/tests/ex1_good_small_1KG.gds",
                            package="RAIDS"), fileRef)
    gds <- openfn.gds(fileRef, readonly=FALSE)
    pos <- read.gdsn(index.gdsn(gds, "snp.position"))
    cM <- pos / 1e6
    cM[seq(1, length(cM), by=2)] <- NA
    folder <- addfolder.gdsn(gds, "gmap.1kg.sp")
    add.gdsn(folder, "cM_EUR", val=cM, storage="float64",
                compress="LZMA_RA", closezip=TRUE)
    add.gdsn(folder, "cM_AFR", val=cM * 1.1, storage="float64",
                compress="LZMA_RA", closezip=TRUE)
    closefn.gds(gds)
    return(list(file=fileRef, withCM=getRefSnpIds(fileRef)[!is.na(cM)]))
}

getRefSnpIds <- function(fileRef) {
    gds <- openfn.gds(fileRef)
    on.exit(closefn.gds(gds))
    return(read.gdsn(index.gdsn(gds, "snp.id")))
}


test_that("pruningSKFR() must only keep SNVs with a cM in gmap.1kg.sp", {

    local_close_all_gds()

    ref <- local_reference_with_gmap()
    pRAIDS <- local_pruning_pRAIDS()
    fileReferenceGDS(pRAIDS) <- ref$file

    set.seed(121)
    result <- quietly(pruningSKFR(pRAIDS, s=500L, nInit=5L))
    pruned <- getPruned(pRAIDS)

    expect_true(length(pruned) > 0)
    expect_true(all(pruned %in% ref$withCM))
    expect_true(noOpenGDS())
})


test_that("pruningSKFR() must read the requested cmField from gmap.1kg.sp", {

    local_close_all_gds()

    ref <- local_reference_with_gmap()
    pRAIDS <- local_pruning_pRAIDS()
    fileReferenceGDS(pRAIDS) <- ref$file
    verbose(pRAIDS) <- TRUE

    set.seed(121)
    expect_message(pruningSKFR(pRAIDS, cmField="cM_EUR", s=500L, nInit=5L),
                    "cM from gmap.1kg.sp/cM_EUR,", fixed=TRUE)
    expect_true(all(getPruned(pRAIDS) %in% ref$withCM))
    expect_error(quietly(pruningSKFR(pRAIDS, cmField="cM_XYZ")),
                    "cmField must be in the gmap.1kg.sp folder")
    expect_true(noOpenGDS())
})


test_that("skfrGeneticPositionGDS() must return the cM in the order of index", {

    local_close_all_gds()

    ref <- local_reference_with_gmap()
    gds <- openfn.gds(ref$file)
    cMEur <- read.gdsn(index.gdsn(gds, "gmap.1kg.sp/cM_EUR"))
    cMAfr <- read.gdsn(index.gdsn(gds, "gmap.1kg.sp/cM_AFR"))
    index <- c(40L, 2L, 400L, 3L, 18L)
    resEur <- RAIDS:::skfrGeneticPositionGDS(gds, index, "cM_EUR")
    resMean <- RAIDS:::skfrGeneticPositionGDS(gds, index)
    closefn.gds(gds)

    expect_equal(resEur, cMEur[index])
    expect_equal(resMean, (cMEur[index] + cMAfr[index]) / 2)
    expect_true(is.na(resEur[4]))
})


#############################################################################
### Tests pruningSKFRcM() results
#############################################################################

context("pruningSKFRcM() results")


test_that("pruningSKFRcM() must save a subset of the SNVs with a cM", {

    local_close_all_gds()

    ref <- local_reference_with_gmap()
    pRAIDS <- local_pruning_pRAIDS()
    fileReferenceGDS(pRAIDS) <- ref$file
    verbose(pRAIDS) <- TRUE

    set.seed(121)
    expect_message(result <- pruningSKFRcM(pRAIDS, pruneWinCM=0.2,
                                            s=500L, nInit=5L),
                    "window 0.2 cM", fixed=TRUE)
    pruned <- getPruned(pRAIDS)

    expect_s4_class(result, "RAIDSparam")
    expect_true(length(pruned) > 0)
    expect_true(all(pruned %in% ref$withCM))
    expect_true(noOpenGDS())
})


test_that("pruningSKFRcM() must match pruningSKFR() when 1 cM = 1 Mb", {

    local_close_all_gds()

    ## no genetic map in the test Reference GDS file: cM = Mb
    pRAIDS <- local_pruning_pRAIDS()

    set.seed(5)
    quietly(pruningSKFR(pRAIDS, s=500L, nInit=5L))
    prunedKb <- getPruned(pRAIDS)

    set.seed(5)
    quietly(pruningSKFRcM(pRAIDS, pruneWinCM=0.5, s=500L, nInit=5L))
    prunedCM <- getPruned(pRAIDS)

    expect_true(length(prunedKb) > 0)
    expect_identical(prunedCM, prunedKb)
    expect_true(noOpenGDS())
})


test_that("pruningSKFRcM() must return an error when pruneWinCM is not positive", {

    pRAIDS <- local_pruning_pRAIDS()

    for (w in list(0, -1, NA_real_, c(0.5, 1), "0.5")) {
        expect_error(pruningSKFRcM(pRAIDS, pruneWinCM=w),
                        "pruneWinCM must be a single positive number")
    }
})


test_that("pruningSKFR() must return an error when no specific SNV is genotyped", {

    local_close_all_gds()

    snpInfo <- getGenotypedSNV(genotyped=FALSE)

    pRAIDS <- local_pruning_pRAIDS(specificSNV=snpInfo[seq_len(5),
                                        c("snp.chromosome", "snp.position")])
    pRAIDS <- RAIDS:::specificSNVColKeep(pRAIDS)

    expect_error(quietly(pruningSKFR(pRAIDS)),
        "In pruningSample, the sample ex1 doesn't have SNPs after filters",
        fixed=TRUE)
    expect_true(noOpenGDS())
})


#############################################################################
### Tests ancestryInferenceSelPCAKNN() results
#############################################################################

context("ancestryInferenceSelPCAKNN() results")


## RAIDSparam object for the demo snp-pileup profile ex1
local_pipeline_pRAIDS <- function(env=parent.frame()) {
    dataDir <- system.file("extdata", package="RAIDS")
    pathOut <- withr::local_tempdir(.local_envir=env)
    return(RAIDSparam(profileFile=file.path(dataDir, "example", "snpPileup",
                                            "ex1.txt.gz"),
                genoSource="snp-pileup", pathProfileGDS=pathOut,
                fileReferenceGDS=file.path(dataDir, "tests",
                                            "ex1_good_small_1KG.gds"),
                fileReferenceAnnotGDS=file.path(dataDir, "tests",
                                            "ex1_good_small_1KG_Annot.gds")))
}


test_that("ancestryInferenceSelPCAKNN() must infer the ancestry with the SKFR SNVs", {

    local_close_all_gds()

    pRAIDS <- local_pipeline_pRAIDS()

    set.seed(3043)
    res <- suppressWarnings(quietly(ancestryInferenceSelPCAKNN(pRAIDS=pRAIDS,
                                                s=500L, nInit=5L)))

    expect_identical(names(res), c("pcaSample", "paraSample", "KNNSample",
                                    "KNNSynthetic", "Ancestry", "pRAIDS"))
    expect_identical(res$Ancestry$sample.id, "ex1")
    expect_true(res$Ancestry$superPop %in% c("AFR", "AMR", "EAS", "EUR", "SAS"))

    ## the pruned SNVs are the ones selected by pruningSKFR()
    gds <- openfn.gds(file.path(pathProfileGDS(pRAIDS), "ex1.gds"))
    pruned <- read.gdsn(index.gdsn(gds, "pruned.study"))
    closefn.gds(gds)
    expect_true(length(pruned) > 0)
    expect_true(noOpenGDS())
})


test_that("ancestryInferenceSelPCAKNN() must use pruningSKFRcM() when pruneWinCM is set", {

    local_close_all_gds()

    ## no genetic map in the test Reference GDS file: cM = Mb, so a 0.5 cM
    ## window gives the same SNVs and the same call as the 500 kb window
    pRAIDS <- local_pipeline_pRAIDS()
    set.seed(3043)
    resKb <- suppressWarnings(quietly(ancestryInferenceSelPCAKNN(
                    pRAIDS=pRAIDS, s=500L, nInit=5L)))
    gds <- openfn.gds(file.path(pathProfileGDS(pRAIDS), "ex1.gds"))
    prunedKb <- read.gdsn(index.gdsn(gds, "pruned.study"))
    closefn.gds(gds)

    pRAIDS <- local_pipeline_pRAIDS()
    verbose(pRAIDS) <- TRUE
    set.seed(3043)
    msg <- character(0)
    resCM <- suppressWarnings(withCallingHandlers(
                capture.output(r <- ancestryInferenceSelPCAKNN(pRAIDS=pRAIDS,
                                    s=500L, nInit=5L, pruneWinCM=0.5)),
                message=function(m) {
                    msg <<- c(msg, conditionMessage(m))
                    invokeRestart("muffleMessage")
                }))
    gds <- openfn.gds(file.path(pathProfileGDS(pRAIDS), "ex1.gds"))
    prunedCM <- read.gdsn(index.gdsn(gds, "pruned.study"))
    closefn.gds(gds)

    expect_true(any(grepl("window 0.5 cM", msg, fixed=TRUE)))
    expect_identical(prunedCM, prunedKb)
    expect_identical(r$Ancestry, resKb$Ancestry)
    expect_true(noOpenGDS())
})


test_that("ancestryInferenceSelPCAKNN() must return an error when pruneWinCM is not positive", {

    pRAIDS <- local_pipeline_pRAIDS()

    expect_error(ancestryInferenceSelPCAKNN(pRAIDS=pRAIDS, pruneWinCM=-1),
                    "pruneWinCM must be NA or a single positive number")
    expect_identical(dir(pathProfileGDS(pRAIDS)), character(0))
})


test_that("ancestryInferenceSelPCAKNN() must pass its arguments to pruningSKFR()", {

    local_close_all_gds()

    pRAIDS <- local_pipeline_pRAIDS()

    expect_error(suppressWarnings(quietly(ancestryInferenceSelPCAKNN(
                    pRAIDS=pRAIDS, pruneRule="unknown"))),
                    "'arg' should be one of")
})
