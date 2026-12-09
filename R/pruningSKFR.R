#' @title Compute the list of SNVs retained for a specific profile using
#' sparse k-means with feature ranking (SKFR) on the Reference GDS file
#'
#' @description This function does the same job as
#' \code{\link{pruningProfile2}}() (it selects, among the SNVs genotyped in
#' the profile, the SNVs that will be used for the ancestry inference and
#' saves them in the "pruned.study" node of the Profile GDS file), but the
#' SNVs are selected with the SKFR algorithm instead of a linkage
#' disequilibrium pruning.
#'
#' The selection is done on the reference samples, restricted to the SNVs
#' genotyped in the profile (and to the specific SNVs when
#' \code{specificSNV(pRAIDS)} is set):
#' \enumerate{
#' \item QC: minor allele frequency, call rate, mean imputation and
#' standardisation.
#' \item Light LD pruning computed within each population and then combined
#' (pruning on the pooled panel would treat population structure itself as
#' LD and remove the most informative SNVs).
#' \item Optional supervised prefilter (between-population sum of squares,
#' stratified by genetic-distance bin).
#' \item SKFR: k-means where only the top \code{s} SNVs, selected with a
#' stratification by genetic-distance bin, drive the clustering. The per-SNV
#' score is the between-cluster sum of squares.
#' \item Final selection: walk the SKFR-ranked SNVs and keep, per bin, up to
#' \code{perBin} SNVs, greedily de-correlated (r2 below \code{finalR2}
#' within a window and at least \code{minKb} apart).
#' }
#'
#' @param pRAIDS a \code{RAIDSparam} an object with all the RAIDS
#' parameters
#'
#' @param mapCM a \code{data.frame} with the genetic map, or \code{NULL}.
#' It must contain the columns "snp.chromosome", "snp.position" and "cM",
#' with positions in the same convention as the "snp.position" node of the
#' Reference GDS file. SNVs absent from the map are not considered.
#' When \code{NULL}, the genetic positions are read from the "gmap.1kg.sp"
#' folder of the Reference GDS file when it exists, otherwise they are
#' approximated from the physical position (1 cM = 1 Mb).
#' Default: \code{NULL}.
#'
#' @param cmField a \code{character} vector or \code{NULL}, the field(s) of
#' the "gmap.1kg.sp" folder of the Reference GDS file used as genetic
#' position (e.g. \code{"cM_EUR"}). When several fields are given, their
#' mean is used. When \code{NULL}, the mean of all the fields of the folder
#' is used. Only used when \code{mapCM} is \code{NULL}.
#' Default: \code{NULL}.
#'
#' @param popField a \code{character} string, the column of the
#' "sample.annot" node of the Reference GDS file used as population label
#' for the within-population pruning and for the prefilter. SKFR itself is
#' unsupervised. Default: \code{fieldPopInRef(pRAIDS)}.
#'
#' @param binCM a single positive \code{numeric}, the bin width in cM.
#' Default: \code{2}.
#'
#' @param maf a single \code{numeric}, the minimum minor allele frequency.
#' Default: \code{0.01}.
#'
#' @param maxMissing a single \code{numeric}, the maximum missing rate per
#' SNV. Default: \code{0.05}.
#'
#' @param pruneR2 a single \code{numeric}, the r2 threshold of the light
#' within-population pruning. Default: \code{0.8}.
#'
#' @param pruneWinKb a single \code{numeric}, the window (in kb) used by the
#' light pruning and by the final selection. See
#' \code{\link{pruningSKFRcM}}() for a light pruning window in cM.
#' Default: \code{500}.
#'
#' @param pruneRule a \code{character} string, how the within-population
#' prunings are combined: "intersect", "majority" or "union".
#' Default: \code{"intersect"}.
#'
#' @param prefilter a single \code{integer}, keep only the \code{prefilter}
#' best SNVs (supervised score) before SKFR, to bound memory and time.
#' \code{NA} keeps all the SNVs. Default: \code{NA}.
#'
#' @param k a single \code{integer}, the number of clusters. Default:
#' \code{5L}.
#'
#' @param s a single \code{integer}, the number of SNVs SKFR is allowed to
#' use. Default: \code{5000L}.
#'
#' @param nInit a single \code{integer}, the number of random starts.
#' Default: \code{20L}.
#'
#' @param maxIter a single \code{integer}, the maximum number of iterations
#' per start. Default: \code{50L}.
#'
#' @param skfrFloor a single \code{integer}, the number of SNVs guaranteed
#' per bin inside SKFR. Default: \code{1L}.
#'
#' @param skfrCap a single \code{numeric}, the maximum number of SNVs per bin
#' inside SKFR. Default: \code{Inf}.
#'
#' @param perBin a single \code{integer}, the number of SNVs kept per bin in
#' the final selection. Default: \code{2L}.
#'
#' @param finalR2 a single \code{numeric}, the maximum r2 between two kept
#' SNVs, computed only inside the \code{pruneWinKb} window.
#' Default: \code{0.2}.
#'
#' @param minKb a single \code{numeric}, the minimum distance (in kb) between
#' two kept SNVs. Default: \code{50}.
#'
#' @param targetN a single \code{integer}, after the per-bin quotas, top up
#' to \code{targetN} SNVs genome-wide from the remaining ranked candidates.
#' \code{NA} means no top up. Default: \code{NA}.
#'
#' @param chunkSize a single positive \code{integer}, the number of SNVs
#' whose reference genotypes are read from the Reference GDS file at a time
#' during the QC, the light LD pruning and the prefilter. It bounds the
#' memory used by those steps and does not change the result.
#' Default: \code{50000L}.
#'
#' @return The function returns a \code{RAIDSparam} an object with all the
#' RAIDS parameters updated.
#'
#' @details
#' SKFR uses random starts drawn from the current random number generator.
#' The function does not set a seed itself: to get reproducible results,
#' call \code{\link[base]{set.seed}}() before calling the function.
#'
#' Memory: the reference genotypes are read \code{chunkSize} SNVs at a time
#' for the QC, the light LD pruning and the prefilter, so these steps never
#' hold the genotypes of all the candidate SNVs. Only the SNVs that survive
#' them are standardised in memory for SKFR, as a matrix of
#' (number of reference samples) x (number of surviving SNVs) doubles
#' (about 2 GB for 2,500 samples and 100,000 SNVs). Use \code{prefilter} to
#' bound that number for large profiles (e.g. whole genome).
#'
#' @examples
#'
#' ## Path to the demo Reference GDS file is located in this package
#' dataDir <- system.file("extdata/tests", package="RAIDS")
#' fileGDS <- file.path(dataDir, "ex1_good_small_1KG.gds")
#'
#' studyDF <- data.frame(study.id = "MYDATA",
#'                         study.desc = "Description",
#'                         study.platform = "PLATFORM",
#'                         stringsAsFactors = FALSE)
#'
#' samplePED <- data.frame(Name.ID = c("ex1", "ex2"),
#'                     Case.ID = c("Patient_h11", "Patient_h12"),
#'                     Diagnosis = rep("Cancer", 2),
#'                     Sample.Type = rep("Primary Tumor", 2),
#'                     Source = rep("Databank B", 2), stringsAsFactors = FALSE)
#' rownames(samplePED) <- samplePED$Name.ID
#'
#' ## Temporary Profile GDS file
#' pathProfileGDS <- tempdir()
#' profileFile <- file.path(pathProfileGDS, "ex1.gds")
#'
#' pRAIDS <- RAIDSparam( studyDF=studyDF,
#'                       profileFile=file.path(dataDir, "ex1.txt.gz"),
#'                       genoSource = "snp-pileup",
#'                       pedStudy=samplePED,
#'                       pathProfileGDS=pathProfileGDS,
#'                       fileReferenceGDS=fileGDS)
#'
#' ## Copy the Profile GDS file demo that has not been pruned yet
#' file.copy(file.path(dataDir, "ex1_demo.gds"), profileFile)
#'
#' ## Fix the seed to get reproducible results
#' set.seed(121)
#'
#' ## Select the SNVs with SKFR and save them in the Profile GDS file
#' pRAIDS <- pruningSKFR(pRAIDS, s=500L, nInit=5L)
#'
#' ## The 'pruned.study' entry should be present
#' content <- openfn.gds(profileFile)
#' head(read.gdsn(index.gdsn(content, "pruned.study")))
#' closefn.gds(content)
#'
#' ## Remove Profile GDS file (created for demo purpose)
#' unlink(profileFile, force=TRUE)
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt index.gdsn read.gdsn openfn.gds ls.gdsn closefn.gds
#' @importFrom gdsfmt objdesp.gdsn
#' @importFrom SNPRelate snpgdsOpen snpgdsClose
#' @encoding UTF-8
#' @export
pruningSKFR <- function(pRAIDS, mapCM=NULL, cmField=NULL,
                        popField=fieldPopInRef(pRAIDS),
                        binCM=2, maf=0.01, maxMissing=0.05,
                        pruneR2=0.8, pruneWinKb=500,
                        pruneRule=c("intersect", "majority", "union"),
                        prefilter=NA_integer_, k=5L, s=5000L, nInit=20L,
                        maxIter=50L, skfrFloor=1L, skfrCap=Inf,
                        perBin=2L, finalR2=0.2, minKb=50,
                        targetN=NA_integer_, chunkSize=50000L) {
    pruneRule <- match.arg(pruneRule)
    pruningSKFRCore(pRAIDS=pRAIDS, mapCM=mapCM, cmField=cmField,
                    popField=popField, binCM=binCM, maf=maf,
                    maxMissing=maxMissing, pruneR2=pruneR2,
                    pruneWinKb=pruneWinKb, pruneRule=pruneRule,
                    prefilter=prefilter, k=k, s=s, nInit=nInit,
                    maxIter=maxIter, skfrFloor=skfrFloor, skfrCap=skfrCap,
                    perBin=perBin, finalR2=finalR2, minKb=minKb,
                    targetN=targetN, chunkSize=chunkSize,
                    pruneWinCM=NA_real_)
}


#' @title Compute the list of SNVs retained for a specific profile using
#' SKFR, with a light LD pruning window in cM
#'
#' @description Same as \code{\link{pruningSKFR}}(), except that the
#' window of the light within-population LD pruning (step 2) is measured in
#' genetic distance (\code{pruneWinCM}, in cM) instead of physical distance
#' (\code{pruneWinKb}, in kb).
#'
#' As in \code{\link{pruningSKFR}}(), the window is not a bin: each SNV,
#' walked in order of genetic position, is compared with the SNVs already
#' kept whose genetic position is at most \code{pruneWinCM} cM before it.
#' SNVs are walked by genetic position (ties broken by physical position).
#'
#' Only the light LD pruning changes. The final selection (step 5) still
#' uses \code{pruneWinKb} for its \code{finalR2} window and \code{minKb}
#' for its minimum spacing.
#'
#' @inheritParams pruningSKFR
#'
#' @param pruneWinCM a single positive \code{numeric}, the window (in cM)
#' used by the light LD pruning. The genetic positions are those used for
#' the bins (the \code{gmap.1kg.sp} node of the Reference GDS file,
#' \code{mapCM} or 1 cM = 1 Mb, see \code{\link{pruningSKFR}}).
#' Default: \code{0.5}.
#'
#' @param ... other arguments passed to \code{\link{pruningSKFR}}()
#' (all of them except \code{pruneWinKb} keep their meaning;
#' \code{pruneWinKb} only affects the final selection).
#'
#' @return The function returns a \code{RAIDSparam} an object with all the
#' RAIDS parameters updated.
#'
#' @details
#' SKFR uses random starts drawn from the current random number generator.
#' The function does not set a seed itself: to get reproducible results,
#' call \code{\link[base]{set.seed}}() before calling the function.
#'
#' @examples
#'
#' ## Path to the demo Reference GDS file is located in this package
#' dataDir <- system.file("extdata/tests", package="RAIDS")
#' fileGDS <- file.path(dataDir, "ex1_good_small_1KG.gds")
#'
#' studyDF <- data.frame(study.id = "MYDATA",
#'                         study.desc = "Description",
#'                         study.platform = "PLATFORM",
#'                         stringsAsFactors = FALSE)
#'
#' samplePED <- data.frame(Name.ID = c("ex1", "ex2"),
#'                     Case.ID = c("Patient_h11", "Patient_h12"),
#'                     Diagnosis = rep("Cancer", 2),
#'                     Sample.Type = rep("Primary Tumor", 2),
#'                     Source = rep("Databank B", 2), stringsAsFactors = FALSE)
#' rownames(samplePED) <- samplePED$Name.ID
#'
#' ## Temporary Profile GDS file
#' pathProfileGDS <- tempdir()
#' profileFile <- file.path(pathProfileGDS, "ex1.gds")
#'
#' pRAIDS <- RAIDSparam( studyDF=studyDF,
#'                       profileFile=file.path(dataDir, "ex1.txt.gz"),
#'                       genoSource = "snp-pileup",
#'                       pedStudy=samplePED,
#'                       pathProfileGDS=pathProfileGDS,
#'                       fileReferenceGDS=fileGDS)
#'
#' ## Copy the Profile GDS file demo that has not been pruned yet
#' file.copy(file.path(dataDir, "ex1_demo.gds"), profileFile)
#'
#' ## Fix the seed to get reproducible results
#' set.seed(121)
#'
#' ## Select the SNVs with SKFR, light pruning window of 0.5 cM
#' pRAIDS <- pruningSKFRcM(pRAIDS, pruneWinCM=0.5, s=500L, nInit=5L)
#'
#' ## The 'pruned.study' entry should be present
#' content <- openfn.gds(profileFile)
#' head(read.gdsn(index.gdsn(content, "pruned.study")))
#' closefn.gds(content)
#'
#' ## Remove Profile GDS file (created for demo purpose)
#' unlink(profileFile, force=TRUE)
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @export
pruningSKFRcM <- function(pRAIDS, pruneWinCM=0.5, ...) {
    if (!is.numeric(pruneWinCM) || length(pruneWinCM) != 1 ||
            is.na(pruneWinCM) || pruneWinCM <= 0)
        stop("pruneWinCM must be a single positive number")
    pruningSKFRCore(pRAIDS=pRAIDS, pruneWinCM=pruneWinCM, ...)
}


#' @title Core of \code{\link{pruningSKFR}}() and
#' \code{\link{pruningSKFRcM}}()
#'
#' @description Selects the SNVs with SKFR and saves them in the
#' "pruned.study" node of the Profile GDS file. See
#' \code{\link{pruningSKFR}}() for the steps.
#'
#' @inheritParams pruningSKFR
#'
#' @param pruneWinCM a single \code{numeric}, the window of the light LD
#' pruning in cM, or \code{NA} to use \code{pruneWinKb} in bp.
#' Default: \code{NA}.
#'
#' @return The function returns a \code{RAIDSparam} an object with all the
#' RAIDS parameters updated.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt index.gdsn read.gdsn openfn.gds ls.gdsn closefn.gds
#' @importFrom gdsfmt objdesp.gdsn
#' @importFrom SNPRelate snpgdsOpen snpgdsClose
#' @encoding UTF-8
#' @keywords internal
pruningSKFRCore <- function(pRAIDS, mapCM=NULL, cmField=NULL,
                            popField=fieldPopInRef(pRAIDS),
                            binCM=2, maf=0.01, maxMissing=0.05,
                            pruneR2=0.8, pruneWinKb=500,
                            pruneRule=c("intersect", "majority", "union"),
                            prefilter=NA_integer_, k=5L, s=5000L, nInit=20L,
                            maxIter=50L, skfrFloor=1L, skfrCap=Inf,
                            perBin=2L, finalR2=0.2, minKb=50,
                            targetN=NA_integer_, chunkSize=50000L,
                            pruneWinCM=NA_real_) {

    pruneRule <- match.arg(pruneRule)
    verb <- verbose(pRAIDS)

    ## Profile GDS file name
    fileGDSSample <- validateProfileGDSExist(pathProfile=pathProfileGDS(pRAIDS),
                                             profile=pedStudy(pRAIDS)$Name.ID[1])

    ## Open the GDS Sample file
    gdsSample <- openfn.gds(filename=fileGDSSample)

    ## Extract all study information from the GDS Sample file
    study.annot <- read.gdsn(node=index.gdsn(gdsSample, "study.annot"))

    ## Select study information associated to the current profile
    posSample <- which(study.annot$data.id == pedStudy(pRAIDS)$Name.ID[1] &
                           study.annot$study.id == studyDF(pRAIDS)$study.id)

    if(length(posSample) != 1) {
        closefn.gds(gdsSample)
        stop("In pruningSample the profile \'", pedStudy(pRAIDS)$Name.ID[1],
             "\' doesn't exists for the study \'",
             studyDF(pRAIDS)$study.id[1], "\'\n")
    }

    ## Get the SNV genotype information for the current profile
    if(genoType(pRAIDS) %in% ls.gdsn(gdsSample)){
        g <- read.gdsn(index.gdsn(gdsSample, genoType(pRAIDS)),
                       start=c(1, posSample), count=c(-1,1))
    }else{
        closefn.gds(gdsSample)
        stop("The genotype type don't exists")
    }
    closefn.gds(gdsSample)

    ## Candidate SNVs: genotyped in the profile (indexes in snp.KeepDefault)
    listKeepPos <- which(g != 3)
    rm(g)

    if(!is.null(specificSNV(pRAIDS))){
        if(!("snvKeep" %in% colnames(specificSNV(pRAIDS)))){
            pRAIDS <- specificSNVColKeep(pRAIDS)
        }
        listKeepPos <- intersect(
            specificSNV(pRAIDS)$snvKeep[specificSNV(pRAIDS)$snvKeep > 0],
            listKeepPos)
    }

    gdsReference <- snpgdsOpen(filename=fileReferenceGDS(pRAIDS))
    on.exit(snpgdsClose(gdsReference), add=TRUE)

    ## Only the annotation of the candidate SNVs is read from the Reference
    ## GDS file, never the whole "snp.id", "snp.chromosome", "snp.position"
    nSNV <- objdesp.gdsn(index.gdsn(gdsReference, "snp.id"))$dim
    keepPos <- seq_len(nSNV)
    if("snp.KeepDefault" %in% ls.gdsn(gdsReference) ){
        keepPos <- read.gdsn(index.gdsn(gdsReference, "snp.KeepDefault"))
        if (is.logical(keepPos)) keepPos <- which(keepPos)
    }
    ## indexes of the candidate SNVs in the Reference GDS file, GDS order
    idxRef <- sort(unique(keepPos[listKeepPos]))
    idxRef <- idxRef[!is.na(idxRef)]

    sample.id <- read.gdsn(node=index.gdsn(gdsReference, "sample.id"))
    sample.ref <- read.gdsn(index.gdsn(gdsReference, "sample.ref"))
    sample.annot <- read.gdsn(index.gdsn(gdsReference, "sample.annot"))
    if (!(popField %in% colnames(sample.annot))) {
        stop("The column \'", popField, "\' is not in the sample.annot ",
             "node of the Reference GDS file\n")
    }
    sampleSel <- sample.ref == 1
    popLab <- as.character(sample.annot[[popField]][which(sampleSel)])

    snpId  <- skfrReadByIndex(index.gdsn(gdsReference, "snp.id"), idxRef, nSNV)
    snpChr <- skfrReadByIndex(index.gdsn(gdsReference, "snp.chromosome"),
                              idxRef, nSNV)
    snpPos <- skfrReadByIndex(index.gdsn(gdsReference, "snp.position"),
                              idxRef, nSNV)

    ## Genetic position of the candidate SNVs
    if (is.null(mapCM) &&
            !is.null(index.gdsn(gdsReference, "gmap.1kg.sp", silent=TRUE))) {
        cM <- skfrGeneticPositionGDS(gdsReference, idxRef, cmField, verb)
    } else {
        cM <- skfrGeneticPosition(snpChr, snpPos, mapCM, verb)
    }
    hasCM <- !is.na(cM)
    idxRef <- idxRef[hasCM]; snpId <- snpId[hasCM]
    snpChr <- snpChr[hasCM]; snpPos <- snpPos[hasCM]; cM <- cM[hasCM]

    if (length(idxRef) == 0) {
        stop("In pruningSample, the sample ", pedStudy(pRAIDS)$Name.ID[1],
             " doesn't have SNPs after filters\n")
    }

    ## Select the SNVs with SKFR on the reference samples; the genotypes are
    ## read from the Reference GDS file chunkSize SNVs at a time
    readGeno <- skfrGDSGenoReader(gdsReference, idxRef, sampleSel)
    pruned <- skfrSelectFromReader(readGeno=readGeno, snpId=snpId,
                               chr=snpChr, pos=snpPos,
                               cM=cM, popLab=popLab, binCM=binCM, maf=maf,
                               maxMissing=maxMissing, pruneR2=pruneR2,
                               pruneWinKb=pruneWinKb, pruneRule=pruneRule,
                               prefilter=prefilter, k=k, s=s, nInit=nInit,
                               maxIter=maxIter, skfrFloor=skfrFloor,
                               skfrCap=skfrCap, perBin=perBin,
                               finalR2=finalR2, minKb=minKb, targetN=targetN,
                               chunkSize=chunkSize, pruneWinCM=pruneWinCM,
                               verbose=verb)

    gdsProfile <- openfn.gds(filename=fileGDSSample, readonly=FALSE)
    addGDSStudyPruning(gdsProfile=gdsProfile, pruned=pruned)
    closefn.gds(gdsfile=gdsProfile)

    return(pRAIDS)
}


#' @title Genetic position (cM) of SNVs for the SKFR selection
#'
#' @description Returns the genetic position of each SNV, taken from the
#' genetic map when provided, otherwise approximated by 1 cM = 1 Mb.
#'
#' @param chr a \code{vector} with the chromosome of each SNV.
#' @param pos a \code{vector} of \code{integer} with the position of each SNV.
#' @param mapCM a \code{data.frame} with the columns "snp.chromosome",
#' "snp.position" and "cM", or \code{NULL}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{numeric} vector, \code{NA} for SNVs absent from the map.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrGeneticPosition <- function(chr, pos, mapCM, verbose) {
    if (is.null(mapCM)) {
        if (verbose) message("SKFR: no genetic map, cM approximated as Mb")
        return(as.numeric(pos) / 1e6)
    }
    if (!all(c("snp.chromosome", "snp.position", "cM") %in% colnames(mapCM)))
        stop("mapCM must have the columns snp.chromosome, snp.position and cM")
    keyMap <- paste0(gsub("^chr", "", as.character(mapCM$snp.chromosome)),
                     ":", mapCM$snp.position)
    keySnp <- paste0(gsub("^chr", "", as.character(chr)), ":", pos)
    cM <- as.numeric(mapCM$cM)[match(keySnp, keyMap)]
    cM[!is.finite(cM)] <- NA
    if (verbose) message(sprintf("SKFR: %d of %d SNVs have a cM position",
                                 sum(!is.na(cM)), length(cM)))
    cM
}


#' @title Genetic position (cM) of SNVs read from the Reference GDS file
#'
#' @description Reads the genetic position of the selected SNVs from the
#' "gmap.1kg.sp" folder of the Reference GDS file. The fields of the folder
#' have one entry per SNV, in the order of the "snp.id" node.
#'
#' @param gdsReference an object of class \link[gdsfmt]{gds.class}, the
#' opened Reference GDS file.
#' @param index an \code{integer} vector, the indexes of the SNVs in the
#' "snp.id" node of the Reference GDS file.
#' @param cmField a \code{character} vector or \code{NULL}, the field(s) of
#' the "gmap.1kg.sp" folder to use; their mean is returned. \code{NULL}
#' uses all the fields.
#' @param verbose a \code{logical}.
#'
#' @return a \code{numeric} vector in the order of \code{index},
#' \code{NA} for SNVs without a genetic position.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt index.gdsn ls.gdsn readex.gdsn objdesp.gdsn
#' @encoding UTF-8
#' @keywords internal
skfrGeneticPositionGDS <- function(gdsReference, index, cmField=NULL,
                                   verbose=FALSE) {
    folder <- index.gdsn(gdsReference, "gmap.1kg.sp")
    fields <- ls.gdsn(folder)
    if (is.null(cmField)) cmField <- fields
    if (length(cmField) == 0 || !all(cmField %in% fields))
        stop("cmField must be in the gmap.1kg.sp folder of the Reference ",
             "GDS file: ", paste(fields, collapse=", "))
    nSNV <- objdesp.gdsn(index.gdsn(gdsReference, "snp.id"))$dim
    cmAll <- vapply(cmField, function(f) {
        node <- index.gdsn(folder, f)
        if (objdesp.gdsn(node)$dim != nSNV)
            stop("gmap.1kg.sp/", f, " doesn't have one entry per SNV")
        as.numeric(skfrReadByIndex(node, index, nSNV))
    }, numeric(length(index)))
    cM <- if (length(index) == 1) mean(cmAll, na.rm=TRUE)
          else rowMeans(matrix(cmAll, nrow=length(index)), na.rm=TRUE)
    cM[!is.finite(cM)] <- NA
    if (verbose)
        message(sprintf("SKFR: cM from gmap.1kg.sp/%s, %d of %d SNVs have a cM",
                        paste(cmField, collapse="+"), sum(!is.na(cM)),
                        length(cM)))
    cM
}


#' @title Run the SKFR selection on a genotype matrix
#'
#' @description Runs QC, the light within-population LD pruning, the
#' optional supervised prefilter, SKFR and the final greedy de-correlated
#' per-bin selection on a genotype matrix held in memory. Port of the
#' pipeline in skfr_snp_selection.R; see \code{skfrSelectFromReader}().
#'
#' @param G a \code{matrix} samples x SNVs of genotypes (0, 1, 2; 3 or
#' \code{NA} for missing).
#' @param snpId a \code{vector} with the SNV identifiers (columns of G).
#' @param chr,pos,cM \code{vector}s with the chromosome, the position and the
#' genetic position (cM) of each SNV.
#' @param popLab a \code{vector} with the population of each sample.
#' @param binCM,maf,maxMissing,pruneR2,pruneWinKb,pruneRule,prefilter,k,s,nInit,maxIter,skfrFloor,skfrCap,perBin,finalR2,minKb,targetN,chunkSize
#' see \code{\link{pruningSKFR}}.
#' @param pruneWinCM a single \code{numeric}, the window of the light LD
#' pruning in cM (see \code{\link{pruningSKFRcM}}), or \code{NA} to use
#' \code{pruneWinKb} in bp. Default: \code{NA}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{vector} with the identifiers of the selected SNVs.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
runSKFRSelection <- function(G, snpId, chr, pos, cM, popLab, binCM=2,
                             maf=0.01, maxMissing=0.05, pruneR2=0.8,
                             pruneWinKb=500, pruneRule="intersect",
                             prefilter=NA_integer_, k=5L, s=5000L,
                             nInit=20L, maxIter=50L, skfrFloor=1L,
                             skfrCap=Inf, perBin=2L, finalR2=0.2, minKb=50,
                             targetN=NA_integer_, chunkSize=50000L,
                             pruneWinCM=NA_real_, verbose=FALSE) {
    skfrSelectFromReader(readGeno=function(j) G[, j, drop=FALSE],
                         snpId=snpId, chr=chr, pos=pos, cM=cM,
                         popLab=popLab, binCM=binCM, maf=maf,
                         maxMissing=maxMissing, pruneR2=pruneR2,
                         pruneWinKb=pruneWinKb, pruneRule=pruneRule,
                         prefilter=prefilter, k=k, s=s, nInit=nInit,
                         maxIter=maxIter, skfrFloor=skfrFloor,
                         skfrCap=skfrCap, perBin=perBin, finalR2=finalR2,
                         minKb=minKb, targetN=targetN, chunkSize=chunkSize,
                         pruneWinCM=pruneWinCM, verbose=verbose)
}


#' @title Read some entries of a one-dimensional GDS node
#'
#' @description Reads only the entries \code{index} of a node with one entry
#' per SNV, without loading the whole node.
#'
#' @param node a \link[gdsfmt]{gdsn.class} object, a node with one entry per
#' SNV.
#' @param index an \code{integer} vector, the entries to read.
#' @param n a single \code{integer}, the length of the node.
#'
#' @return a \code{vector} with the values of the node at \code{index}, in
#' the order of \code{index}.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt readex.gdsn
#' @encoding UTF-8
#' @keywords internal
skfrReadByIndex <- function(node, index, n) {
    sel <- logical(n)
    sel[index] <- TRUE
    ## readex.gdsn() returns the values in the GDS order
    readex.gdsn(node, sel=sel)[match(index, which(sel))]
}


#' @title Genotype reader on the Reference GDS file for the SKFR selection
#'
#' @description Returns a function that reads the genotypes of some of the
#' candidate SNVs for the reference samples directly from the "genotype"
#' node, reading only the requested SNVs.
#'
#' @param gdsReference an object of class \link[gdsfmt]{gds.class}, the
#' opened Reference GDS file.
#' @param index an \code{integer} vector, the indexes of the candidate SNVs
#' in the "snp.id" node of the Reference GDS file.
#' @param sampleSel a \code{logical} vector with one entry per sample of the
#' "sample.id" node, \code{TRUE} for the reference samples.
#'
#' @return a \code{function(j)} returning a samples x SNVs \code{matrix}
#' with the genotypes (0, 1, 2, 3 for missing) of the candidate SNVs
#' \code{index[j]}, in the order of \code{j}, for the selected samples in
#' the order of the "sample.id" node.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt index.gdsn read.gdsn readex.gdsn objdesp.gdsn get.attr.gdsn
#' @encoding UTF-8
#' @keywords internal
skfrGDSGenoReader <- function(gdsReference, index, sampleSel) {
    node <- index.gdsn(gdsReference, "genotype")
    nSNV <- objdesp.gdsn(index.gdsn(gdsReference, "snp.id"))$dim
    nSample <- length(sampleSel)
    nSel <- sum(sampleSel)
    ## SNPRelate layout: SNP x sample, unless the "sample.order" attribute
    sampleFirst <- "sample.order" %in% names(get.attr.gdsn(node))
    expected <- if (sampleFirst) c(nSample, nSNV) else c(nSNV, nSample)
    if (!identical(as.numeric(objdesp.gdsn(node)$dim), as.numeric(expected)))
        stop("Unexpected dimensions of the genotype node of the Reference ",
             "GDS file")
    force(index)
    ## Reading contiguous blocks of SNVs is much faster than readex.gdsn()
    ## with a selection over all the SNVs (about 15 s per call on a 24.5M
    ## SNV reference), unless the SNVs are scattered over many blocks.
    ## Nearby SNVs (gap <= maxGap) are merged in one block of at most
    ## maxSpan SNVs, which bounds the memory of a block read.
    maxGap <- 64L
    maxSpan <- 10000L
    maxBlocks <- 3000L
    function(j) {
        ix <- index[j]
        ord <- order(ix)
        ixs <- ix[ord]
        ## blocks of nearby SNVs, in the GDS order
        brk <- logical(length(ixs))
        first <- ixs[1]
        for (i in seq_along(ixs)) {
            if (i == 1L || ixs[i] - ixs[i - 1L] > maxGap ||
                    ixs[i] - first >= maxSpan) {
                brk[i] <- TRUE
                first <- ixs[i]
            }
        }
        st <- which(brk)
        en <- c(st[-1] - 1L, length(ixs))
        g <- matrix(0L, nSel, length(ixs))
        if (length(st) <= maxBlocks) {
            for (b in seq_along(st)) {
                a <- ixs[st[b]]
                n <- ixs[en[b]] - a + 1L
                rows <- ixs[st[b]:en[b]] - a + 1L
                if (sampleFirst) {
                    x <- read.gdsn(node, start=c(1L, a), count=c(-1L, n),
                                   simplify="none")
                    g[, st[b]:en[b]] <- x[sampleSel, rows, drop=FALSE]
                } else {
                    x <- read.gdsn(node, start=c(a, 1L), count=c(n, -1L),
                                   simplify="none")
                    g[, st[b]:en[b]] <- t(x[rows, sampleSel, drop=FALSE])
                }
            }
        } else {
            snpSel <- logical(nSNV)
            snpSel[ixs] <- TRUE
            x <- if (sampleFirst) readex.gdsn(node, sel=list(sampleSel, snpSel))
                 else t(readex.gdsn(node, sel=list(snpSel, sampleSel)))
            g[] <- matrix(x, nrow=nSel)
        }
        ## back to the order of j
        g[, order(ord), drop=FALSE]
    }
}


#' @title Run the SKFR selection reading the genotypes in chunks
#'
#' @description Runs the SKFR selection pipeline (port of
#' skfr_snp_selection.R) with the genotypes read through \code{readGeno}:
#' \enumerate{
#' \item QC, light within-population LD pruning and (when requested) the
#' supervised prefilter score are computed \code{chunkSize} SNVs at a time,
#' chromosome by chromosome in position order. The SNVs kept by the pruning
#' inside the window before a chunk are carried over, so the result is the
#' same as pruning the whole chromosome at once.
#' \item The SNVs that survive (and pass the prefilter) are standardised
#' into one matrix for SKFR and the final per-bin selection.
#' }
#'
#' @param readGeno a \code{function(j)} returning a samples x SNVs
#' \code{matrix} of genotypes (0, 1, 2; 3 or \code{NA} for missing) for the
#' SNVs \code{j} (indexes in \code{snpId}), in the order of \code{j}.
#' @param snpId a \code{vector} with the SNV identifiers.
#' @param chr,pos,cM \code{vector}s with the chromosome, the position and the
#' genetic position (cM) of each SNV.
#' @param popLab a \code{vector} with the population of each sample (rows
#' returned by \code{readGeno}).
#' @param binCM,maf,maxMissing,pruneR2,pruneWinKb,pruneRule,prefilter,k,s,nInit,maxIter,skfrFloor,skfrCap,perBin,finalR2,minKb,targetN,chunkSize
#' see \code{\link{pruningSKFR}}.
#' @param pruneWinCM a single \code{numeric}, the window of the light LD
#' pruning in cM (see \code{\link{pruningSKFRcM}}), or \code{NA} to use
#' \code{pruneWinKb} in bp. Default: \code{NA}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{vector} with the identifiers of the selected SNVs, in the
#' order of \code{snpId}.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrSelectFromReader <- function(readGeno, snpId, chr, pos, cM, popLab,
                                 binCM=2, maf=0.01, maxMissing=0.05,
                                 pruneR2=0.8, pruneWinKb=500,
                                 pruneRule="intersect", prefilter=NA_integer_,
                                 k=5L, s=5000L, nInit=20L, maxIter=50L,
                                 skfrFloor=1L, skfrCap=Inf, perBin=2L,
                                 finalR2=0.2, minKb=50, targetN=NA_integer_,
                                 chunkSize=50000L, pruneWinCM=NA_real_,
                                 verbose=FALSE) {
    if (!is.numeric(chunkSize) || length(chunkSize) != 1 || chunkSize < 1)
        stop("chunkSize must be a single positive number")
    if (length(pruneWinCM) != 1 ||
            !(is.na(pruneWinCM) || (is.numeric(pruneWinCM) && pruneWinCM > 0)))
        stop("pruneWinCM must be NA or a single positive number")
    chr <- as.character(chr)
    pos <- as.numeric(pos)
    bin <- paste0(chr, ":", floor(cM / binCM))
    nSNV <- length(snpId)
    doPrefilter <- !is.na(prefilter)

    ## populations used by the light pruning
    pops  <- sort(unique(popLab))
    small <- pops[table(popLab)[pops] < 20]
    if (verbose)
        for (p in small) message(sprintf("  %s: fewer than 20 samples, skipped", p))
    pops  <- setdiff(pops, small)
    if (length(pops) == 0)
        warning("SKFR: no population with at least 20 samples, ",
                "the light LD pruning is skipped")
    popRows <- lapply(pops, function(p) which(popLab == p))
    names(popRows) <- pops
    perPop <- integer(length(pops))
    names(perPop) <- pops
    kPop <- length(unique(popLab))
    ## coordinate of the light pruning window: physical position (bp) by
    ## default, genetic position (cM) when pruneWinCM is set
    useCM <- !is.na(pruneWinCM)
    coord <- if (useCM) as.numeric(cM) else pos
    win   <- if (useCM) pruneWinCM else pruneWinKb * 1000

    ## ---- pass 1: QC, light pruning and prefilter score, in chunks
    passQC <- logical(nSNV)
    keep   <- logical(nSNV)
    supScore <- rep(NA_real_, nSNV)
    for (ch in unique(chr)) {
        idx <- which(chr == ch)
        ## walk in window-coordinate order (ties broken by position)
        idx <- if (useCM) idx[order(cM[idx], pos[idx])] else idx[order(pos[idx])]
        carry <- lapply(pops, function(p) list(Z=NULL, pos=numeric(0)))
        names(carry) <- pops
        for (b in split(idx, ceiling(seq_along(idx) / chunkSize))) {
            G <- readGeno(b)
            G <- matrix(as.numeric(G), nrow(G), ncol(G))
            G[G == 3] <- NA
            ok <- skfrQCFilter(G, maf, maxMissing, verbose=FALSE)
            b  <- b[ok]
            if (length(b) == 0) next
            G  <- G[, ok, drop=FALSE]
            passQC[b] <- TRUE
            if (length(pops) == 0) {
                surv <- rep(TRUE, length(b))
            } else {
                votes <- integer(length(b))
                for (p in pops) {
                    Zp <- skfrImputeAndScale(G[popRows[[p]], , drop=FALSE])
                    nc <- length(carry[[p]]$pos)
                    posAll <- c(carry[[p]]$pos, coord[b])
                    kp <- skfrGreedyLDPrune(cbind(carry[[p]]$Z, Zp),
                                            rep(1L, length(posAll)), posAll,
                                            pruneR2, pruneWinKb, win=win)
                    kb <- kp[nc + seq_along(b)]
                    votes <- votes + as.integer(kb)
                    perPop[[p]] <- perPop[[p]] + sum(kb)
                    ## SNVs kept inside the window carry over to the next
                    ## chunk of the chromosome
                    cZ <- cbind(carry[[p]]$Z, Zp[, kb, drop=FALSE])
                    cP <- c(carry[[p]]$pos, coord[b][kb])
                    inWin <- cP >= max(coord[b]) - win
                    carry[[p]] <- list(Z=cZ[, inWin, drop=FALSE],
                                       pos=cP[inWin])
                }
                nPop <- length(pops)
                surv <- switch(pruneRule,
                               intersect = votes == nPop,
                               majority  = votes >= ceiling(nPop / 2),
                               union     = votes > 0)
            }
            keep[b[surv]] <- TRUE
            if (doPrefilter && any(surv))
                supScore[b[surv]] <- skfrBetweenSS(
                    skfrImputeAndScale(G[, surv, drop=FALSE]), popLab, kPop)
            rm(G)
        }
    }
    if (verbose) {
        message(sprintf("QC: %d of %d SNPs kept (MAF >= %.3g, missing <= %.3g)",
                        sum(passQC), nSNV, maf, maxMissing))
        for (p in pops)
            message(sprintf("  %s: %d / %d SNPs kept", p, perPop[[p]],
                            sum(passQC)))
        message(sprintf("Light pruning (%s over %d populations, window %s): %d SNPs kept",
                        pruneRule, length(pops),
                        if (useCM) paste(pruneWinCM, "cM") else
                            paste(pruneWinKb, "kb"),
                        sum(keep)))
    }
    if (!any(passQC)) stop("SKFR: no SNV left after QC")
    sel <- which(keep)
    if (length(sel) == 0) stop("SKFR: no SNV left after the light LD pruning")

    ## ---- optional supervised prefilter
    if (doPrefilter && prefilter < length(sel)) {
        topI <- sort(skfrSelectStratified(supScore[sel], bin[sel], prefilter,
                                          floorN=1L, capN=Inf))
        sel <- sel[topI]
        if (verbose) message("Prefilter (supervised, stratified): ",
                             length(sel), " SNPs into SKFR")
    }

    ## ---- pass 2: standardise the surviving SNVs, in chunks
    if (verbose)
        message(sprintf("SKFR matrix: %d samples x %d SNPs (%.2f GB)",
                        length(popLab), length(sel),
                        8 * length(popLab) * length(sel) / 1024^3))
    Z <- matrix(0, length(popLab), length(sel))
    for (cols in split(seq_along(sel), ceiling(seq_along(sel) / chunkSize))) {
        G <- readGeno(sel[cols])
        G <- matrix(as.numeric(G), nrow(G), ncol(G))
        G[G == 3] <- NA
        Z[, cols] <- skfrImputeAndScale(G)
        rm(G)
    }
    snpId <- snpId[sel]; chr <- chr[sel]; pos <- pos[sel]
    cM <- cM[sel]; bin <- bin[sel]

    ## ---- SKFR
    if (verbose) message("SKFR: k = ", k, ", s = ", s, ", ", nInit, " starts")
    fit <- skfrFit(Z, k, min(s, ncol(Z)), bin, nInit, maxIter, skfrFloor,
                   skfrCap, verbose)

    ## ---- final greedy, de-correlated, per-bin selection
    cand <- sort(fit$sel)
    if (verbose) message("Final selection among the ", length(cand),
                         " SKFR SNPs")
    selLocal <- skfrGreedyBinSelect(Z[, cand, drop=FALSE], fit$score[cand],
                                    bin[cand], chr[cand], pos[cand], cM[cand],
                                    perBin, binCM, finalR2, minKb, pruneWinKb,
                                    targetN, verbose)
    snpId[sort(cand[selLocal])]
}


#' @title QC filter for the SKFR selection
#' @description Keeps SNVs with a missing rate at most \code{maxMissing}
#' and a MAF at least \code{maf}.
#' @param G a \code{matrix} samples x SNVs (0/1/2, \code{NA} missing).
#' @param maf,maxMissing single \code{numeric}.
#' @param verbose a \code{logical}.
#' @return a \code{logical} vector.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrQCFilter <- function(G, maf, maxMissing, verbose=FALSE) {
    missRate <- colMeans(is.na(G))
    freq     <- colMeans(G, na.rm=TRUE) / 2
    mafv     <- pmin(freq, 1 - freq)
    keep     <- missRate <= maxMissing & mafv >= maf & !is.na(mafv)
    if (verbose)
        message(sprintf("QC: %d of %d SNPs kept (MAF >= %.3g, missing <= %.3g)",
                        sum(keep), length(keep), maf, maxMissing))
    keep
}


#' @title Mean-impute, centre and scale a genotype matrix
#' @param G a \code{matrix} samples x SNVs (0/1/2, \code{NA} missing).
#' @return a standardised \code{matrix} samples x SNVs.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrImputeAndScale <- function(G) {
    mu <- colMeans(G, na.rm=TRUE)
    na <- which(is.na(G), arr.ind=TRUE)
    if (nrow(na) > 0) G[na] <- mu[na[, 2]]
    Z  <- sweep(G, 2, mu, "-")
    sd <- sqrt(colSums(Z^2) / max(1, nrow(Z) - 1))
    sd[sd == 0 | !is.finite(sd)] <- 1
    sweep(Z, 2, sd, "/")
}


#' @title Windowed greedy LD pruning
#' @description Walk SNVs in position order (or by decreasing
#' \code{priority} within a chromosome); keep one unless it is correlated
#' above \code{r2max} with an SNV already kept inside the window.
#' @param Z a standardised \code{matrix} samples x SNVs.
#' @param chr,pos \code{vector}s with chromosome and position.
#' @param r2max,winKb single \code{numeric}.
#' @param priority a \code{numeric} vector or \code{NULL}.
#' @param useCpp a \code{logical}, use the compiled C++ kernel (\code{TRUE})
#' or the R loop (\code{FALSE}). Both give identical results.
#' Default: \code{TRUE}.
#' @param win a single \code{numeric}, the window in the units of
#' \code{pos}. Default: \code{winKb * 1000} (\code{pos} in bp). Pass
#' genetic positions as \code{pos} and the window in cM as \code{win} to
#' use a genetic window.
#' @return a \code{logical} vector.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrGreedyLDPrune <- function(Z, chr, pos, r2max, winKb, priority=NULL,
                              useCpp=TRUE, win=winKb * 1000) {
    chrI <- as.integer(factor(chr))
    pos  <- as.numeric(pos)
    win  <- as.numeric(win)
    ## walk order: by position, or best-priority-first inside each chromosome
    ord  <- if (is.null(priority)) order(chrI, pos) else order(chrI, -priority)
    if (useCpp) {
        if (!is.double(Z)) storage.mode(Z) <- "double"
        return(.skfrPruneCpp(Z, chrI, pos, as.integer(ord - 1L),
                             as.numeric(r2max), as.numeric(win),
                             is.null(priority)))
    }
    skfrGreedyLDPruneR(Z, chrI, pos, r2max, win, ord)
}


#' @title Windowed greedy LD pruning, R implementation
#' @description Reference R implementation of the C++ kernel used by
#' \code{skfrGreedyLDPrune}().
#' @param Z a standardised \code{matrix} samples x SNVs.
#' @param chrI an \code{integer} vector, chromosome index of each SNV.
#' @param pos a \code{numeric} vector, position of each SNV.
#' @param r2max a single \code{numeric}.
#' @param win a single \code{numeric}, the window in bp.
#' @param ord an \code{integer} vector, the walk order (1-based).
#' @return a \code{logical} vector.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrGreedyLDPruneR <- function(Z, chrI, pos, r2max, win, ord) {
    n    <- nrow(Z)
    keep <- logical(ncol(Z))
    kept <- integer(0)
    for (j in ord) {
        if (length(kept) > 0) {
            near <- kept[chrI[kept] == chrI[j] & abs(pos[kept] - pos[j]) <= win]
            if (length(near) > 0) {
                r <- as.vector(crossprod(Z[, j], Z[, near])) / (n - 1)
                if (max(r^2) > r2max) next
            }
        }
        kept <- c(kept, j)
        keep[j] <- TRUE
    }
    keep
}


#' @title Between-cluster sum of squares per SNV
#' @param Z a standardised \code{matrix} samples x SNVs.
#' @param cl a \code{vector} with the cluster (or population) of each sample.
#' @param k a single \code{integer}, the number of clusters.
#' @return a \code{numeric} vector.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrBetweenSS <- function(Z, cl, k=length(unique(cl))) {
    cl <- as.integer(factor(cl))
    nk <- tabulate(cl, k)
    M  <- rowsum(Z, cl, reorder=TRUE) / nk
    colSums(nk * M^2)
}


#' @title Stratified selection of the \code{s} best SNVs
#' @description Takes the \code{floorN} best SNVs of every bin, then fills
#' up to \code{s} by decreasing score with at most \code{capN} SNVs per bin.
#' @param score a \code{numeric} vector.
#' @param bin a \code{vector} with the bin of each SNV.
#' @param s a single \code{integer}.
#' @param floorN a single \code{integer}.
#' @param capN a single \code{numeric}.
#' @return an \code{integer} vector of indexes.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrSelectStratified <- function(score, bin, s, floorN=1L, capN=Inf) {
    idx  <- split(seq_along(score), bin)
    sel  <- unlist(lapply(idx, function(i)
                i[order(score[i], decreasing=TRUE)][seq_len(min(floorN, length(i)))]),
                use.names=FALSE)
    if (length(sel) > s) sel <- sel[order(score[sel], decreasing=TRUE)][seq_len(s)]
    used <- table(factor(bin[sel], levels=names(idx)))
    rest <- setdiff(order(score, decreasing=TRUE), sel)
    for (j in rest) {
        if (length(sel) >= s) break
        b <- as.character(bin[j])
        if (used[[b]] < capN) { sel <- c(sel, j); used[[b]] <- used[[b]] + 1L }
    }
    sel
}


#' @title Sparse k-means with feature ranking (SKFR)
#' @description Only \code{s} SNVs, chosen under the bin constraint, are
#' allowed to drive the assignment at each iteration.
#' @param Z a standardised \code{matrix} samples x SNVs.
#' @param k,s,nInit,maxIter,floorN single \code{integer}.
#' @param bin a \code{vector} with the bin of each SNV.
#' @param capN a single \code{numeric}.
#' @param verbose a \code{logical}.
#' @return a \code{list} with the entries \code{crit}, \code{cluster},
#' \code{score} and \code{sel}.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrFit <- function(Z, k, s, bin, nInit=20L, maxIter=50L, floorN=1L,
                    capN=Inf, verbose=FALSE) {
    n    <- nrow(Z)
    best <- list(crit=-Inf)
    for (r in seq_len(nInit)) {
        cl <- sample(rep_len(seq_len(k), n))
        sel <- NULL; score <- NULL
        for (it in seq_len(maxIter)) {
            score <- skfrBetweenSS(Z, cl, k)
            sel   <- skfrSelectStratified(score, bin, s, floorN, capN)
            Ms    <- (rowsum(Z[, sel, drop=FALSE], cl, reorder=TRUE) /
                          tabulate(cl, k))
            D     <- -2 * Z[, sel, drop=FALSE] %*% t(Ms) +
                matrix(rowSums(Ms^2), n, k, byrow=TRUE)
            new   <- max.col(-D, ties.method="first")
            if (length(unique(new)) < k) break      # empty cluster: drop start
            if (all(new == cl)) { cl <- new; break }
            cl <- new
        }
        if (length(unique(cl)) < k || is.null(sel)) next
        score <- skfrBetweenSS(Z, cl, k)
        sel   <- skfrSelectStratified(score, bin, s, floorN, capN)
        crit  <- sum(score[sel])
        if (verbose) message(sprintf("  start %2d: criterion %.1f", r, crit))
        if (crit > best$crit)
            best <- list(crit=crit, cluster=cl, score=score, sel=sel)
    }
    if (is.infinite(best$crit))
        stop("No SKFR start converged with k non-empty clusters")
    best
}


#' @title Final greedy, de-correlated, per-bin selection
#' @description Candidates are walked best-score-first inside each
#' sub-interval of a bin, then inside the bin, then (optionally) genome-wide.
#' A candidate is kept only if it is at least \code{minKb} from every SNV
#' already kept and its r2 with them (inside the window) is at most
#' \code{r2max}.
#' @param Z a standardised \code{matrix} samples x candidate SNVs.
#' @param score a \code{numeric} vector.
#' @param bin,chr,pos,cM \code{vector}s describing the candidates.
#' @param perBin a single \code{integer}.
#' @param binCm,r2max,minKb,winKb single \code{numeric}.
#' @param targetN a single \code{integer} or \code{NA}.
#' @param verbose a \code{logical}.
#' @return an \code{integer} vector of indexes (columns of Z).
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
skfrGreedyBinSelect <- function(Z, score, bin, chr, pos, cM, perBin, binCm,
                                r2max, minKb, winKb, targetN=NA_integer_,
                                verbose=FALSE) {
    n       <- nrow(Z)
    win     <- winKb * 1000
    minBp   <- minKb * 1000
    keptAll <- integer(0)

    acceptable <- function(j) {
        near <- keptAll[chr[keptAll] == chr[j] & abs(pos[keptAll] - pos[j]) <= win]
        if (length(near) == 0) return(TRUE)
        if (min(abs(pos[near] - pos[j])) < minBp) return(FALSE)
        r <- as.vector(crossprod(Z[, j], Z[, near])) / (n - 1)
        max(r^2) <= r2max
    }

    ## pass 1: one SNV per sub-interval of width binCm / perBin
    subW   <- binCm / perBin
    subbin <- paste0(chr, ":", floor(cM / subW))
    for (sb in unique(subbin)) {
        cand <- which(subbin == sb)
        cand <- cand[order(score[cand], decreasing=TRUE)]
        for (j in cand) if (acceptable(j)) { keptAll <- c(keptAll, j); break }
    }
    if (verbose)
        message(sprintf("Sub-interval pass (%g cM): %d SNPs over %d sub-intervals",
                        subW, length(keptAll), length(unique(subbin))))

    ## pass 2: let the quota of an empty sub-interval spill to the rest of the bin
    if (perBin > 1L) {
        for (b in unique(bin)) {
            cand <- setdiff(which(bin == b), keptAll)
            if (length(cand) == 0) next
            took <- sum(bin[keptAll] == b)
            if (took >= perBin) next
            cand <- cand[order(score[cand], decreasing=TRUE)]
            for (j in cand) {
                if (took >= perBin) break
                if (acceptable(j)) { keptAll <- c(keptAll, j); took <- took + 1L }
            }
        }
        if (verbose)
            message(sprintf("Bin top-up to %d/bin: %d SNPs over %d bins",
                            perBin, length(keptAll), length(unique(bin))))
    }

    ## pass 3: optional genome-wide top up
    if (!is.na(targetN) && length(keptAll) < targetN) {
        rest <- setdiff(order(score, decreasing=TRUE), keptAll)
        for (j in rest) {
            if (length(keptAll) >= targetN) break
            if (acceptable(j)) keptAll <- c(keptAll, j)
        }
        if (verbose)
            message(sprintf("Global top-up to targetN: %d SNPs", length(keptAll)))
    }
    sort(keptAll)
}
