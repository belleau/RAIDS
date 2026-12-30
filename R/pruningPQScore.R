#' @title Compute the list of SNVs retained for a specific profile using a
#' frequency-contrast score built from the ADMIXTURE P and Q matrices of the
#' Reference GDS file
#'
#' @description This function does the same job as
#' \code{\link{pruningSKFR}}() (it selects, among the SNVs genotyped in the
#' profile, the SNVs that will be used for the ancestry inference and saves
#' them in the "pruned.study" node of the Profile GDS file), but the
#' candidate SNVs are ranked with a frequency-contrast score computed from
#' the ADMIXTURE matrices stored in the Reference GDS file instead of with
#' the SKFR algorithm.
#'
#' The first and the last steps are the ones of
#' \code{\link{pruningSKFR}}(); only the ranking in between is different:
#' \enumerate{
#' \item QC: minor allele frequency and call rate.
#' \item Light LD pruning computed within each population and then combined
#' (identical to \code{\link{pruningSKFR}}(); pruning on the pooled panel
#' would treat population structure itself as LD and remove the most
#' informative SNVs).
#' \item P: the alternate allele frequency of each surviving SNV in each
#' ancestry component, computed from the reference profiles anchored to that
#' component ("anchor.ref" node).
#' \item Q: the ancestry proportions of the reference profiles, read from
#' the "admixture.<K>" node. Q supplies the background weights and the
#' effective sample size behind each column of P, never the signal itself
#' (unless \code{targets} is "qrows").
#' \item Frequency contrast: P is shrunk toward the Q-weighted background,
#' every pair of components (or of representative ancestry vectors) is
#' contrasted, the contrast is corrected by the noise floor implied by the
#' effective sample sizes, and the SNVs are ordered by a greedy minimax
#' allocation over the pairs so that the panel serves the worst-served pair
#' instead of the easiest one.
#' \item Final selection: walk the ranked SNVs and keep, per bin, up to
#' \code{perBin} SNVs, greedily de-correlated (r2 below \code{finalR2}
#' within a window and at least \code{minKb} apart). Identical to
#' \code{\link{pruningSKFR}}().
#' }
#'
#' Unlike SKFR, the score never looks at the genotypes of the reference
#' profiles beyond the per-component allele frequencies, so the ranking does
#' not depend on a random start and the memory it needs does not grow with
#' the number of candidate SNVs.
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
#' for the within-population light pruning. The frequency-contrast score
#' itself uses the anchor groups, not this column.
#' Default: \code{fieldPopInRef(pRAIDS)}.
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
#' light pruning and by the final selection. Default: \code{500}.
#'
#' @param pruneWinCM a single positive \code{numeric} or \code{NA}, the
#' window of the light pruning expressed in cM instead of kb. When it is
#' set, \code{pruneWinKb} is still used by the final selection.
#' Default: \code{NA}.
#'
#' @param pruneRule a \code{character} string, how the within-population
#' prunings are combined: "intersect", "majority" or "union".
#' Default: \code{"intersect"}.
#'
#' @param admixId a \code{character} string or \code{NULL}, the identifier
#' of the stored ADMIXTURE run ("id" column of the "admixture.desc" node),
#' which selects the Q matrix, the number of components and the column of
#' "anchor.ref". \code{NULL} uses the first run.
#' Default: \code{anchorId(pRAIDS)}.
#'
#' @param admixNode a \code{character} string or \code{NULL}, the node
#' holding Q, overriding the one implied by \code{admixId} (e.g.
#' \code{"admixture.5"}). Default: \code{NULL}.
#'
#' @param anchorCol a single \code{integer}, the column of the "anchor.ref"
#' node holding the anchor group of each reference profile, overriding the
#' one implied by \code{admixId}. Default: \code{NA}.
#'
#' @param minCallRate a single \code{numeric}, the minimum call rate of an
#' SNV within every anchor group for its frequency to be usable.
#' Default: \code{0}.
#'
#' @param kappa a single \code{numeric}, the strength of the shrinkage of P
#' toward the Q-weighted background, in alleles. A component built from few
#' anchor profiles is pulled hard toward the background, one built from many
#' is barely moved. Default: \code{2}.
#'
#' @param contrast a \code{character} string, the divergence used between
#' two frequencies: "kl" (Kullback-Leibler, in nats), "js"
#' (Jensen-Shannon) or "delta" (absolute difference).
#' Default: \code{"kl"}.
#'
#' @param lambda a single \code{numeric} or \code{NA}, the multiple of the
#' noise floor subtracted from each contrast. \code{NA} uses
#' \code{qchisq(1 - 1/nSNV, 1)}, the expected maximum of the null over the
#' panel; \code{0} disables the correction. Default: \code{NA}.
#'
#' @param targets a \code{character} string, what is contrasted:
#' "components" contrasts the K ancestry components pairwise, "qrows"
#' contrasts representative ancestry vectors taken from the rows of Q, which
#' discriminates admixed profiles rather than idealised pure components.
#' Default: \code{"components"}.
#'
#' @param nTargets a single \code{integer}, the number of representative
#' ancestry vectors when \code{targets} is "qrows". Default: \code{24L}.
#'
#' @param minSep a single \code{numeric}, two representatives closer than
#' this L1 distance are merged when \code{targets} is "qrows".
#' Default: \code{0.25}.
#'
#' @param nEffSource a \code{character} string, where the effective sample
#' size behind each component comes from: "anchor" (the number of anchored
#' profiles) or "q" (the ancestry mass of the component).
#' Default: \code{"anchor"}.
#'
#' @param allocBlock a single \code{integer}, the number of SNVs picked
#' before the minimax weights are recomputed. Default: \code{50L}.
#'
#' @param allocAlpha a single \code{numeric}, how hard the allocation
#' equalises the information across pairs. \code{1} barely moves the
#' balance, large values equalise at the cost of the total information.
#' Default: \code{4}.
#'
#' @param prefilter a single \code{integer}, keep only the \code{prefilter}
#' best SNVs (frequency-contrast score, stratified by bin) before the
#' selection of \code{s}. \code{NA} keeps all the SNVs.
#' Default: \code{NA}.
#'
#' @param s a single \code{integer}, the number of ranked SNVs handed to the
#' final selection. Default: \code{5000L}.
#'
#' @param pqFloor a single \code{integer}, the number of SNVs guaranteed per
#' bin among the \code{s}. Default: \code{1L}.
#'
#' @param pqCap a single \code{numeric}, the maximum number of SNVs per bin
#' among the \code{s}. Default: \code{Inf}.
#'
#' @param perBin a single \code{integer}, the number of SNVs kept per bin in
#' the final selection. Default: \code{2L}.
#'
#' @param finalR2 a single \code{numeric}, the maximum r2 between two kept
#' SNVs, computed only inside the \code{pruneWinKb} window.
#' Default: \code{0.2}.
#'
#' @param minKb a single \code{numeric}, the minimum distance (in kb)
#' between two kept SNVs. Default: \code{50}.
#'
#' @param targetN a single \code{integer}, after the per-bin quotas, top up
#' to \code{targetN} SNVs genome-wide from the remaining ranked candidates.
#' \code{NA} means no top up. Default: \code{NA}.
#'
#' @param chunkSize a single positive \code{integer}, the number of SNVs
#' whose reference genotypes are read from the Reference GDS file at a time.
#' It bounds the memory used and does not change the result.
#' Default: \code{50000L}.
#'
#' @return The function returns a \code{RAIDSparam} an object with all the
#' RAIDS parameters updated.
#'
#' @details
#' The reference genotypes are read in three chunked passes: the QC and the
#' light pruning, the accumulation of P over the surviving SNVs (which holds
#' only a number of SNVs by K matrix), and the standardisation of the
#' \code{s} ranked candidates for the final de-correlation. Only that last
#' matrix is held in memory, and it is bounded by \code{s} rather than by
#' the number of candidate SNVs, so this function needs much less memory
#' than \code{\link{pruningSKFR}}() for the same profile.
#'
#' The ranking is deterministic. The only random step is the clustering of
#' the rows of Q when \code{targets} is "qrows"; the function does not set a
#' seed itself, so call \code{\link[base]{set.seed}}() before it to get
#' reproducible results in that case.
#'
#' @seealso \code{\link{pruningSKFR}}, \code{\link{pruningSKFRcM}}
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
#' ## Select the SNVs with the frequency-contrast score and save them in
#' ## the Profile GDS file. The Reference GDS file must hold the ADMIXTURE
#' ## matrices (the 'anchor.ref' and 'admixture.<K>' nodes).
#' pRAIDS <- pruningPQScore(pRAIDS, s=500L)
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
pruningPQScore <- function(pRAIDS, mapCM=NULL, cmField=NULL,
                           popField=fieldPopInRef(pRAIDS),
                           binCM=2, maf=0.01, maxMissing=0.05,
                           pruneR2=0.8, pruneWinKb=500,
                           pruneWinCM=NA_real_,
                           pruneRule=c("intersect", "majority", "union"),
                           admixId=anchorId(pRAIDS), admixNode=NULL,
                           anchorCol=NA_integer_, minCallRate=0,
                           kappa=2, contrast=c("kl", "js", "delta"),
                           lambda=NA_real_,
                           targets=c("components", "qrows"),
                           nTargets=24L, minSep=0.25,
                           nEffSource=c("anchor", "q"),
                           allocBlock=50L, allocAlpha=4,
                           prefilter=NA_integer_, s=5000L,
                           pqFloor=1L, pqCap=Inf,
                           perBin=2L, finalR2=0.2, minKb=50,
                           targetN=NA_integer_, chunkSize=50000L) {

    pruneRule  <- match.arg(pruneRule)
    contrast   <- match.arg(contrast)
    targets    <- match.arg(targets)
    nEffSource <- match.arg(nEffSource)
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
        stop("In pruningPQScore the profile \'", pedStudy(pRAIDS)$Name.ID[1],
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

    sample.ref <- read.gdsn(index.gdsn(gdsReference, "sample.ref"))
    sample.annot <- read.gdsn(index.gdsn(gdsReference, "sample.annot"))
    if (!(popField %in% colnames(sample.annot))) {
        stop("The column \'", popField, "\' is not in the sample.annot ",
             "node of the Reference GDS file\n")
    }
    sampleSel <- sample.ref == 1
    popLab <- as.character(sample.annot[[popField]][which(sampleSel)])

    ## The ADMIXTURE run: which column of "anchor.ref" and which Q node
    run <- pqAdmixtureRun(gdsReference=gdsReference, admixId=admixId,
                          admixNode=admixNode, anchorCol=anchorCol,
                          verbose=verb)

    anchorLab <- pqAnchorLabels(gdsReference=gdsReference,
                                anchorCol=run$anchorCol,
                                nRef=sum(sampleSel))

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
        stop("In pruningPQScore, the sample ", pedStudy(pRAIDS)$Name.ID[1],
             " doesn't have SNPs after filters\n")
    }

    Q <- pqReadAdmixtureQ(gdsReference=gdsReference, node=run$node,
                          idSeq=run$idSeq, verbose=verb)

    readGeno <- skfrGDSGenoReader(gdsReference, idxRef, sampleSel)
    pruned <- pqSelectFromReader(readGeno=readGeno, snpId=snpId,
                                 chr=snpChr, pos=snpPos, cM=cM,
                                 popLab=popLab, anchorLab=anchorLab, Q=Q,
                                 binCM=binCM, maf=maf,
                                 maxMissing=maxMissing, pruneR2=pruneR2,
                                 pruneWinKb=pruneWinKb,
                                 pruneWinCM=pruneWinCM, pruneRule=pruneRule,
                                 minCallRate=minCallRate, kappa=kappa,
                                 contrast=contrast, lambda=lambda,
                                 targets=targets, nTargets=nTargets,
                                 minSep=minSep, nEffSource=nEffSource,
                                 allocBlock=allocBlock, allocAlpha=allocAlpha,
                                 prefilter=prefilter, s=s, pqFloor=pqFloor,
                                 pqCap=pqCap, perBin=perBin,
                                 finalR2=finalR2, minKb=minKb,
                                 targetN=targetN, chunkSize=chunkSize,
                                 verbose=verb)

    gdsProfile <- openfn.gds(filename=fileGDSSample, readonly=FALSE)
    addGDSStudyPruning(gdsProfile=gdsProfile, pruned=pruned)
    closefn.gds(gdsfile=gdsProfile)

    return(pRAIDS)
}


#' @title Ancestry inference with the frequency-contrast (P/Q) SNV selection
#'
#' @description Runs the same ancestry inference as
#' \code{\link{ancestryInferenceSelPCAKNN}}(), with the SNVs selected by
#' \code{\link{pruningPQScore}}() instead of SKFR.
#'
#' @param pRAIDS a \code{RAIDSparam} an object with all the RAIDS
#' parameters.
#'
#' @param \ldots any argument of \code{\link{pruningPQScore}}() other than
#' \code{pRAIDS}, passed to the SNV selection.
#'
#' @return The function returns a \code{list} with the ancestry inference,
#' as \code{\link{ancestryInferenceSelPCAKNN}}() does.
#'
#' @seealso \code{\link{pruningPQScore}},
#' \code{\link{ancestryInferenceSelPCAKNN}}
#'
#' @examples
#'
#' ## Load the parameters of a RAIDS analysis
#' pRAIDS <- RAIDSparam()
#'
#' ## The inference is run with:
#' ## res <- ancestryInferencePQScorePCAKNN(pRAIDS=pRAIDS, s=5000L)
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @export
ancestryInferencePQScorePCAKNN <- function(pRAIDS=RAIDSparam(), ...) {
    pruningArgs <- list(...)
    pruningFUN <- function(p) do.call(pruningPQScore,
                                      c(list(pRAIDS=p), pruningArgs))
    return(ancestryInferencePCAKNNCore(pRAIDS=pRAIDS, pruningFUN=pruningFUN))
}


#' @title Identify the stored ADMIXTURE run of the Reference GDS file
#'
#' @description Resolves, from the "admixture.desc" node, the node holding
#' the Q matrix, the sequence identifier of the run and the column of
#' "anchor.ref" that carries the anchor group of each reference profile.
#'
#' @param gdsReference an object of class \link[gdsfmt]{gds.class}, the
#' opened Reference GDS file.
#' @param admixId a \code{character} string or \code{NULL}, the "id" of the
#' run in the "admixture.desc" node.
#' @param admixNode a \code{character} string or \code{NULL}, a node name
#' overriding the one implied by \code{admixId}.
#' @param anchorCol a single \code{integer} or \code{NA}, a column of
#' "anchor.ref" overriding the one implied by \code{admixId}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{list} with the entries \code{node}, \code{idSeq} and
#' \code{anchorCol}.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt index.gdsn read.gdsn ls.gdsn
#' @encoding UTF-8
#' @keywords internal
pqAdmixtureRun <- function(gdsReference, admixId=NULL, admixNode=NULL,
                           anchorCol=NA_integer_, verbose=FALSE) {
    nodes <- ls.gdsn(gdsReference)
    idSeq <- NULL
    node  <- admixNode
    col   <- anchorCol

    if ("admixture.desc" %in% nodes) {
        desc <- read.gdsn(index.gdsn(gdsReference, "admixture.desc"))
        if (is.data.frame(desc) && nrow(desc) > 0) {
            row <- 1L
            if (!is.null(admixId) && "id" %in% colnames(desc)) {
                hit <- which(as.character(desc$id) == as.character(admixId))
                if (length(hit) == 1) {
                    row <- hit
                } else if (verbose) {
                    message("pruningPQScore: the ADMIXTURE run '", admixId,
                            "' is not in admixture.desc, the first run is used")
                }
            }
            if ("id.seq" %in% colnames(desc)) idSeq <- desc$id.seq[row]
            if (is.null(node) && "K" %in% colnames(desc))
                node <- paste0("admixture.", desc$K[row])
            if (is.na(col) && "anchor.id" %in% colnames(desc))
                col <- as.integer(desc$anchor.id[row])
        }
    }

    if (is.null(node) || !(node %in% nodes)) {
        cand <- grep("^admixture\\.[0-9]+$", nodes, value=TRUE)
        if (length(cand) == 0)
            stop("No 'admixture.<K>' node in the Reference GDS file; the ",
                 "frequency-contrast score needs the ADMIXTURE matrices")
        node <- cand[which.max(as.integer(sub("^admixture\\.", "", cand)))]
    }
    if (is.na(col)) col <- 1L
    if (verbose)
        message("pruningPQScore: ADMIXTURE run '", node,
                "', anchor.ref column ", col)
    list(node=node, idSeq=idSeq, anchorCol=col)
}


#' @title Anchor group of each reference profile
#'
#' @description Reads one column of the "anchor.ref" node of the Reference
#' GDS file. A profile that is not anchored carries "-".
#'
#' @param gdsReference an object of class \link[gdsfmt]{gds.class}, the
#' opened Reference GDS file.
#' @param anchorCol a single \code{integer}, the column to read.
#' @param nRef a single \code{integer}, the number of reference profiles.
#'
#' @return a \code{character} vector of length \code{nRef}.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt index.gdsn read.gdsn ls.gdsn
#' @encoding UTF-8
#' @keywords internal
pqAnchorLabels <- function(gdsReference, anchorCol=1L, nRef) {
    if (!("anchor.ref" %in% ls.gdsn(gdsReference)))
        stop("No 'anchor.ref' node in the Reference GDS file; the ",
             "frequency-contrast score needs the anchor groups")
    anchor <- read.gdsn(index.gdsn(gdsReference, "anchor.ref"),
                        start=c(1, anchorCol), count=c(-1, 1))
    anchor <- as.character(anchor)
    if (length(anchor) != nRef)
        stop("anchor.ref has ", length(anchor), " rows but there are ", nRef,
             " reference profiles")
    if (length(setdiff(unique(anchor), "-")) < 2)
        stop("Column ", anchorCol, " of anchor.ref has fewer than 2 groups")
    anchor
}


#' @title Ancestry proportions (Q) of the reference profiles
#'
#' @description Reads the "admixture.<K>" node of the Reference GDS file and
#' names its columns from the "admixture.ag" node when that node describes
#' the same run.
#'
#' @param gdsReference an object of class \link[gdsfmt]{gds.class}, the
#' opened Reference GDS file.
#' @param node a \code{character} string, the node holding Q.
#' @param idSeq the sequence identifier of the run, or \code{NULL}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{matrix} with one row per reference profile and one column
#' per ancestry component.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt index.gdsn read.gdsn ls.gdsn objdesp.gdsn
#' @encoding UTF-8
#' @keywords internal
pqReadAdmixtureQ <- function(gdsReference, node, idSeq=NULL, verbose=FALSE) {
    nodes <- ls.gdsn(gdsReference)
    raw <- read.gdsn(index.gdsn(gdsReference, node))
    d   <- objdesp.gdsn(index.gdsn(gdsReference, node))$dim
    ## the node may be declared 3-D (n x K x 1) but read back 2-D
    Q <- matrix(as.vector(raw), nrow=d[1], ncol=d[2])

    ## "admixture.ag" is a data.frame(id.seq, column, ag) naming the columns
    ## of each stored run; keep the one whose column set matches this Q
    nm <- NULL
    if ("admixture.ag" %in% nodes) {
        ag <- read.gdsn(index.gdsn(gdsReference, "admixture.ag"))
        if (is.data.frame(ag) && all(c("column", "ag") %in% colnames(ag))) {
            if ("id.seq" %in% colnames(ag) && !is.null(idSeq))
                ag <- ag[ag$id.seq == idSeq, , drop=FALSE]
            if (nrow(ag) == ncol(Q) && setequal(ag$column, seq_len(ncol(Q))))
                nm <- as.character(ag$ag[order(ag$column)])
        }
    }
    colnames(Q) <- if (is.null(nm)) paste0("comp", seq_len(ncol(Q))) else nm

    rs <- rowSums(Q)
    if (any(abs(rs - 1) > 1e-3))
        warning(sum(abs(rs - 1) > 1e-3), " rows of Q do not sum to 1")
    if (verbose)
        message("Q from '", node, "': ", nrow(Q), " x ", ncol(Q), ", mass ",
                paste(sprintf("%s=%.1f", colnames(Q), colSums(Q)),
                      collapse=" "))
    Q
}


#' @title Frequency-contrast selection of the SNVs from a genotype reader
#'
#' @description Runs the whole frequency-contrast selection on the reference
#' samples: QC and light LD pruning (identical to
#' \code{\link{skfrSelectFromReader}}()), accumulation of the per-component
#' allele frequency matrix P, frequency-contrast score built from P and Q,
#' and the final greedy per-bin de-correlated selection.
#'
#' @param readGeno a \code{function} taking a vector of SNV indexes and
#' returning the matrix of reference genotypes of those SNVs.
#' @param snpId a \code{vector} with the identifier of each SNV.
#' @param chr,pos,cM \code{vector}s with the chromosome, the physical
#' position and the genetic position of each SNV.
#' @param popLab a \code{character} vector, the population of each reference
#' sample, used only by the light LD pruning.
#' @param anchorLab a \code{character} vector, the anchor group of each
#' reference sample ("-" when the sample is not anchored).
#' @param Q a \code{matrix}, the ancestry proportions of the reference
#' samples.
#' @param binCM,maf,maxMissing,pruneR2,pruneWinKb,pruneWinCM single
#' \code{numeric}.
#' @param pruneRule a \code{character} string.
#' @param minCallRate,kappa,lambda,minSep,allocAlpha single \code{numeric}.
#' @param contrast,targets,nEffSource \code{character} strings.
#' @param nTargets,allocBlock,prefilter,s,pqFloor,perBin,targetN,chunkSize
#' single \code{integer}.
#' @param pqCap,finalR2,minKb single \code{numeric}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{vector} with the identifiers of the selected SNVs.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqSelectFromReader <- function(readGeno, snpId, chr, pos, cM, popLab,
                               anchorLab, Q, binCM=2, maf=0.01,
                               maxMissing=0.05, pruneR2=0.8, pruneWinKb=500,
                               pruneWinCM=NA_real_, pruneRule="intersect",
                               minCallRate=0, kappa=2, contrast="kl",
                               lambda=NA_real_, targets="components",
                               nTargets=24L, minSep=0.25,
                               nEffSource="anchor", allocBlock=50L,
                               allocAlpha=4, prefilter=NA_integer_, s=5000L,
                               pqFloor=1L, pqCap=Inf, perBin=2L,
                               finalR2=0.2, minKb=50, targetN=NA_integer_,
                               chunkSize=50000L, verbose=FALSE) {

    if (!is.numeric(chunkSize) || length(chunkSize) != 1 || chunkSize < 1)
        stop("chunkSize must be a single positive number")
    if (length(pruneWinCM) != 1 ||
            !(is.na(pruneWinCM) || (is.numeric(pruneWinCM) && pruneWinCM > 0)))
        stop("pruneWinCM must be NA or a single positive number")
    if (!is.numeric(s) || length(s) != 1 || is.na(s) || s < 1)
        stop("s must be a single positive number")

    chr <- as.character(chr)
    pos <- as.numeric(pos)
    bin <- paste0(chr, ":", floor(cM / binCM))
    nSNV <- length(snpId)

    ## ---- pass 1: QC and light LD pruning, in chunks. Identical to the
    ## first step of skfrSelectFromReader(), without its supervised score:
    ## here the ranking comes from P and Q, not from the genotypes.
    keep <- pqLightPruning(readGeno=readGeno, chr=chr, pos=pos, cM=cM,
                           popLab=popLab, maf=maf, maxMissing=maxMissing,
                           pruneR2=pruneR2, pruneWinKb=pruneWinKb,
                           pruneWinCM=pruneWinCM, pruneRule=pruneRule,
                           chunkSize=chunkSize, verbose=verbose)
    sel <- which(keep)
    if (length(sel) == 0)
        stop("pruningPQScore: no SNV left after the light LD pruning")

    ## ---- pass 2: P, one chunk of SNVs at a time. Only a (number of SNVs
    ## by K) matrix of frequencies is held, never the genotypes.
    ag <- sort(setdiff(unique(anchorLab), "-"))
    agRows <- lapply(ag, function(x) which(anchorLab == x))
    names(agRows) <- ag
    nAnchor <- vapply(agRows, length, integer(1))
    if (verbose)
        message("P from the anchored reference profiles: ",
                paste(sprintf("%s(%d)", ag, nAnchor), collapse=" "))

    P    <- matrix(NA_real_, length(sel), length(ag), dimnames=list(NULL, ag))
    call <- matrix(NA_real_, length(sel), length(ag))
    for (cols in split(seq_along(sel), ceiling(seq_along(sel) / chunkSize))) {
        G <- readGeno(sel[cols])
        G <- matrix(as.numeric(G), nrow(G), ncol(G))
        G[G == 3] <- NA
        for (j in seq_along(ag)) {
            Gj   <- G[agRows[[j]], , drop=FALSE]
            nObs <- colSums(!is.na(Gj))
            ## a frequency is never diluted by the uncalled profiles: a
            ## missing genotype leaves both the numerator and the
            ## denominator
            P[cols, j]    <- colSums(Gj, na.rm=TRUE) / (2 * pmax(1L, nObs))
            call[cols, j] <- nObs / nrow(Gj)
        }
        rm(G)
    }
    cr <- apply(call, 1, min)
    ok <- !is.na(cr) & cr >= minCallRate & stats::complete.cases(P)
    if (verbose && any(!ok))
        message(sum(!ok), " SNVs without a usable frequency in every anchor ",
                "group, dropped")
    sel <- sel[ok]
    P   <- P[ok, , drop=FALSE]
    if (length(sel) == 0)
        stop("pruningPQScore: no SNV survived the P/Q scoring")

    ## ---- the frequency-contrast score itself
    score <- pqFrequencyContrastScore(P=P, Q=Q, nAnchor=nAnchor,
                                      kappa=kappa, contrast=contrast,
                                      lambda=lambda, targets=targets,
                                      nTargets=nTargets, minSep=minSep,
                                      nEffSource=nEffSource,
                                      allocBlock=allocBlock,
                                      allocAlpha=allocAlpha, nAlloc=s,
                                      verbose=verbose)

    snpId <- snpId[sel]; chr <- chr[sel]; pos <- pos[sel]
    cM <- cM[sel]; bin <- bin[sel]

    ## ---- optional prefilter, stratified by bin
    if (!is.na(prefilter) && prefilter < length(sel)) {
        topI <- sort(skfrSelectStratified(score, bin, prefilter,
                                          floorN=1L, capN=Inf))
        sel <- sel[topI]; snpId <- snpId[topI]; chr <- chr[topI]
        pos <- pos[topI]; cM <- cM[topI]; bin <- bin[topI]
        score <- score[topI]
        if (verbose)
            message("Prefilter (frequency contrast, stratified): ",
                    length(sel), " SNVs kept")
    }

    ## ---- the s best SNVs under the bin constraint, the stage SKFR fills
    ## in pruningSKFR(); here the ranking is already in hand
    cand <- sort(skfrSelectStratified(score, bin, min(s, length(sel)),
                                      pqFloor, pqCap))
    if (verbose)
        message("Frequency contrast: ", length(cand),
                " candidate SNVs over ", length(unique(bin[cand])), " bins")

    ## ---- pass 3: standardise the candidates only, for the final
    ## de-correlation
    if (verbose)
        message(sprintf("Final matrix: %d samples x %d SNVs (%.2f GB)",
                        length(popLab), length(cand),
                        8 * length(popLab) * length(cand) / 1024^3))
    Z <- matrix(0, length(popLab), length(cand))
    for (cols in split(seq_along(cand), ceiling(seq_along(cand) / chunkSize))) {
        G <- readGeno(sel[cand[cols]])
        G <- matrix(as.numeric(G), nrow(G), ncol(G))
        G[G == 3] <- NA
        Z[, cols] <- skfrImputeAndScale(G)
        rm(G)
    }

    ## ---- final greedy, de-correlated, per-bin selection
    selLocal <- skfrGreedyBinSelect(Z, score[cand], bin[cand], chr[cand],
                                    pos[cand], cM[cand], perBin, binCM,
                                    finalR2, minKb, pruneWinKb, targetN,
                                    verbose)
    snpId[sort(cand[selLocal])]
}


#' @title QC and light LD pruning within populations
#'
#' @description Walks the SNVs of each chromosome in window-coordinate
#' order, in chunks, applies the QC filter and the within-population greedy
#' LD pruning, and combines the per-population decisions with
#' \code{pruneRule}. The SNVs kept inside the window carry over to the next
#' chunk, so the result does not depend on \code{chunkSize}.
#'
#' @param readGeno a \code{function} taking a vector of SNV indexes and
#' returning the matrix of reference genotypes of those SNVs.
#' @param chr,pos,cM \code{vector}s with the chromosome, the physical
#' position and the genetic position of each SNV.
#' @param popLab a \code{character} vector, the population of each reference
#' sample.
#' @param maf,maxMissing,pruneR2,pruneWinKb,pruneWinCM single
#' \code{numeric}.
#' @param pruneRule a \code{character} string, "intersect", "majority" or
#' "union".
#' @param chunkSize a single \code{integer}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{logical} vector, one entry per SNV.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqLightPruning <- function(readGeno, chr, pos, cM, popLab, maf=0.01,
                           maxMissing=0.05, pruneR2=0.8, pruneWinKb=500,
                           pruneWinCM=NA_real_, pruneRule="intersect",
                           chunkSize=50000L, verbose=FALSE) {
    nSNV <- length(chr)
    pops  <- sort(unique(popLab))
    small <- pops[table(popLab)[pops] < 20]
    if (verbose)
        for (p in small)
            message(sprintf("  %s: fewer than 20 samples, skipped", p))
    pops <- setdiff(pops, small)
    if (length(pops) == 0)
        warning("pruningPQScore: no population with at least 20 samples, ",
                "the light LD pruning is skipped")
    popRows <- lapply(pops, function(p) which(popLab == p))
    names(popRows) <- pops
    perPop <- integer(length(pops))
    names(perPop) <- pops

    ## coordinate of the pruning window: physical position (bp) by default,
    ## genetic position (cM) when pruneWinCM is set
    useCM <- !is.na(pruneWinCM)
    coord <- if (useCM) as.numeric(cM) else pos
    win   <- if (useCM) pruneWinCM else pruneWinKb * 1000

    passQC <- logical(nSNV)
    keep   <- logical(nSNV)
    for (ch in unique(chr)) {
        idx <- which(chr == ch)
        idx <- if (useCM) idx[order(cM[idx], pos[idx])] else idx[order(pos[idx])]
        carry <- lapply(pops, function(p) list(Z=NULL, pos=numeric(0)))
        names(carry) <- pops
        for (b in split(idx, ceiling(seq_along(idx) / chunkSize))) {
            G <- readGeno(b)
            G <- matrix(as.numeric(G), nrow(G), ncol(G))
            G[G == 3] <- NA
            okQC <- skfrQCFilter(G, maf, maxMissing, verbose=FALSE)
            b    <- b[okQC]
            if (length(b) == 0) next
            G <- G[, okQC, drop=FALSE]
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
                            paste(pruneWinKb, "kb"), sum(keep)))
    }
    if (!any(passQC)) stop("pruningPQScore: no SNV left after QC")
    keep
}


#' @title Frequency-contrast score of each SNV from P and Q
#'
#' @description Shrinks P toward the Q-weighted background, contrasts every
#' pair of targets, corrects each contrast by its noise floor and turns the
#' greedy minimax allocation over the pairs into a per-SNV score.
#'
#' @param P a \code{matrix} with one row per SNV and one column per ancestry
#' component, the alternate allele frequency.
#' @param Q a \code{matrix} with one row per reference profile and one
#' column per ancestry component.
#' @param nAnchor a named \code{integer} vector, the number of profiles
#' anchored to each component.
#' @param kappa,lambda,minSep,allocAlpha single \code{numeric}.
#' @param contrast,targets,nEffSource \code{character} strings.
#' @param nTargets,allocBlock,nAlloc single \code{integer}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{numeric} vector, one score per row of \code{P}; a larger
#' score is a better SNV.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqFrequencyContrastScore <- function(P, Q, nAnchor, kappa=2, contrast="kl",
                                     lambda=NA_real_, targets="components",
                                     nTargets=24L, minSep=0.25,
                                     nEffSource="anchor", allocBlock=50L,
                                     allocAlpha=4, nAlloc=NULL,
                                     verbose=FALSE) {
    al <- pqAlignPQ(P, Q, verbose=verbose)
    P  <- al$P; Q <- al$Q

    w    <- colSums(Q) / sum(Q)
    nEff <- switch(nEffSource,
                   anchor = 2 * as.numeric(nAnchor[colnames(P)]),
                   q      = 2 * colSums(Q),
                   stop("nEffSource must be anchor or q"))
    names(nEff) <- colnames(P)
    if (verbose)
        message("Effective size (alleles, ", nEffSource, "): ",
                paste(sprintf("%s=%.0f", colnames(P), nEff), collapse=" "))

    Pstar <- pqShrinkP(P, nEff, w, kappa)
    if (verbose)
        message(sprintf("Shrinkage kappa = %g, pull per component: %s", kappa,
                        paste(sprintf("%s=%.1f%%", colnames(P),
                                      100 * kappa / (nEff + kappa)),
                              collapse=" ")))

    if (targets == "qrows") {
        tg    <- pqQTargets(Q, nTargets, minSep, verbose)
        FF    <- Pstar %*% t(tg)
        colnames(FF) <- rownames(tg)
        ## delta method: Var(f) = sum_k q_k^2 Var(P_k)
        nEffF <- 1 / as.vector((tg^2) %*% (1 / nEff))
    } else if (targets == "components") {
        FF <- Pstar; nEffF <- nEff
    } else {
        stop("targets must be components or qrows")
    }

    D  <- pqContrastMatrix(FF, nEffF, contrast, lambda, verbose=verbose)
    mm <- pqMinimaxOrder(D, n=if (is.null(nAlloc)) nrow(D) else nAlloc,
                         block=allocBlock, alpha=allocAlpha, verbose=verbose)
    pqOrderToScore(mm$order, nrow(D), tail=rowSums(D))
}


#' @title Align the columns of P and Q
#'
#' @description The two matrices must describe the same ancestry components
#' in the same order. They are aligned by column name; when the names do not
#' match, the alignment cannot be established and the function stops,
#' because nothing downstream would be meaningful.
#'
#' @param P,Q \code{matrix}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{list} with the entries \code{P} and \code{Q}.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqAlignPQ <- function(P, Q, verbose=FALSE) {
    if (ncol(P) != ncol(Q))
        stop("P has ", ncol(P), " columns and Q has ", ncol(Q))
    pn <- colnames(P); qn <- colnames(Q)
    if (!is.null(pn) && !is.null(qn) && setequal(pn, qn)) {
        if (verbose) message("P/Q columns aligned by name")
        return(list(P=P, Q=Q[, pn, drop=FALSE]))
    }
    stop("The columns of P (", paste(pn, collapse=", "), ") and of Q (",
         paste(qn, collapse=", "), ") do not match; the ancestry components ",
         "cannot be paired")
}


#' @title Shrink P toward the Q-weighted background
#'
#' @description A component built from few anchor profiles is pulled hard
#' toward the background frequency, one built from many is barely moved, so
#' a component resting on little evidence cannot produce a large contrast on
#' its own.
#'
#' @param P a \code{matrix} with one row per SNV and one column per
#' component.
#' @param nEff a \code{numeric} vector, the effective number of alleles
#' behind each column of \code{P}.
#' @param w a \code{numeric} vector, the background weight of each
#' component.
#' @param kappa a single \code{numeric}, the strength of the shrinkage in
#' alleles.
#'
#' @return a \code{matrix} with the same dimensions as \code{P}.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqShrinkP <- function(P, nEff, w, kappa=2) {
    pbar  <- as.vector(P %*% w)
    Pstar <- (sweep(P, 2, nEff, "*") + kappa * pbar) /
        rep(nEff + kappa, each=nrow(P))
    dimnames(Pstar) <- dimnames(P)
    Pstar
}


#' @title Allele-level Kullback-Leibler divergence
#' @param p,q \code{numeric} vectors of frequencies in (0, 1).
#' @return a \code{numeric} vector, in nats.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqKlAllele <- function(p, q) {
    p * log(p / q) + (1 - p) * log((1 - p) / (1 - q))
}


#' @title Allele-level Jensen-Shannon divergence
#' @param p,q \code{numeric} vectors of frequencies in (0, 1).
#' @return a \code{numeric} vector.
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqJsAllele <- function(p, q) {
    m <- 0.5 * (p + q)
    0.5 * pqKlAllele(p, m) + 0.5 * pqKlAllele(q, m)
}


#' @title Pairwise contrast matrix, corrected by the noise floor
#'
#' @description Builds the (number of SNVs by number of pairs) matrix of
#' divergences between the target frequencies. Two targets with equal true
#' frequencies still show a divergence of the order of
#' \code{(1/nEff_a + 1/nEff_b)/2} by sampling alone; over many SNVs the
#' largest such value is \code{lambda} times bigger, so that quantity is
#' subtracted and the result is clipped at zero.
#'
#' @param FF a \code{matrix} with one row per SNV and one column per target
#' frequency.
#' @param nEff a \code{numeric} vector, the effective number of alleles
#' behind each column of \code{FF}.
#' @param measure a \code{character} string, "kl", "js" or "delta".
#' @param lambda a single \code{numeric} or \code{NA}. \code{NA} uses
#' \code{qchisq(1 - 1/nSNV, 1)}; \code{0} disables the correction.
#' @param eps a single \code{numeric}, frequencies are clipped to
#' \code{[eps, 1 - eps]}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{matrix} with one row per SNV and one column per pair.
#'
#' @importFrom stats qchisq
#' @importFrom utils combn head
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqContrastMatrix <- function(FF, nEff, measure="kl", lambda=NA_real_,
                             eps=1e-6, verbose=FALSE) {
    nT <- ncol(FF)
    if (nT < 2) stop("Need at least two targets to contrast")
    FF <- pmin(pmax(FF, eps), 1 - eps)
    pr <- combn(nT, 2)
    if (is.na(lambda)) lambda <- qchisq(1 - 1 / nrow(FF), df=1)
    D   <- matrix(0, nrow(FF), ncol(pr))
    flo <- numeric(ncol(pr))
    for (i in seq_len(ncol(pr))) {
        a <- pr[1, i]; b <- pr[2, i]
        d <- switch(measure,
                    kl    = pqKlAllele(FF[, a], FF[, b]),
                    js    = pqJsAllele(FF[, a], FF[, b]),
                    delta = abs(FF[, a] - FF[, b]),
                    stop("contrast must be kl, js or delta"))
        flo[i] <- if (measure == "delta")
            sqrt(0.5 * (1 / nEff[a] + 1 / nEff[b]))
        else 0.5 * (1 / nEff[a] + 1 / nEff[b])
        D[, i] <- pmax(0, d - lambda * flo[i])
    }
    cn <- colnames(FF)
    if (is.null(cn)) cn <- paste0("t", seq_len(nT))
    colnames(D) <- paste0(cn[pr[1, ]], "/", cn[pr[2, ]])

    ## a pair that no SNV can inform would absorb all the weight of the
    ## minimax allocation and starve every other pair
    dead <- colSums(D) <= 0
    if (any(dead)) {
        if (verbose)
            message(sum(dead), " pair(s) with no achievable contrast dropped: ",
                    paste(head(colnames(D)[dead], 5), collapse=" "))
        D <- D[, !dead, drop=FALSE]
        if (ncol(D) == 0) stop("No pair of components carries any contrast")
    }
    if (verbose)
        message(sprintf("Contrast (%s), lambda = %.2f, %d pairs", measure,
                        lambda, ncol(D)))
    D
}


#' @title Representative ancestry vectors from the rows of Q
#'
#' @description Summarises the ancestry vectors of the reference profiles by
#' a small number of representatives, so the number of contrasted pairs
#' stays quadratic in that number rather than in the number of profiles. Two
#' representatives closer than \code{minSep} in L1 distance cannot be told
#' apart by any panel, so the smaller one is dropped.
#'
#' @param Q a \code{matrix} with one row per reference profile.
#' @param nTargets a single \code{integer}, the number of representatives
#' asked for.
#' @param minSep a single \code{numeric}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{matrix} with one row per representative, each row summing
#' to 1.
#'
#' @details The clustering uses random starts drawn from the current random
#' number generator. The function does not set a seed itself.
#'
#' @importFrom stats kmeans
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqQTargets <- function(Q, nTargets=24L, minSep=0.25, verbose=FALSE) {
    nTargets <- min(nTargets, nrow(Q))
    km <- kmeans(Q, centers=nTargets, iter.max=100, nstart=5)
    C  <- km$centers
    C  <- C / rowSums(C)
    sz <- as.integer(table(factor(km$cluster, levels=seq_len(nrow(C)))))
    keep <- integer(0)
    for (i in order(sz, decreasing=TRUE)) {
        if (length(keep) == 0 ||
                min(rowSums(abs(sweep(C[keep, , drop=FALSE], 2, C[i, ], "-")))) >= minSep)
            keep <- c(keep, i)
    }
    if (verbose && length(keep) < nrow(C))
        message(nrow(C) - length(keep), " representatives merged (L1 < ",
                minSep, ")")
    C <- C[sort(keep), , drop=FALSE]
    rownames(C) <- sprintf("q%02d", seq_len(nrow(C)))
    if (verbose) message("Q targets: ", nrow(C), " representatives")
    C
}


#' @title Greedy minimax allocation of the SNVs over the pairs
#'
#' @description Walks the SNVs in blocks. Within a block every pair has a
#' fixed weight \code{1 / (eps + I)^alpha}, where \code{I} is the
#' information already accumulated for that pair, and the SNVs are ranked by
#' the weighted sum of their contrasts. After each block the weights are
#' recomputed, so a pair that is already well served stops pulling and the
#' limiting pair takes over. Without this, a panel fills with the easiest
#' contrast and the hardest pair stays undetermined.
#'
#' @param D a \code{matrix} with one row per SNV and one column per pair.
#' @param n a single \code{integer}, the number of SNVs to allocate.
#' @param block a single \code{integer}, the number of SNVs picked between
#' two updates of the weights.
#' @param alpha a single \code{numeric}, how hard the allocation equalises.
#' @param minCapFrac a single \code{numeric}, a pair whose ceiling is below
#' this fraction of the median ceiling cannot be served by any panel and is
#' dropped from the allocation.
#' @param verbose a \code{logical}.
#'
#' @return a \code{list} with the entries \code{order} (the selection order
#' over the rows of \code{D}) and \code{info} (the information accumulated
#' per pair).
#'
#' @importFrom stats median
#' @importFrom utils head
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqMinimaxOrder <- function(D, n=nrow(D), block=50L, alpha=4,
                           minCapFrac=0.01, verbose=FALSE) {
    n <- min(n, nrow(D))
    ## ceiling of each pair: what it would accumulate if the whole budget
    ## went to it
    ceil <- apply(D, 2, function(x) sum(head(sort(x, decreasing=TRUE), n)))
    poor <- ceil < minCapFrac * median(ceil)
    if (any(poor)) {
        if (verbose)
            message(sum(poor), " pair(s) below ", minCapFrac,
                    " of the median ceiling dropped from the allocation: ",
                    paste(head(colnames(D)[poor], 5), collapse=" "))
        D <- D[, !poor, drop=FALSE]
        if (ncol(D) == 0) stop("Every pair is below the ceiling threshold")
    }
    nP  <- ncol(D)
    ## eps defaults to the information one block of typical SNVs brings to
    ## that pair, which makes the first block's weights scale-free instead
    ## of infinite
    eps <- pmax(block * colMeans(D), .Machine$double.eps)
    I   <- numeric(nP)
    left <- rep(TRUE, nrow(D))
    ord  <- integer(0)
    while (length(ord) < n) {
        w <- 1 / (eps + I)^alpha
        S <- as.vector(D %*% w)
        S[!left] <- -Inf
        take <- min(block, n - length(ord))
        pick <- head(order(S, decreasing=TRUE), take)
        pick <- pick[is.finite(S[pick])]
        if (length(pick) == 0) break
        ord <- c(ord, pick)
        left[pick] <- FALSE
        I <- I + colSums(D[pick, , drop=FALSE])
    }
    if (verbose) {
        message(sprintf("Minimax allocation: %d picks, pair information %.1f-%.1f (ratio %.1fx)",
                        length(ord), min(I), max(I),
                        if (min(I) > 0) max(I) / min(I) else Inf))
        message("  weakest pair: ", colnames(D)[which.min(I)],
                sprintf(" (%.1f)", min(I)), "   strongest: ",
                colnames(D)[which.max(I)], sprintf(" (%.1f)", max(I)))
    }
    list(order=ord, info=I)
}


#' @title Turn a selection order into a per-SNV score
#'
#' @description Every later stage expects a scalar score, so the minimax
#' order is converted into one. The SNVs the allocation never reached get a
#' score below every allocated one, ranked by their uncorrected total
#' contrast so they still form a sensible tail.
#'
#' @param ord an \code{integer} vector, the selection order.
#' @param nSNV a single \code{integer}, the number of SNVs.
#' @param tail a \code{numeric} vector or \code{NULL}, the fallback ranking
#' of the SNVs the allocation did not reach.
#'
#' @return a \code{numeric} vector of length \code{nSNV}.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqOrderToScore <- function(ord, nSNV, tail=NULL) {
    sc <- numeric(nSNV)
    sc[ord] <- length(ord):1 + (if (is.null(tail)) 0 else max(tail, 0))
    rest <- setdiff(seq_len(nSNV), ord)
    if (length(rest) > 0 && !is.null(tail))
        sc[rest] <- pmin(tail[rest], length(ord))
    sc
}
