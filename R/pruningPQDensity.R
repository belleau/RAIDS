#' @title SNV selection by frequency contrast with a region-density cap
#'
#' @description A \code{pruningFUN} that runs exactly as
#' \code{\link{pruningPQScore}}() up to and including the greedy minimax
#' allocation of \code{s} SNVs, and then controls how many of the selected
#' SNVs may fall in any one region of the genetic map.
#'
#' The motivation is that the minimax allocation is positional-blind: it
#' ranks an SNV by how much contrast it adds between ancestry components and
#' never looks at where it sits. On a real profile the resulting panel is
#' close to uniform in physical distance yet extremely over-dispersed in
#' genetic distance, because recombination cold spots collapse tens of
#' megabases into a near-zero genetic span. Markers inside such a block are
#' effectively one locus, and the final r2 check cannot see it: it only
#' compares SNVs within \code{pruneWinKb}, so two markers 50 Mb apart in a
#' flat-map region are never tested against each other.
#'
#' @section Regions:
#' The regions are built by a greedy cover over the genetic map, not by
#' tiling it. Within a chromosome the SNVs are walked in \code{cM} order; the
#' first unassigned SNV opens a region spanning \code{regionCM} centiMorgans,
#' every SNV inside it joins that region, and the walk resumes at the first
#' SNV beyond it. The regions are therefore disjoint, exactly
#' \code{regionCM} wide and placed only where SNVs actually are, with gaps
#' between them. This is the classic greedy stabbing cover, so it uses the
#' smallest number of regions that covers every SNV, which makes the mean
#' occupancy a meaningful density reference instead of an artifact of where
#' the bin edges fell. A cluster is never split across two regions, and a
#' cold-spot block falls entirely inside one region for any
#' \code{regionCM > 0}.
#'
#' @section The cap:
#' A region may hold at most
#' \code{cap(n) = max(densityFloor, ceiling(densityTau * n / B))} SNVs, where
#' \code{B} is the number of regions and \code{n} the size of the panel. Since
#' removing SNVs lowers \code{n}, which lowers the cap, the constraint is
#' solved at its fixed point: the largest \code{n} with
#' \code{sum(pmin(counts, cap(n))) >= n}, found by binary search. That is the
#' minimum number of removals consistent with the density rule at the size the
#' panel actually ends up with. Fixing the denominator at the original count
#' instead would leave a panel that does not satisfy its own rule.
#'
#' \code{densityFloor} is what keeps the cap from emptying a cold spot: a
#' region of near-zero genetic width would otherwise be allowed almost
#' nothing, trading over-representation for no coverage at all. It defaults
#' to \code{perBin}, so the SNVs placed by the first two passes are never
#' removed by the cap.
#'
#' @section Where it acts:
#' The density control replaces the genome-wide top-up of
#' \code{\link{pruningPQScore}}(). That pass has no quota of any kind and is
#' what creates the over-representation in the first place, so the cap is
#' applied while the panel is filled rather than afterwards. A final
#' water-filling trim then enforces the cap at the realised panel size,
#' whatever path was taken, including when \code{targetN} is \code{NA} and no
#' top-up runs.
#'
#' @param pRAIDS a \code{RAIDSparam} an object with all the RAIDS parameters.
#'
#' @param regionCM a single \code{numeric}, the width in centiMorgans of the
#' regions the density cap is applied to. Default: \code{1}.
#'
#' @param densityTau a single \code{numeric}, how many times the mean
#' occupancy a region may hold. \code{1} is strict proportionality.
#' Default: \code{3}.
#'
#' @param densityFloor a single \code{integer} or \code{NA}, the smallest cap
#' any region may be given. \code{NA} uses \code{perBin}. Default:
#' \code{NA_integer_}.
#'
#' @inheritParams pruningPQScore
#'
#' @return a \code{RAIDSparam} object. The selected SNVs are written in the
#' "pruned.study" node of the Profile GDS file.
#'
#' @seealso \code{\link{pruningPQScore}} for the selection this one extends,
#' and \code{\link{ancestryInferencePQDensityPCAKNN}} for the full inference.
#'
#' @examples
#'
#' ## Load the parameters of a RAIDS analysis
#' pRAIDS <- RAIDSparam()
#'
#' ## The selection is run as a pruningFUN, usually through
#' ## ancestryInferencePQDensityPCAKNN():
#' ## res <- ancestryInferencePQDensityPCAKNN(pRAIDS=pRAIDS, s=5000L,
#' ##                                         regionCM=1, densityTau=3)
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @importFrom gdsfmt openfn.gds closefn.gds index.gdsn read.gdsn ls.gdsn
#' @importFrom gdsfmt objdesp.gdsn
#' @importFrom SNPRelate snpgdsOpen snpgdsClose
#' @importFrom rlang arg_match
#' @encoding UTF-8
#' @export
pruningPQDensity <- function(pRAIDS, mapCM=NULL, cmField=NULL,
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
                             targetN=NA_integer_,
                             regionCM=1, densityTau=3,
                             densityFloor=NA_integer_,
                             chunkSize=50000L) {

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
    pruned <- pqdSelectFromReader(readGeno=readGeno, snpId=snpId,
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
                                  allocBlock=allocBlock,
                                  allocAlpha=allocAlpha,
                                  prefilter=prefilter, s=s, pqFloor=pqFloor,
                                  pqCap=pqCap, perBin=perBin,
                                  finalR2=finalR2, minKb=minKb,
                                  targetN=targetN, regionCM=regionCM,
                                  densityTau=densityTau,
                                  densityFloor=densityFloor,
                                  chunkSize=chunkSize, verbose=verb)

    gdsProfile <- openfn.gds(filename=fileGDSSample, readonly=FALSE)
    addGDSStudyPruning(gdsProfile=gdsProfile, pruned=pruned)
    closefn.gds(gdsfile=gdsProfile)

    return(pRAIDS)
}


#' @title Ancestry inference with the density-capped frequency-contrast
#' selection
#'
#' @description Runs the same ancestry inference as
#' \code{\link{ancestryInferencePQScorePCAKNN}}(), with the SNVs selected by
#' \code{\link{pruningPQDensity}}() instead.
#'
#' @param pRAIDS a \code{RAIDSparam} an object with all the RAIDS parameters.
#'
#' @param \ldots any argument of \code{\link{pruningPQDensity}}() other than
#' \code{pRAIDS}, passed to the SNV selection.
#'
#' @return The function returns a \code{list} with the ancestry inference, as
#' \code{\link{ancestryInferenceSelPCAKNN}}() does.
#'
#' @seealso \code{\link{pruningPQDensity}},
#' \code{\link{ancestryInferencePQScorePCAKNN}}
#'
#' @examples
#'
#' ## Load the parameters of a RAIDS analysis
#' pRAIDS <- RAIDSparam()
#'
#' ## The inference is run with:
#' ## res <- ancestryInferencePQDensityPCAKNN(pRAIDS=pRAIDS, s=5000L,
#' ##                                         regionCM=1, densityTau=3)
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @export
ancestryInferencePQDensityPCAKNN <- function(pRAIDS=RAIDSparam(), ...) {
    pruningArgs <- list(...)
    pruningFUN <- function(p) do.call(pruningPQDensity,
                                      c(list(pRAIDS=p), pruningArgs))
    return(ancestryInferencePCAKNNCore(pRAIDS=pRAIDS, pruningFUN=pruningFUN))
}


#' @title Greedy cover of the genetic map by regions of a fixed width
#'
#' @description Within each chromosome the SNVs are walked in \code{cM}
#' order. The first SNV that does not yet belong to a region opens one
#' spanning \code{regionCM} centiMorgans from its own position; every SNV
#' inside that span joins it; the walk resumes at the first SNV beyond it.
#'
#' The regions are disjoint, exactly \code{regionCM} wide and anchored on the
#' data, so they do not tile the genome: stretches with no SNV are simply not
#' covered. Because each region is opened at the leftmost SNV still
#' uncovered, this is the greedy stabbing cover and uses the fewest regions
#' that cover every SNV.
#'
#' @param chr a \code{character} or \code{numeric} vector, the chromosome of
#' each SNV.
#' @param cM a \code{numeric} vector, the genetic position of each SNV.
#' @param regionCM a single \code{numeric}, the width of a region.
#'
#' @return an \code{integer} vector, the region index of each SNV.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqdRegions <- function(chr, cM, regionCM) {
    if (!is.numeric(regionCM) || length(regionCM) != 1 || is.na(regionCM) ||
            regionCM <= 0)
        stop("regionCM must be a single positive number")
    reg <- integer(length(chr))
    k   <- 0L
    for (ch in unique(chr)) {
        idx <- which(chr == ch)
        idx <- idx[order(cM[idx])]
        start <- NA_real_
        for (j in idx) {
            if (is.na(start) || cM[j] >= start + regionCM) {
                k     <- k + 1L
                start <- cM[j]
            }
            reg[j] <- k
        }
    }
    reg
}


#' @title Largest panel whose regions all respect the density cap
#'
#' @description The cap a region may hold depends on the size of the panel,
#' and removing SNVs makes the panel smaller, which tightens the cap again.
#' The function returns the fixed point: the largest \code{n} for which
#' keeping at most \code{cap(n)} SNVs per region still leaves \code{n} SNVs
#' available.
#'
#' \code{sum(pmin(counts, cap(n))) - n} is non-increasing in \code{n}, so the
#' crossing is found by binary search.
#'
#' @param counts an \code{integer} vector, the number of SNVs currently in
#' each region.
#' @param tau a single \code{numeric}, how many times the mean occupancy a
#' region may hold.
#' @param floorN a single \code{integer}, the smallest cap a region may be
#' given.
#'
#' @return a \code{list} with \code{n}, the size of the panel, and
#' \code{cap}, the per-region ceiling at that size.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqdCapWaterfill <- function(counts, tau, floorN) {
    B <- length(counts)
    N <- sum(counts)
    if (B == 0L) return(list(n=0L, cap=floorN))
    capAt <- function(n) max(floorN, ceiling(tau * n / B))
    f     <- function(n) sum(pmin(counts, capAt(n)))
    if (f(N) >= N) return(list(n=N, cap=capAt(N)))
    lo <- 0L
    hi <- N
    while (lo < hi) {
        mid <- (lo + hi + 1L) %/% 2L
        if (f(mid) >= mid) lo <- mid else hi <- mid - 1L
    }
    list(n=lo, cap=capAt(lo))
}


#' @title Final selection with a per-region density cap
#'
#' @description Runs the same first two passes as
#' \code{skfrGreedyBinSelect}() - one SNV per sub-interval, then a top-up to
#' \code{perBin} per bin - and replaces its genome-wide top-up by one that
#' refuses an SNV whose region is already full. A water-filling trim then
#' enforces the cap at the size the panel reached.
#'
#' @param Z a \code{matrix} of standardised genotypes, samples by SNVs.
#' @param score a \code{numeric} vector, the score of each candidate.
#' @param bin,chr,pos,cM \code{vector}s describing each candidate.
#' @param perBin,binCm,r2max,minKb,winKb,targetN as in
#' \code{skfrGreedyBinSelect}().
#' @param regionCM,densityTau,densityFloor single \code{numeric}.
#' @param maxRound a single \code{integer}, the most top-up/trim rounds.
#' @param verbose a \code{logical}.
#'
#' @return an \code{integer} vector, the indexes of the selected candidates.
#'
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqdGreedySelect <- function(Z, score, bin, chr, pos, cM, perBin, binCm,
                            r2max, minKb, winKb, targetN=NA_integer_,
                            regionCM=1, densityTau=3,
                            densityFloor=NA_integer_, maxRound=4L,
                            verbose=FALSE) {
    n     <- nrow(Z)
    win   <- winKb * 1000
    minBp <- minKb * 1000
    if (is.na(densityFloor)) densityFloor <- perBin
    densityFloor <- max(1L, as.integer(densityFloor))

    acceptable <- function(j, kept) {
        near <- kept[chr[kept] == chr[j] & abs(pos[kept] - pos[j]) <= win]
        if (length(near) == 0) return(TRUE)
        if (min(abs(pos[near] - pos[j])) < minBp) return(FALSE)
        r <- as.vector(crossprod(Z[, j], Z[, near])) / (n - 1)
        max(r^2) <= r2max
    }

    ## regions of the genetic map, built once over every candidate
    reg  <- pqdRegions(chr, cM, regionCM)
    nReg <- max(reg)
    if (verbose)
        message(sprintf("Density regions: %d regions of %g cM over %d candidates",
                        nReg, regionCM, length(reg)))

    keptAll <- integer(0)

    ## pass 1: one SNV per sub-interval of width binCm / perBin
    subW   <- binCm / perBin
    subbin <- paste0(chr, ":", floor(cM / subW))
    for (sb in unique(subbin)) {
        cand <- which(subbin == sb)
        cand <- cand[order(score[cand], decreasing=TRUE)]
        for (j in cand) if (acceptable(j, keptAll)) {
            keptAll <- c(keptAll, j); break
        }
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
                if (acceptable(j, keptAll)) {
                    keptAll <- c(keptAll, j); took <- took + 1L
                }
            }
        }
        if (verbose)
            message(sprintf("Bin top-up to %d/bin: %d SNPs over %d bins",
                            perBin, length(keptAll), length(unique(bin))))
    }

    ## the cap implied by a panel of the given size, at its fixed point
    capOf <- function(kept) {
        occ    <- sort(unique(reg[kept]))
        counts <- tabulate(match(reg[kept], occ), nbins=length(occ))
        c(pqdCapWaterfill(counts, densityTau, densityFloor), list(occ=occ,
                                                                 counts=counts))
    }

    ## remove the surplus of every over-full region, lowest score first
    trimToCap <- function(kept) {
        st   <- capOf(kept)
        over <- which(st$counts > st$cap)
        if (length(over) == 0) return(list(kept=kept, cap=st$cap, dropped=0L))
        drop <- integer(0)
        for (i in over) {
            inReg <- kept[reg[kept] == st$occ[i]]
            inReg <- inReg[order(score[inReg], decreasing=TRUE)]
            drop  <- c(drop, inReg[-seq_len(st$cap)])
        }
        list(kept=setdiff(kept, drop), cap=st$cap, dropped=length(drop))
    }

    ## walk the remaining candidates by score, refusing a full region
    topUp <- function(kept, capTop) {
        held    <- tabulate(reg[kept], nbins=nReg)
        rest    <- setdiff(order(score, decreasing=TRUE), kept)
        blocked <- 0L
        for (j in rest) {
            if (length(kept) >= targetN) break
            if (held[reg[j]] >= capTop) { blocked <- blocked + 1L; next }
            if (acceptable(j, kept)) {
                kept <- c(kept, j)
                held[reg[j]] <- held[reg[j]] + 1L
            }
        }
        list(kept=kept, blocked=blocked)
    }

    ## pass 3: top-up and trim, alternating until the panel stops growing.
    ## The first cap comes from targetN, which is only an upper bound on what
    ## the de-correlation can actually fit; once the realised size is known
    ## the cap tightens, and the next round spends the budget on regions that
    ## still have room instead of on SNVs the trim would discard.
    if (!is.na(targetN) && length(keptAll) < targetN) {
        capTop <- max(densityFloor, ceiling(densityTau * targetN / nReg))
        for (round in seq_len(maxRound)) {
            before <- length(keptAll)
            tu     <- topUp(keptAll, capTop)
            tr     <- trimToCap(tu$kept)
            keptAll <- tr$kept
            if (verbose)
                message(sprintf("Density round %d (cap %d/region): %d SNPs, %d refused, %d trimmed",
                                round, capTop, length(keptAll), tu$blocked,
                                tr$dropped))
            ## the cap can only widen as the panel grows, so this terminates
            capTop <- tr$cap
            if (length(keptAll) <= before) break
        }
    }

    ## guarantee the invariant whatever path was taken, including targetN = NA
    tr <- trimToCap(keptAll)
    keptAll <- tr$kept
    if (verbose)
        message(sprintf("Density cap %d/region over %d regions: %d removed, %d SNPs kept",
                        tr$cap, length(unique(reg[keptAll])), tr$dropped,
                        length(keptAll)))
    sort(keptAll)
}


#' @title Frequency-contrast selection with the density cap, from a reader
#'
#' @description Identical to \code{pqSelectFromReader}() up to and including
#' the greedy minimax allocation of \code{s} SNVs, then hands the candidates
#' to \code{\link{pqdGreedySelect}}() instead of
#' \code{skfrGreedyBinSelect}(), so the final panel respects a per-region
#' density cap.
#'
#' @param readGeno a \code{function} taking a vector of SNV indexes and
#' returning the matrix of reference genotypes of those SNVs.
#' @param snpId,chr,pos,cM \code{vector}s describing each SNV.
#' @param popLab,anchorLab \code{character} vectors, the population and the
#' anchor group of each reference profile.
#' @param Q a \code{matrix} of ancestry proportions.
#' @param binCM,maf,maxMissing,pruneR2,pruneWinKb,pruneWinCM single
#' \code{numeric}.
#' @param pruneRule,contrast,targets,nEffSource \code{character} strings.
#' @param minCallRate,kappa,lambda,minSep,allocAlpha,pqCap,finalR2,minKb
#' single \code{numeric}.
#' @param regionCM,densityTau single \code{numeric}.
#' @param nTargets,allocBlock,prefilter,s,pqFloor,perBin,targetN,densityFloor,chunkSize
#' single \code{integer}.
#' @param verbose a \code{logical}.
#'
#' @return a \code{vector} with the identifiers of the selected SNVs.
#'
#' @importFrom stats complete.cases
#' @author Pascal Belleau, Astrid Deschênes and Alexander Krasnitz
#' @encoding UTF-8
#' @keywords internal
pqdSelectFromReader <- function(readGeno, snpId, chr, pos, cM, popLab,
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
                                regionCM=1, densityTau=3,
                                densityFloor=NA_integer_,
                                chunkSize=50000L, verbose=FALSE) {

    if (!is.numeric(chunkSize) || length(chunkSize) != 1 || chunkSize < 1)
        stop("chunkSize must be a single positive number")
    if (length(pruneWinCM) != 1 ||
            !(is.na(pruneWinCM) || (is.numeric(pruneWinCM) && pruneWinCM > 0)))
        stop("pruneWinCM must be NA or a single positive number")
    if (!is.numeric(s) || length(s) != 1 || is.na(s) || s < 1)
        stop("s must be a single positive number")
    if (!is.numeric(densityTau) || length(densityTau) != 1 ||
            is.na(densityTau) || densityTau <= 0)
        stop("densityTau must be a single positive number")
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

    ## ---- final greedy selection, with the per-region density cap in place
    ## of the unconstrained genome-wide top-up
    selLocal <- pqdGreedySelect(Z=Z, score=score[cand], bin=bin[cand],
                                chr=chr[cand], pos=pos[cand], cM=cM[cand],
                                perBin=perBin, binCm=binCM, r2max=finalR2,
                                minKb=minKb, winKb=pruneWinKb,
                                targetN=targetN, regionCM=regionCM,
                                densityTau=densityTau,
                                densityFloor=densityFloor, verbose=verbose)
    snpId[sort(cand[selLocal])]
}
