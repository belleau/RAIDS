// Windowed greedy LD pruning kernel used by the SKFR SNV selection
// (pruningSKFR). Same algorithm as skfrGreedyLDPruneR() in R/pruningSKFR.R,
// the two give identical results.
#include <Rcpp.h>
#include <vector>
using namespace Rcpp;

// Z      standardised genotype matrix, samples x SNVs
// chr    chromosome index of each SNV
// pos    position of each SNV
// ord    0-based order in which the SNVs are walked
// r2max  maximum r2 with an SNV already kept
// win    window (bp); SNVs further apart are never compared
// sorted TRUE when ord is sorted by (chr, pos), which lets the scan of the
//        kept SNVs stop as soon as it leaves the window
// [[Rcpp::export(name = ".skfrPruneCpp")]]
LogicalVector skfrPruneCpp(NumericMatrix Z, IntegerVector chr,
                           NumericVector pos, IntegerVector ord,
                           double r2max, double win, bool sorted) {
    int n = Z.nrow(), p = Z.ncol();
    if (chr.size() != p || pos.size() != p)
        stop("chr and pos must have one entry per column of Z");
    LogicalVector keep(p);
    std::vector<int> kept;
    kept.reserve(p);
    double denom = n - 1.0;
    for (R_xlen_t a = 0; a < ord.size(); a++) {
        int j = ord[a];
        if (j < 0 || j >= p) stop("ord out of range");
        bool ok = true;
        for (int t = (int)kept.size() - 1; t >= 0; t--) {
            int q = kept[t];
            if (chr[q] != chr[j]) { if (sorted) break; else continue; }
            double d = pos[j] - pos[q];
            if (d < 0) d = -d;
            if (d > win) { if (sorted) break; else continue; }
            const double *zj = &Z(0, j), *zq = &Z(0, q);
            double s = 0.0;
            for (int i = 0; i < n; i++) s += zj[i] * zq[i];
            double r = s / denom;
            if (r * r > r2max) { ok = false; break; }
        }
        if (ok) { keep[j] = true; kept.push_back(j); }
    }
    return keep;
}
