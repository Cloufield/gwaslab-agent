# GenomicSEM 0.0.5 (lavaan 0.6-19) on the inputs written by genomic_sem_vs_genomicsem.py.
# Run from that directory: Rscript genomic_sem_vs_genomicsem.R <EAS LD score folder>
suppressMessages({library(GenomicSEM); library(lavaan); library(jsonlite)})
ld <- commandArgs(TRUE)[1]
tr <- c("ASTHMA", "AD", "AR")
tm <- list()
t0 <- proc.time()[3]
cs <- ldsc(traits = paste0("r_", tr, ".sumstats"), sample.prev = c(0.074, 0.0256, 0.0489),
           population.prev = c(0.07, 0.1, 0.3), ld = ld, wld = ld, trait.names = tr, stand = TRUE,
           ldsc.log = "r_ldsc")
tm$ldsc <- proc.time()[3] - t0
cf <- commonfactor(covstruc = cs, estimation = "DWLS")
ss <- sumstats(files = paste0("r_G_", tr, ".txt"), ref = "r_ref.txt", trait.names = tr,
               se.logit = rep(TRUE, 3), OLS = rep(FALSE, 3), linprob = rep(FALSE, 3))
# commonfactorGWAS stops the whole call when one SNP's matrix is singular: run blocks of 100
# SNPs and retry a failed block one SNP at a time, recording the SNPs that fail
blocks <- function(f) {
  out <- list(); bad <- c()
  for (lo in seq(1, nrow(ss), by = 100)) {
    idx <- lo:min(lo + 99, nrow(ss))
    r <- tryCatch(f(ss[idx, ]), error = function(e) NULL)
    if (is.null(r)) {
      for (i in idx) {
        r1 <- tryCatch(f(ss[i, ]), error = function(e) NULL)
        if (is.null(r1)) bad <- c(bad, ss$SNP[i]) else out[[length(out) + 1]] <- r1
      }
    } else out[[length(out) + 1]] <- r
  }
  list(res = do.call(rbind, out), bad = bad)
}
t0 <- proc.time()[3]
cg <- blocks(function(x) suppressWarnings(commonfactorGWAS(covstruc = cs, SNPs = x, parallel = FALSE)))
tm$cfgwas <- proc.time()[3] - t0
m <- "F1 =~ NA*ASTHMA + AD + AR\nF1 ~~ 1*F1\nF1 ~ SNP"
t0 <- proc.time()[3]
ug <- blocks(function(x) suppressWarnings(userGWAS(covstruc = cs, SNPs = x, model = m, parallel = FALSE,
                                                   Q_SNP = TRUE, sub = "F1~SNP")[[1]]))
tm$usergwas <- proc.time()[3] - t0
write(toJSON(list(S = unname(cs$S), V = cs$V, I = cs$I, cf = cf$results, cg = cg$res, cg_bad = cg$bad,
                  ug = ug$res, ug_bad = ug$bad, n_snp = nrow(ss), time = tm), digits = NA, na = "null"),
      "r_out.json")
