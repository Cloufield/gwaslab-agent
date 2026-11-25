# Independent reference from PLINK 1.9 profiles, using the tutorial's height models.
pcs <- read.table("pcs.eigenvec", col.names=c("FID", "IID", paste0("PC", 1:6)))
samples <- merge(read.delim("traits.tsv"), pcs, by=c("FID", "IID"))
baseline <- lm(Height ~ Sex + PC1 + PC2 + PC3 + PC4 + PC5 + PC6, data=samples)
r0 <- summary(baseline)$r.squared
results <- lapply(c("0.001", "0.05", "0.1", "0.2", "0.3", "0.4", "0.5"), function(p) {
    profile <- read.table(paste0("native.", p, ".profile"), header=TRUE)
    data <- merge(samples, profile[c("FID", "IID", "SCORE")], by=c("FID", "IID"))
    full <- update(baseline, . ~ . + SCORE, data=data)
    r1 <- summary(full)$r.squared
    estimate <- coef(summary(full))["SCORE", ]
    data.frame(SCORE=p, N=nobs(full), R2_NULL=r0, R2_FULL=r1, DELTA_R2=r1-r0,
               BETA=estimate[1], SE=estimate[2], P=estimate[4], row.names=NULL)
})
write.table(do.call(rbind, results), "models.tsv", sep="\t", quote=FALSE, row.names=FALSE)
