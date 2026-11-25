# Regenerate with R >= 4.4 and TwoSampleMR v0.7.14:
# Rscript test/_support/two_sample_mr_reference.R test/golden/two_sample_mr.json
# An optional second argument is the path to the pinned checkout's R directory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2, getRversion() >= "4.4.0")
if (length(args) == 2) {
    for (file in c("read_data.R", "harmonise.R", "add_rsq.r", "mr.R", "mr_mode.R",
                   "heterogeneity.R", "singlesnp.R", "leaveoneout.R", "steiger.R")) {
        source(file.path(args[2], file))
    }
} else {
    library(TwoSampleMR)
    stopifnot(packageVersion("TwoSampleMR") == "0.7.14")
}

pair <- data.frame(
    SNP = paste0("rs", 101:106),
    beta.exposure = c(0.08, -0.12, 0.15, 0.09, -0.14, 0.113),
    se.exposure = c(0.012, 0.016, 0.014, 0.010, 0.018, 0.012),
    eaf.exposure = c(0.16, 0.23, 0.40, 0.21, 0.32, 0.12),
    samplesize.exposure = 26000,
    beta.outcome = c(0.034, -0.03, 0.022, 0.04, -0.02, 0.002),
    se.outcome = c(0.017, 0.012, 0.020, 0.011, 0.011, 0.022),
    eaf.outcome = c(0.17, 0.24, 0.39, 0.22, 0.33, 0.13),
    samplesize.outcome = 19000,
    exposure = "Exposure", outcome = "Outcome",
    id.exposure = "Exposure", id.outcome = "Outcome",
    mr_keep = TRUE
)
pair$r.exposure <- with(pair, get_r_from_bsen(beta.exposure, se.exposure, samplesize.exposure))
pair$r.outcome <- with(pair, get_r_from_bsen(beta.outcome, se.outcome, samplesize.outcome))
pair$pval.exposure <- with(pair, 2 * pnorm(-abs(beta.exposure / se.exposure)))
pair$pval.outcome <- with(pair, 2 * pnorm(-abs(beta.outcome / se.outcome)))

methods <- c("mr_ivw", "mr_simple_mode", "mr_weighted_median", "mr_egger_regression",
             "mr_ivw_mre", "mr_weighted_mode")
set.seed(193)
tables <- list(
    mr = mr(pair, method_list = methods),
    heterogeneity = mr_heterogeneity(pair),
    pleiotropy = mr_pleiotropy_test(pair),
    singlesnp = mr_singlesnp(pair),
    leaveoneout = mr_leaveoneout(pair),
    directionality = directionality_test(pair)
)
binary_pair <- pair
binary_pair$r.outcome <- with(pair, get_r_from_lor(
    beta.outcome, eaf.outcome, 7000, 12000, 0.12, model = "logit", correction = FALSE
))
pn <- data.frame(p = c(1, 0.99, 0.5, 0.05, 1e-5, 1e-20, 1e-100, 1e-300), n = 5000)
pn$r2 <- with(pn, get_r_from_pn(p, n)^2)

# Supply the actual draws to both languages to compare bootstrap algorithms.
nboot <- 16L
n <- nrow(pair)
bootstrap_parameters <- default_parameters()
bootstrap_parameters$nboot <- nboot
fit <- function(method) with(pair, get(method)(beta.exposure, beta.outcome,
                                               se.exposure, se.outcome, bootstrap_parameters))
draws <- function(mu, se) {
    matrix(rnorm(nboot * n, rep(mu, each = nboot), rep(se, each = nboot)), nrow = nboot)
}
set.seed(351)
median_se <- fit("mr_weighted_median")$se
set.seed(351)
draw_x <- with(pair, draws(beta.exposure, se.exposure))
draw_y <- with(pair, draws(beta.outcome, se.outcome))
ratio_se <- with(pair, sqrt(se.outcome^2 / beta.exposure^2 +
                            beta.outcome^2 * se.exposure^2 / beta.exposure^4))
set.seed(659)
simple_mode_se <- fit("mr_simple_mode")$se
set.seed(659)
weighted_mode_se <- fit("mr_weighted_mode")$se
set.seed(659)
mode_draws <- with(pair, draws(beta.outcome / beta.exposure, ratio_se))

jsonlite::write_json(list(
    two_sample_mr = "0.7.14", r = as.character(getRversion()),
    input = pair[, c("SNP", "beta.exposure", "se.exposure", "eaf.exposure", "samplesize.exposure",
                      "beta.outcome", "se.outcome", "eaf.outcome", "samplesize.outcome")],
    tables = tables, binary_directionality = directionality_test(binary_pair),
    snp_r2 = list(exposure = pair$r.exposure^2, outcome = pair$r.outcome^2,
                  binary_outcome = binary_pair$r.outcome^2),
    pn = pn,
    bootstrap = list(
        median_draws = draw_y / draw_x, mode_draws = mode_draws,
        median_se = median_se, simple_mode_se = simple_mode_se, weighted_mode_se = weighted_mode_se
    )
), args[1], auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
