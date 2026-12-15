####################################################################################
# Editor second-round analyses (2026-12-15), DIAB-D-26-04652 R2
#  E1: model comparison -- HbA1c, FPG, high-HGI (>=P90) individually and in
#      combinations: logLik, AIC, likelihood-ratio tests for nested models,
#      Harrell C-index per model (CHARLS 2011 main set + ELSA W2)
#  E2: alternative percentile thresholds (P85, P90, P95) for the binary HGI
#      exposure, M3-adjusted and M3+HbA1c (key-test) specifications, in the two
#      independent sets and their non-diabetic subsets (exploratory)
#  E3: cross-cohort pooling of the HbA1c-adjusted (key-test) estimates from the
#      two independent sets (fixed effect + DerSimonian-Laird random effects)
# Inputs : freeze_20261120/data/{charls,elsa}
# Outputs: results/E1_model_comparison_20261215.csv
#          results/E1_lrt_pairs_20261215.csv
#          results/E2_threshold_sensitivity_20261215.csv
#          results/E3_pooled_hba1c_adjusted_20261215.csv
#          results/E_log_20261215.txt  (console mirror)
####################################################################################

rm(list = ls()); gc()
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({ library(survival); library(dplyr) })
BASE <- "D:/CHARLS/HGI_stroke/freeze_20261120"
OUT  <- file.path(BASE, "results")
set.seed(20260903)

logf <- file.path(OUT, "E_log_20261215.txt")
sink(logf, split = TRUE)
on.exit({ sink(NULL) }, add = TRUE)

cov_m3 <- c("age","sex","urban","edu","htn","dm","dyslip","heart","sbp","crp","tg","hdl")
adj3   <- paste(cov_m3, collapse = " + ")

grab <- function(fit, term) {
  ci <- summary(fit)$conf.int[term, , drop = FALSE]
  p  <- summary(fit)$coefficients[term, "Pr(>|z|)"]
  data.frame(term = term, HR = round(ci[,1], 4), lo = round(ci[,3], 4),
             hi = round(ci[,4], 4), P = signif(p, 4))
}

cindex <- function(fit) {
  cc <- concordance(fit)
  c(C = as.numeric(cc$concordance), se = sqrt(as.numeric(cc$var)))
}

## =================================================================================
## load the two independent sets (identical construction to the frozen scripts)
## =================================================================================
d <- read.csv(file.path(BASE, "data/charls/analytic_hgi_baseline_w6.csv"),
              colClasses = c(ID = "character"))
CUT_P90 <- as.numeric(quantile(d$hgi, 0.9,  na.rm = TRUE))
CUT_P85 <- as.numeric(quantile(d$hgi, 0.85, na.rm = TRUE))
CUT_P95 <- as.numeric(quantile(d$hgi, 0.95, na.rm = TRUE))
d <- d %>% mutate(hgi_hi_p90 = as.integer(hgi >= CUT_P90),
                  hgi_hi_p85 = as.integer(hgi >= CUT_P85),
                  hgi_hi_p95 = as.integer(hgi >= CUT_P95))
dmain <- d %>% filter(complete.cases(across(all_of(
  c(cov_m3, "hgi", "hba1c", "incident_stroke6", "fu_v2")))))
cat("CHARLS main set:", nrow(dmain), "n; events", sum(dmain$incident_stroke6),
    "(anchor 8,684 / 852)\n")
cat("CHARLS HGI cutoffs: P85 =", round(CUT_P85,4), "; P90 =", round(CUT_P90,4),
    "; P95 =", round(CUT_P95,4), "\n")

ndm_c <- dmain %>% filter(diabetes == 0)
cat("CHARLS non-DM set:", nrow(ndm_c), "n; events", sum(ndm_c$incident_stroke6),
    "(anchor 7,283 / 681)\n")

e <- read.csv(file.path(BASE, "data/elsa/analytic_elsa_hgi_baseline_w2.csv"))
## frozen P90 column (hgi_hi_p90, defined on the n = 3,062 parent sample) is kept
## as-is; P85/P95 cutoffs are taken from the same parent sample (rebuilt by
## code/elsa/ELSA_parent_cutoffs_20261215.R)
ecuts <- read.csv(file.path(BASE, "results/elsa/ELSA_parent_cutoffs_20261215.csv"))
eCUT_P85 <- ecuts$cutoff[ecuts$percentile == "P85"]
eCUT_P90 <- ecuts$cutoff[ecuts$percentile == "P90"]
eCUT_P95 <- ecuts$cutoff[ecuts$percentile == "P95"]
stopifnot(abs(eCUT_P90 - 0.4546362) < 1e-6,
          abs(min(e$hgi[e$hgi_hi_p90 == 1]) - eCUT_P90) < 1e-3)
e <- e %>% mutate(hgi_hi_p85 = as.integer(hgi >= eCUT_P85),
                  hgi_hi_p95 = as.integer(hgi >= eCUT_P95))
cat("ELSA W2 set:", nrow(e), "n; events", sum(e$incident_stroke),
    "(anchor 2,577 / 176)\n")
cat("ELSA parent-sample cutoffs: P85 =", round(eCUT_P85,4), "; P90 =", round(eCUT_P90,4),
    "; P95 =", round(eCUT_P95,4), "\n")

en <- e %>% mutate(ndm = as.integer(dm == 0 & hba1c < 6.5 & fglu < 7.0)) %>%
  filter(ndm == 1)
cat("ELSA W2 non-DM set:", nrow(en), "n; events", sum(en$incident_stroke),
    "(anchor 2,474 / 164)\n")

## =================================================================================
## E1. model comparison: logLik / AIC / LRT / C-index
## =================================================================================
run_ladder <- function(tag, data, surv, hi_var, a1c_var, fpg_var, covs) {
  adj <- paste(covs, collapse = " + ")
  cat("\n==================== E1:", tag, "====================\n")
  fits <- list(
    base          = coxph(as.formula(paste(surv, "~", adj)), data = data),
    plus_HbA1c    = coxph(as.formula(paste(surv, "~", a1c_var, "+", adj)), data = data),
    plus_FPG      = coxph(as.formula(paste(surv, "~", fpg_var, "+", adj)), data = data),
    plus_highHGI  = coxph(as.formula(paste(surv, "~", hi_var, "+", adj)), data = data),
    HbA1c_FPG     = coxph(as.formula(paste(surv, "~", a1c_var, "+", fpg_var, "+", adj)), data = data),
    HbA1c_highHGI = coxph(as.formula(paste(surv, "~", hi_var, "+", a1c_var, "+", adj)), data = data),
    FPG_highHGI   = coxph(as.formula(paste(surv, "~", hi_var, "+", fpg_var, "+", adj)), data = data),
    triple        = coxph(as.formula(paste(surv, "~", hi_var, "+", a1c_var, "+", fpg_var, "+", adj)), data = data)
  )
  tab <- data.frame(
    set = tag, model = names(fits),
    logLik = sapply(fits, function(f) as.numeric(logLik(f))),
    AIC    = sapply(fits, AIC))
  cx <- t(sapply(fits, cindex))
  tab$C_index <- round(cx[, "C"], 4)
  tab$C_se    <- round(cx[, "se"], 4)
  tab$dAIC_vs_base <- round(tab$AIC - tab$AIC[tab$model == "base"], 2)
  print(tab, row.names = FALSE)

  ## nested LRT pairs (df = 1 each)
  pairs <- list(
    c("base",          "plus_HbA1c"),
    c("base",          "plus_FPG"),
    c("base",          "plus_highHGI"),
    c("plus_HbA1c",    "HbA1c_FPG"),
    c("plus_HbA1c",    "HbA1c_highHGI"),   # key: does high HGI add beyond HbA1c?
    c("plus_FPG",      "FPG_highHGI"),     # does high HGI add beyond FPG?
    c("plus_FPG",      "HbA1c_FPG"),
    c("HbA1c_FPG",     "triple")           # does high HGI add beyond HbA1c + FPG?
  )
  lrt <- do.call(rbind, lapply(pairs, function(pr) {
    ll0 <- as.numeric(logLik(fits[[pr[1]]]))
    ll1 <- as.numeric(logLik(fits[[pr[2]]]))
    chi <- 2 * (ll1 - ll0)
    data.frame(set = tag, reduced = pr[1], full = pr[2], df = 1,
               LRT_chi2 = round(chi, 3), P = signif(pchisq(chi, df = 1, lower.tail = FALSE), 4))
  }))
  cat("-- nested likelihood-ratio tests (df = 1) --\n")
  print(lrt, row.names = FALSE)
  list(tab = tab, lrt = lrt, fits = fits)
}

e1_c <- run_ladder("CHARLS 2011 main", dmain, "Surv(fu_v2, incident_stroke6)",
                   "hgi_hi_p90", "hba1c", "glu", cov_m3)
e1_e <- run_ladder("ELSA W2", e, "Surv(fu_mid, incident_stroke)",
                   "hgi_hi_p90", "hba1c", "fglu", cov_m3)

E1_tab <- bind_rows(e1_c$tab, e1_e$tab)
E1_lrt <- bind_rows(e1_c$lrt, e1_e$lrt)
write.csv(E1_tab, file.path(OUT, "E1_model_comparison_20261215.csv"), row.names = FALSE)
write.csv(E1_lrt, file.path(OUT, "E1_lrt_pairs_20261215.csv"), row.names = FALSE)

## =================================================================================
## E2. alternative percentile thresholds (exploratory)
## =================================================================================
thr_block <- function(tag, data, surv, covs, a1c_var) {
  adj <- paste(covs, collapse = " + ")
  cat("\n==================== E2:", tag, "====================\n")
  out <- list()
  for (tv in c("hgi_hi_p85", "hgi_hi_p90", "hgi_hi_p95")) {
    pct <- sub("hgi_hi_p", "P", tv)
    m_m3  <- coxph(as.formula(paste(surv, "~", tv, "+", adj)), data = data)
    m_key <- coxph(as.formula(paste(surv, "~", tv, "+", a1c_var, "+", adj)), data = data)
    r_m3  <- cbind(set = tag, threshold = pct, adjustment = "M3", grab(m_m3, tv))
    r_key <- cbind(set = tag, threshold = pct, adjustment = "M3+HbA1c", grab(m_key, tv))
    ev_var <- trimws(gsub("[()]", "", strsplit(surv, ",")[[1]][2]))
    n_exp  <- sum(data[[tv]] == 1); ev_exp <- sum(data[[tv]] == 1 & data[[ev_var]] == 1)
    r_m3$n_exposed <- n_exp; r_m3$events_exposed <- ev_exp
    r_key$n_exposed <- n_exp; r_key$events_exposed <- ev_exp
    print(bind_rows(r_m3, r_key))
    out[[tv]] <- bind_rows(r_m3, r_key)
  }
  bind_rows(out)
}

E2 <- bind_rows(
  thr_block("CHARLS 2011 main",   dmain, "Surv(fu_v2, incident_stroke6)", cov_m3, "hba1c"),
  thr_block("CHARLS 2011 non-DM", ndm_c, "Surv(fu_v2, incident_stroke6)", setdiff(cov_m3, "dm"), "hba1c"),
  thr_block("ELSA W2",            e,     "Surv(fu_mid, incident_stroke)", cov_m3, "hba1c"),
  thr_block("ELSA W2 non-DM",     en,    "Surv(fu_mid, incident_stroke)", setdiff(cov_m3, "dm"), "hba1c")
)
write.csv(E2, file.path(OUT, "E2_threshold_sensitivity_20261215.csv"), row.names = FALSE)

## =================================================================================
## E3. pooling of HbA1c-adjusted (key-test) estimates, two independent sets
## =================================================================================
pool <- function(tag, ests) {
  # ests: data.frame(set, HR, lo, hi)
  ests$lnhr <- log(ests$HR); ests$se <- (log(ests$hi) - log(ests$lo)) / (2 * 1.959964)
  w <- 1 / ests$se^2
  fe <- sum(w * ests$lnhr) / sum(w); se_fe <- sqrt(1 / sum(w))
  Q <- sum(w * (ests$lnhr - fe)^2); dfree <- nrow(ests) - 1
  I2 <- max(0, (Q - dfree) / Q) * 100
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - dfree) / C)
  wr <- 1 / (ests$se^2 + tau2)
  re <- sum(wr * ests$lnhr) / sum(wr); se_re <- sqrt(1 / sum(wr))
  z <- qnorm(0.975)
  cat("\n== E3 pool:", tag, "==\n")
  print(ests[, c("set","HR","lo","hi")], row.names = FALSE)
  cat(sprintf("FE  HR %.3f (%.3f-%.3f), P = %.4g\n", exp(fe), exp(fe - z*se_fe), exp(fe + z*se_fe),
              2 * pnorm(-abs(fe / se_fe))))
  cat(sprintf("RE  HR %.3f (%.3f-%.3f), P = %.4g ; Q = %.2f, I2 = %.1f%%, tau2 = %.4f\n",
              exp(re), exp(re - z*se_re), exp(re + z*se_re),
              2 * pnorm(-abs(re / se_re)), Q, I2, tau2))
  data.frame(pool = tag,
             FE_HR = round(exp(fe),3), FE_lo = round(exp(fe - z*se_fe),3),
             FE_hi = round(exp(fe + z*se_fe),3),
             FE_P = signif(2 * pnorm(-abs(fe / se_fe)), 4),
             RE_HR = round(exp(re),3), RE_lo = round(exp(re - z*se_re),3),
             RE_hi = round(exp(re + z*se_re),3),
             RE_P = signif(2 * pnorm(-abs(re / se_re)), 4),
             Q = round(Q,3), I2 = round(I2,1), tau2 = round(tau2,4))
}

key_main <- E2 %>% filter(threshold == "P90", adjustment == "M3+HbA1c")
e3_full  <- pool("full population (HbA1c-adjusted)",
                 key_main %>% filter(set %in% c("CHARLS 2011 main", "ELSA W2")))
e3_ndm   <- pool("non-diabetic (HbA1c-adjusted)",
                 key_main %>% filter(set %in% c("CHARLS 2011 non-DM", "ELSA W2 non-DM")))
E3 <- bind_rows(e3_full, e3_ndm)
write.csv(E3, file.path(OUT, "E3_pooled_hba1c_adjusted_20261215.csv"), row.names = FALSE)

cat("\n[done] E1/E2/E3 outputs written to", OUT, "\n")
