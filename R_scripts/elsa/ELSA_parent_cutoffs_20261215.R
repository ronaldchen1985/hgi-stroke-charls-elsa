####################################################################################
# ELSA parent-sample percentile cutoffs (2026-12-15), for editor second-round E2
# Replicates steps 1-8 of the frozen build script (ELSA_S01_build_analytic_set.R)
# verbatim to reconstruct the analysis-eligible parent sample (n = 3,062) on
# which the frozen P90 cutoff (0.4546) was defined, then computes P85 / P90 /
# P95 quantiles of HGI on that same parent sample.
# Output: results/elsa/ELSA_parent_cutoffs_20261215.csv
####################################################################################

rm(list = ls()); gc()
suppressPackageStartupMessages({ library(haven); library(dplyr) })
D <- "D:/CHARLS/HGI_stroke/ELSA验证/data_raw/stata/stata13_se/"
O <- "D:/CHARLS/HGI_stroke/freeze_20261120/results/elsa/"

na_neg <- function(x) { x[x < 0] <- NA; x }

## ---- 1. Harmonized core -------------------------------------------------------------
gh <- read_dta(paste0(D, "gh_elsa_h.dta"),
               col_select = c("idauniq", "ragender", "r2agey", "raeducl",
                              paste0("r", 1:10, "stroke"),
                              "r2hibpe", "r2diabe", "r2hearte", "r2hchole",
                              paste0("r", 1:10, "iwstat"), paste0("r", 1:10, "iwy"))) %>%
  mutate(across(-idauniq, as.numeric),
         across(-idauniq, na_neg))

## ---- 2. W2 nurse biomarkers -----------------------------------------------------------
nu <- read_dta(paste0(D, "wave_2_nurse_data_v2.dta"),
               col_select = tidyselect::any_of(c("idauniq", "fglu", "hba1c", "chol", "hdl", "ldl",
                              "trig", "hscrp", "sysval", "diaval", "fasteli",
                              "wbc", "cfib"))) %>%
  mutate(across(-idauniq, as.numeric), across(-idauniq, na_neg))

## ---- 3. W11 incident stroke + interview date -----------------------------------------
w11 <- read_dta(paste0(D, "wave_11_elsa_data_eul.dta"),
                col_select = c("idauniq", "hediia7", "hediacst", "w11indout",
                               "iintdaty", "iintdatm")) %>%
  mutate(across(-idauniq, as.numeric), across(-idauniq, na_neg))

## ---- 4. urban/rural + death year -------------------------------------------------------
geo <- read_dta(paste0(D, "elsa_geog_urindewr_2001_eul.dta"),
                col_select = c("idauniq", "w2_urindewr_2001")) %>%
  mutate(across(-idauniq, as.numeric), across(-idauniq, na_neg))
eol <- read_dta(paste0(D, "h_elsa_eol_a2.dta"),
                col_select = c("idauniq", "raxyear")) %>%
  mutate(across(-idauniq, as.numeric), across(-idauniq, na_neg))

## ---- 5. merge -------------------------------------------------------------------------
df <- gh %>%
  left_join(nu, by = "idauniq") %>%
  left_join(w11, by = "idauniq") %>%
  left_join(geo, by = "idauniq") %>%
  left_join(eol, by = "idauniq")

## ---- 6. flow --------------------------------------------------------------------------
df <- df %>% filter(!is.na(fglu) & !is.na(hba1c))
df <- df %>% filter(r2agey >= 50)
df <- df %>% filter(is.na(r2stroke) | r2stroke == 0)

iwy_cols <- paste0("r", 3:10, "iwy")
iwstat_cols <- paste0("r", 3:10, "iwstat")
df$w11_iwy <- df$iintdaty
get_last <- function(yrs) {
  apply(yrs, 1, function(r) { v <- which(!is.na(r)); if (length(v)) max(r[v]) else NA_real_ })
}
iy <- df[, iwy_cols]
iy[df[, iwstat_cols] != 1] <- NA
last10 <- get_last(iy)
df$w11_int <- as.integer(!is.na(df$w11indout) & df$w11indout >= 11 & df$w11indout <= 25)
df$last_contact <- pmax(last10,
                        ifelse(df$w11_int == 1, df$w11_iwy, NA_real_), na.rm = TRUE)
df$last_contact[is.infinite(df$last_contact)] <- NA
df <- df %>% filter(!is.na(last_contact))

## ---- 7. incident stroke ----------------------------------------------------------------
sw <- df[, paste0("r", 3:10, "stroke")]
first_ev10 <- apply(sw, 1, function(r) { v <- which(r == 1); if (length(v)) min(v) else NA_integer_ })
df$ev_wave10 <- ifelse(is.na(first_ev10), NA, first_ev10 + 2)
df$ev_wave <- df$ev_wave10
df$ev_wave[is.na(df$ev_wave) & !is.na(df$hediia7) & df$hediia7 == 1] <- 11
df$incident_stroke <- as.integer(!is.na(df$ev_wave))

wave_yr <- function(w, i) {
  if (is.na(w)) return(NA_real_)
  if (w <= 10) return(as.numeric(df[[paste0("r", w, "iwy")]][i]))
  return(as.numeric(df$w11_iwy[i]))
}
prev_free_yr <- function(w, i) {
  prevw <- w - 1
  while (prevw >= 3) {
    s <- df[[paste0("r", prevw, "stroke")]][i]
    if (!is.na(s) && s == 0) return(as.numeric(df[[paste0("r", prevw, "iwy")]][i]))
    prevw <- prevw - 1
  }
  return(as.numeric(df$r2iwy[i]))
}
rep_y <- mapply(wave_yr, df$ev_wave, seq_len(nrow(df)))
prev_y <- mapply(function(w, i) if (is.na(w)) NA_real_ else prev_free_yr(w, i),
                 df$ev_wave, seq_len(nrow(df)))
df$event_year_rep <- rep_y
df$event_year_prev <- prev_y
df$fu_mid <- ifelse(df$incident_stroke == 1,
                    (rep_y + prev_y) / 2 - df$r2iwy,
                    df$last_contact - df$r2iwy)
df <- df %>% filter(is.na(fu_mid) | fu_mid > 0)
cat("6. analysis-eligible parent:", nrow(df), "events:", sum(df$incident_stroke),
    "(anchor 3,062 / 219)\n")

## ---- 8. HGI ----------------------------------------------------------------------------
f_eq <- lm(hba1c ~ fglu, data = df)
cat("HGI equation coefficients:", paste(round(coef(f_eq), 6), collapse = ", "), "\n")
df$hgi_pred <- predict(f_eq, newdata = df)
df$hgi <- df$hba1c - df$hgi_pred

cuts <- data.frame(
  percentile = c("P85", "P90", "P95"),
  cutoff     = as.numeric(quantile(df$hgi, c(0.85, 0.9, 0.95), na.rm = TRUE))
)
cat("parent-sample cutoffs:\n"); print(cuts)
cat("(anchor: P90 must equal the frozen 0.4546)\n")
write.csv(cuts, paste0(O, "ELSA_parent_cutoffs_20261215.csv"), row.names = FALSE)
cat("[done] written to", O, "\n")
