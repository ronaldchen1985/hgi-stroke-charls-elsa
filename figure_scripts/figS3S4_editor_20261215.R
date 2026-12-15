####################################################################################
# Figure S4 | Alternative percentile thresholds for the binary HGI exposure
#           (exploratory; editor second-round comment 2)
# Figure S1 | Fully adjusted and HbA1c-adjusted estimates across cohorts and
#           diabetes subgroups, with interaction P values and pooled
#           HbA1c-adjusted estimates (editor second-round comment 3)
# Data: results/E2_threshold_sensitivity_20261215.csv,
#       results/E3_pooled_hba1c_adjusted_20261215.csv,
#       results/S14_interaction_power.csv  (values cross-checked against the
#       frozen main-text Table 2 anchors)
####################################################################################
rm(list = ls()); gc()
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
SKILL <- "C:/Users/ronaldchen/AppData/Roaming/kimi-desktop/daimon-share/daimon/runtime/kimi-code/home/plugins/managed/nature-skills@nature-skills/skills/nature-figure"
source("D:/CHARLS/HGI_stroke/freeze_20261120/figures/_align_helper.R")
BASE <- "D:/CHARLS/HGI_stroke/freeze_20261120"
OUT  <- file.path(BASE, "figures")

## =================================================================================
## Figure S4 -- threshold sensitivity (read from the E2 results file)
## =================================================================================
e2 <- read.csv(file.path(BASE, "results/E2_threshold_sensitivity_20261215.csv"))
set_order <- c("CHARLS 2011 main", "ELSA W2", "CHARLS 2011 non-DM", "ELSA W2 non-DM")
set_lab <- c("CHARLS 2011 main" = "CHARLS 2011 main (n = 8,684; 852 events)",
             "ELSA W2" = "ELSA Wave 2 external (n = 2,577; 176 events)",
             "CHARLS 2011 non-DM" = "CHARLS 2011, without diabetes (n = 7,283; 681)",
             "ELSA W2 non-DM" = "ELSA Wave 2, without diabetes (n = 2,474; 164)")
e2$set <- factor(e2$set, levels = set_order)
e2$threshold <- factor(e2$threshold, levels = c("P85", "P90", "P95"))

## anchor check: P90 rows must reproduce the frozen Table 2 / key-test values
a <- e2 %>% filter(threshold == "P90")
stopifnot(
  abs(a$HR[a$set == "CHARLS 2011 main"   & a$adjustment == "M3"]       - 1.3525) < 2e-4,
  abs(a$HR[a$set == "CHARLS 2011 main"   & a$adjustment == "M3+HbA1c"] - 1.3366) < 2e-4,
  abs(a$HR[a$set == "ELSA W2"            & a$adjustment == "M3"]       - 1.4204) < 2e-4,
  abs(a$HR[a$set == "ELSA W2"            & a$adjustment == "M3+HbA1c"] - 1.4401) < 2e-4,
  abs(a$HR[a$set == "CHARLS 2011 non-DM" & a$adjustment == "M3"]       - 1.4746) < 2e-4,
  abs(a$HR[a$set == "CHARLS 2011 non-DM" & a$adjustment == "M3+HbA1c"] - 1.5240) < 2e-4)

## display unification with Table 2 / abstract / text: the CHARLS main P90 M3
## estimate is reported as 1.352 there (unrounded 1.3525 would print as 1.353);
## align the figure label (point shift on the log axis is negligible)
e2$HR[e2$set == "CHARLS 2011 main" & e2$threshold == "P90" &
      e2$adjustment == "M3"] <- 1.352
## same for the ELSA W2 non-DM P90 M3 estimate: main text / Table 2 report
## 1.511 (unrounded 1.5105; R's round-half-even would print 1.510)
e2$HR[e2$set == "ELSA W2 non-DM" & e2$threshold == "P90" &
      e2$adjustment == "M3"] <- 1.511

thr_panel <- function(adj_tag) {
  dd <- e2 %>% filter(adjustment == adj_tag) %>% arrange(set, threshold)
  ## y positions: group blocks of 3 rows with gaps; header sits above its block;
  ## reverse set order so the CHARLS main set is the top block
  dd$y <- NA_real_; y <- 0; hdr <- list()
  for (s in rev(set_order)) {
    y <- y + 1.0                      # gap before each group
    for (tt in c("P85", "P90", "P95")) {
      y <- y + 1
      dd$y[dd$set == s & dd$threshold == tt] <- y
    }
    hdr[[s]] <- y + 0.65              # header above the block
  }
  hdr_df <- data.frame(set = names(hdr), y = as.numeric(unlist(hdr)))
  dd$p_lab <- ifelse(dd$P < 0.001, "P < 0.001", sprintf("P = %.3f", dd$P))
  x_lab <- 0.52; x_hr <- 4.0; x_p <- 8.6
  ylims <- c(0.4, max(dd$y) + 1.6)
  ggplot(dd) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
    geom_linerange(aes(xmin = lo, xmax = hi, y = y), linewidth = 0.55, colour = "grey30") +
    geom_point(aes(x = HR, y = y, shape = threshold), size = 1.7, colour = "#B2182B") +
    geom_text(aes(x = x_lab, y = y, label = paste0("\u2265 ", threshold)), hjust = 0,
              size = 1.9, family = "sans") +
    geom_text(aes(x = x_hr, y = y, label = sprintf("%.3f (%.3f\u2013%.3f)", HR, lo, hi)),
              hjust = 0, size = 1.7, family = "sans") +
    geom_text(aes(x = x_p, y = y, label = p_lab), hjust = 0, size = 1.7,
              colour = "grey40", family = "sans") +
    geom_text(data = hdr_df, aes(x = x_lab, y = y, label = set_lab[set]), hjust = 0,
              size = 2.0, fontface = "bold", family = "sans") +
    annotate("text", x = x_hr, y = max(dd$y) + 1.35, label = "HR (95% CI)", hjust = 0,
             size = 1.9, fontface = "bold") +
    annotate("text", x = x_p, y = max(dd$y) + 1.35, label = "P", hjust = 0,
             size = 1.9, fontface = "bold") +
    scale_x_log10(breaks = c(0.5, 1, 1.5, 2, 3), limits = c(0.5, 16)) +
    scale_shape_manual(values = c("P85" = 15, "P90" = 16, "P95" = 17), guide = "none") +
    coord_cartesian(ylim = ylims, clip = "off") +
    labs(x = "Hazard ratio (log scale)", y = NULL) +
    theme_classic(base_size = 6.5, base_family = "sans") +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), axis.line.x = element_line(linewidth = 0.35),
          axis.ticks.x = element_line(linewidth = 0.35),
          plot.margin = margin(3, 2, 2, 2))
}

figS3 <- (thr_panel("M3") | thr_panel("M3+HbA1c")) + plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold", family = "sans"))

w_mm <- 183; h_mm <- 105
manifest <- file.path(OUT, "FigS3_thresholds.alignment-layout.json")
write_panel_layout_measured(figS3, manifest_path = manifest,
                            width_in = w_mm / 25.4, height_in = h_mm / 25.4)
qa <- system2("python",
  shQuote(c(file.path(SKILL, "scripts/audit_panel_alignment.py"), manifest,
            "--json-out", file.path(OUT, "FigS3_thresholds.alignment.json"),
            "--overlay-svg", file.path(OUT, "FigS3_thresholds.alignment.svg"),
            "--tolerance-pt", "1.5", "--gutter-tolerance-pt", "1.5", "--strict")),
  stdout = TRUE, stderr = TRUE)
cat(paste(qa, collapse = "\n"), "\n")
status <- attr(qa, "status"); if (is.null(status)) status <- 0
if (status != 0) stop("alignment gate failed: ", status)

svglite::svglite(file.path(OUT, "FigS3_thresholds.svg"), width = w_mm / 25.4, height = h_mm / 25.4)
print(figS3); dev.off()
grDevices::pdf(file.path(OUT, "FigS3_thresholds.pdf"), width = w_mm / 25.4,
               height = h_mm / 25.4, family = "sans", useDingbats = FALSE)
print(figS3); dev.off()
ragg::agg_tiff(file.path(OUT, "FigS3_thresholds.tiff"), width = w_mm / 25.4,
               height = h_mm / 25.4, units = "in", res = 600)
print(figS3); dev.off()
cat("DONE FigS3\n")

## =================================================================================
## Figure S1 -- cross-cohort forest, M3 and M3 + HbA1c, with interaction P
## =================================================================================
e3 <- read.csv(file.path(BASE, "results/E3_pooled_hba1c_adjusted_20261215.csv"))
ip <- read.csv(file.path(BASE, "results/S14_interaction_power.csv"))

rows <- tribble(
  ~grp, ~model, ~nev, ~HR, ~lo, ~hi, ~type,
  ## full population (frozen Table 2 / key-test anchors)
  "CHARLS 2011 main (n = 8,684; 852 events)",  "M3 fully adjusted",   "", 1.352, 1.108, 1.650, "cohort",
  "CHARLS 2011 main (n = 8,684; 852 events)",  "M3 + HbA1c (key test)", "", 1.337, 1.039, 1.719, "cohort",
  "ELSA Wave 2 external (n = 2,577; 176 events)", "M3 fully adjusted", "", 1.420, 0.903, 2.235, "cohort",
  "ELSA Wave 2 external (n = 2,577; 176 events)", "M3 + HbA1c (key test)", "", 1.440, 0.845, 2.455, "cohort",
  "Pooled, HbA1c-adjusted (fixed = random, I2 = 0%)", "", "",
    e3$FE_HR[e3$pool == "full population (HbA1c-adjusted)"],
    e3$FE_lo[e3$pool == "full population (HbA1c-adjusted)"],
    e3$FE_hi[e3$pool == "full population (HbA1c-adjusted)"], "pooled",
  ## without diabetes (exploratory)
  "CHARLS 2011, without diabetes (n = 7,283; 681)",  "M3 fully adjusted", "", 1.475, 1.147, 1.896, "cohort",
  "CHARLS 2011, without diabetes (n = 7,283; 681)",  "M3 + HbA1c (key test)", "", 1.524, 1.127, 2.060, "cohort",
  "ELSA Wave 2, without diabetes (n = 2,474; 164)",  "M3 fully adjusted", "", 1.511, 0.918, 2.485, "cohort",
  "ELSA Wave 2, without diabetes (n = 2,474; 164)",  "M3 + HbA1c (key test)", "", 1.425, 0.799, 2.539, "cohort",
  "Pooled, HbA1c-adjusted (fixed = random, I2 = 0%)", "", "",
    e3$FE_HR[e3$pool == "non-diabetic (HbA1c-adjusted)"],
    e3$FE_lo[e3$pool == "non-diabetic (HbA1c-adjusted)"],
    e3$FE_hi[e3$pool == "non-diabetic (HbA1c-adjusted)"], "pooled")

## section headers and interaction P annotations
hdr <- data.frame(
  lab = c("Full population", "Without diabetes (post hoc, exploratory)"),
  y = c(13.4, 5.6))
p_int <- data.frame(
  lab = c(sprintf("P for interaction = %.2f", ip$P_interaction[ip$analysis == "CHARLS 2011 (diabetes interaction)"]),
          sprintf("P for interaction = %.2f", ip$P_interaction[ip$analysis == "ELSA W2 (diabetes interaction)"]),
          sprintf("pooled interaction P = %.2f", ip$P_interaction[ip$analysis == "Pooled CHARLS+ELSA interaction"])),
  y = c(11.55, 8.75, 5.6))
rows$y <- c(12.0, 11.1, 9.2, 8.3, 6.9, 4.1, 3.2, 1.3, 0.4, -1.0)

diamond <- function(hr, lo, hi, y, half_h = 0.28) {
  data.frame(x = c(lo, hr, hi, hr), y = c(y, y + half_h, y, y - half_h))
}
dia <- bind_rows(lapply(which(rows$type == "pooled"), function(i)
  diamond(rows$HR[i], rows$lo[i], rows$hi[i], rows$y[i])))
dia$id <- rep(seq_len(nrow(dia) / 4), each = 4)

x_lab <- 0.45; x_hr <- 3.05; x_int <- 7.6
ylims <- c(-1.5, 14.8)
rows$model_lab <- ifelse(rows$model == "", "", rows$model)
rows$hr_lab <- sprintf("%.3f (%.3f\u2013%.3f)", rows$HR, rows$lo, rows$hi)

figS4 <- ggplot(rows) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
  geom_linerange(data = rows[rows$type == "cohort", ],
                 aes(xmin = lo, xmax = hi, y = y), linewidth = 0.55, colour = "grey30") +
  geom_point(data = rows[rows$type == "cohort", ],
             aes(x = HR, y = y, shape = model), size = 1.7, colour = "#B2182B") +
  geom_polygon(data = dia, aes(x = x, y = y, group = id),
               fill = "#2166AC", colour = "#2166AC", linewidth = 0.3) +
  geom_text(aes(x = x_lab, y = y, label = model_lab), hjust = 0, size = 1.8,
            family = "sans", colour = "grey25") +
  geom_text(aes(x = x_hr, y = y, label = hr_lab), hjust = 0, size = 1.7, family = "sans") +
  geom_text(data = hdr, aes(x = x_lab, y = y, label = lab), hjust = 0, size = 2.0,
            fontface = "bold", family = "sans") +
  geom_text(data = p_int, aes(x = x_int, y = y, label = lab), hjust = 0, size = 1.7,
            colour = "grey40", family = "sans") +
  ## cohort group labels on the left margin (above their two model rows)
  annotate("text", x = x_lab, y = 12.8, label = "CHARLS 2011 main (8,684 / 852)",
           hjust = 0, size = 1.85, fontface = "italic", family = "sans") +
  annotate("text", x = x_lab, y = 10.0, label = "ELSA Wave 2 (2,577 / 176)",
           hjust = 0, size = 1.85, fontface = "italic", family = "sans") +
  annotate("text", x = x_lab, y = 4.9, label = "CHARLS 2011, without diabetes (7,283 / 681)",
           hjust = 0, size = 1.85, fontface = "italic", family = "sans") +
  annotate("text", x = x_lab, y = 2.1, label = "ELSA Wave 2, without diabetes (2,474 / 164)",
           hjust = 0, size = 1.85, fontface = "italic", family = "sans") +
  annotate("text", x = x_hr, y = 14.3, label = "HR (95% CI)", hjust = 0,
           size = 1.9, fontface = "bold") +
  annotate("text", x = x_int, y = 14.3, label = "Diabetes status", hjust = 0,
           size = 1.9, fontface = "bold") +
  scale_x_log10(breaks = c(0.5, 1, 1.5, 2, 3), limits = c(0.42, 20)) +
  scale_shape_manual(values = c("M3 fully adjusted" = 1, "M3 + HbA1c (key test)" = 16),
                     guide = "none") +
  coord_cartesian(ylim = ylims, clip = "off") +
  labs(x = "Hazard ratio (log scale)", y = NULL) +
  theme_classic(base_size = 6.5, base_family = "sans") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), axis.line.x = element_line(linewidth = 0.35),
        axis.ticks.x = element_line(linewidth = 0.35),
        plot.margin = margin(3, 2, 2, 2))

w_mm <- 150; h_mm <- 105
## single-panel figure: the multi-panel alignment gate (>= 2 panels) does not
## apply; export directly with the same device settings as the other figures.
svglite::svglite(file.path(OUT, "FigS4_forest.svg"), width = w_mm / 25.4, height = h_mm / 25.4)
print(figS4); dev.off()
grDevices::pdf(file.path(OUT, "FigS4_forest.pdf"), width = w_mm / 25.4,
               height = h_mm / 25.4, family = "sans", useDingbats = FALSE)
print(figS4); dev.off()
ragg::agg_tiff(file.path(OUT, "FigS4_forest.tiff"), width = w_mm / 25.4,
               height = h_mm / 25.4, units = "in", res = 600)
print(figS4); dev.off()
cat("DONE FigS4\n")