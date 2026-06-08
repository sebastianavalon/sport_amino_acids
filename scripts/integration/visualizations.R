#!/usr/bin/env Rscript
# Purpose: R version of integrated exploratory figures.
# Usage: see README.md.

# ============================================================
# Amino Acid Study — Graphical Report (R / ggplot2)
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

# ---- Configuration ----

script_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
DATA_DIR <- file.path(script_dir, "output")
FIG_DIR  <- file.path(DATA_DIR, "figures_R")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

PALETTE <- c(WPC = "#2196F3", RPI = "#4CAF50", PPI = "#FF9800", MIX = "#9C27B0")

ALL_26 <- c("Glycine", "Alanine", "Serine", "Proline", "Valine", "Threonine",
            "Isoleucine", "Asparagine", "Lysine", "Glutamine", "Methionine",
            "Histidine", "Phenylalanine", "Arginine", "Tyrosine", "Aspartic.acid",
            "Glutamic.acid", "Tryptophan", "Sarcosine", "Beta.alanine",
            "Ornithine", "Citrulline", "Homoarginine", "GABA", "Leucine", "Taurine")

SECA_COLS  <- c("BMI", "body_mass", "relative_fat_mass", "fat_free_mass", "SMM",
                "waist_circumference", "FFMI", "visceral_fat", "ECW_TBW", "PhaseAngle")
BLOOD_COLS <- c("cholesterol", "triglycerides", "hdl", "ldl", "albumin",
                "total_protein", "creatinine", "uric_acid", "AST", "ALT", "GGT", "LDH", "CRP")

theme_pub <- theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95"),
    panel.grid.minor = element_blank()
  )

# ---- Load data ----
cat("AMINO ACID STUDY — GRAPHICAL REPORT (R)\n")
cat(strrep("=", 50), "\n")

df <- read.csv(file.path(DATA_DIR, "final_analytic_table.csv"), stringsAsFactors = FALSE)
df$week <- as.integer(df$week)
df$supplement <- factor(df$supplement, levels = c("WPC", "RPI", "PPI", "MIX"))
df$week_fct <- factor(paste0("W", df$week), levels = c("W0", "W4", "W8"))

cat(sprintf("Loaded: %d rows × %d columns\n\n", nrow(df), ncol(df)))


# ============================================================
# FIG 1: SAMPLE SIZE
# ============================================================
cat("  Fig 01: Sample sizes...\n")

n_aa   <- df %>% filter(has_aa == "True") %>% count(supplement, week_fct, name = "n") %>% mutate(source = "Amino Acids")
n_blood <- df %>% filter(has_blood == "True") %>% count(supplement, week_fct, name = "n") %>% mutate(source = "Blood")
n_seca <- df %>% filter(has_seca == "True") %>% count(supplement, week_fct, name = "n") %>% mutate(source = "SECA")
n_all  <- bind_rows(n_aa, n_blood, n_seca)

p <- ggplot(n_all, aes(x = supplement, y = n, fill = week_fct)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.3, size = 3) +
  facet_wrap(~source) +
  scale_fill_manual(values = c(W0 = "#81D4FA", W4 = "#4FC3F7", W8 = "#0288D1")) +
  labs(title = "Sample Size per Supplement Group and Timepoint",
       x = "Supplement", y = "N", fill = "Timepoint") +
  theme_pub
ggsave(file.path(FIG_DIR, "fig01_sample_sizes.png"), p, width = 14, height = 5, dpi = 300)


# ============================================================
# FIG 2: AA BASELINE PROFILES
# ============================================================
cat("  Fig 02: AA baseline profiles...\n")

for (mx in c("plasma", "urine")) {
  cols <- paste0(ALL_26, "_", mx)
  cols <- cols[cols %in% names(df)]
  
  baseline <- df %>% filter(week == 0, has_aa == "True") %>%
    select(supplement, all_of(cols)) %>%
    pivot_longer(-supplement, names_to = "aa", values_to = "value") %>%
    mutate(aa = str_remove(aa, paste0("_", mx)))
  
  p <- ggplot(baseline, aes(x = aa, y = value, fill = supplement)) +
    geom_boxplot(outlier.size = 0.8, linewidth = 0.3) +
    scale_fill_manual(values = PALETTE) +
    labs(title = paste0("AA Baseline Profiles — ", tools::toTitleCase(mx)),
         x = "", y = expression(log[10]~concentration), fill = "Supplement") +
    theme_pub +
    theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 7))
  
  ggsave(file.path(FIG_DIR, paste0("fig02_aa_baseline_", mx, ".png")),
         p, width = 16, height = 7, dpi = 300)
}


# ============================================================
# FIG 3: TIME COURSE — KEY AA
# ============================================================
cat("  Fig 03: Time course plots...\n")

targets <- c(
  BCAA_sum_log10_plasma = "BCAA Sum (Plasma)",
  EAA_sum_log10_plasma  = "EAA Sum (Plasma)",
  BCAA_sum_log10_urine  = "BCAA Sum (Urine)",
  Leucine_plasma        = "Leucine (Plasma)",
  Glutamine_plasma      = "Glutamine (Plasma)",
  Taurine_urine         = "Taurine (Urine)"
)
targets <- targets[names(targets) %in% names(df)]

plot_list <- list()
for (i in seq_along(targets)) {
  col <- names(targets)[i]
  label <- targets[i]
  
  means <- df %>%
    filter(!is.na(.data[[col]])) %>%
    group_by(supplement, week) %>%
    summarise(mean = mean(.data[[col]], na.rm = TRUE),
              se   = sd(.data[[col]], na.rm = TRUE) / sqrt(n()),
              .groups = "drop")
  
  p <- ggplot(means, aes(x = week, y = mean, color = supplement)) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3,
                  position = position_dodge(0.5)) +
    geom_line(position = position_dodge(0.5), linewidth = 0.8) +
    geom_point(position = position_dodge(0.5), size = 2.5) +
    scale_color_manual(values = PALETTE) +
    scale_x_continuous(breaks = c(0, 4, 8), labels = c("W0", "W4", "W8")) +
    labs(title = label, x = "", y = expression(log[10]), color = "Supplement") +
    theme_pub +
    theme(legend.position = if (i == 1) "bottom" else "none")
  
  plot_list[[i]] <- p
}

# Combine into grid — use patchwork if available, else save individually
tryCatch({
  library(patchwork)
  combined <- wrap_plots(plot_list, ncol = 3) +
    plot_annotation(title = "Time Course of Amino Acid Levels by Supplement Group",
                    theme = theme(plot.title = element_text(face = "bold", size = 14)))
  ggsave(file.path(FIG_DIR, "fig03_time_course.png"), combined, width = 16, height = 10, dpi = 300)
}, error = function(e) {
  # Fallback: save each separately
  for (i in seq_along(plot_list)) {
    ggsave(file.path(FIG_DIR, paste0("fig03_time_course_", i, ".png")),
           plot_list[[i]], width = 6, height = 5, dpi = 300)
  }
  cat("    (patchwork not available — saved as individual panels)\n")
})


# ============================================================
# FIG 4: DELTA BOXPLOTS
# ============================================================
cat("  Fig 04: Delta boxplots...\n")

for (mx in c("plasma", "urine")) {
  for (wk in c(4, 8)) {
    dcols <- paste0("delta_", ALL_26, "_", mx)
    dcols <- dcols[dcols %in% names(df)]
    if (length(dcols) == 0) next
    
    sub <- df %>%
      filter(week == wk) %>%
      select(supplement, all_of(dcols)) %>%
      pivot_longer(-supplement, names_to = "aa", values_to = "delta") %>%
      filter(!is.na(delta)) %>%
      mutate(aa = str_remove(aa, "delta_") %>% str_remove(paste0("_", mx)))
    
    if (nrow(sub) == 0) next
    
    p <- ggplot(sub, aes(x = aa, y = delta, fill = supplement)) +
      geom_boxplot(outlier.size = 0.5, linewidth = 0.3) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "red", alpha = 0.6) +
      scale_fill_manual(values = PALETTE) +
      labs(title = sprintf("%s — Δ (Week %d − Baseline)", tools::toTitleCase(mx), wk),
           x = "", y = expression(Delta~log[10]), fill = "Supplement") +
      theme_pub +
      theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 7))
    
    ggsave(file.path(FIG_DIR, sprintf("fig04_delta_%s_w%d.png", mx, wk)),
           p, width = 16, height = 7, dpi = 300)
  }
}


# ============================================================
# FIG 5: PLASMA-URINE CORRELATION (BASELINE)
# ============================================================
cat("  Fig 05: Plasma-urine correlation...\n")

baseline <- df %>% filter(week == 0, has_aa == "True")
p_cols <- paste0(ALL_26, "_plasma"); p_cols <- p_cols[p_cols %in% names(baseline)]
u_cols <- paste0(ALL_26, "_urine"); u_cols <- u_cols[u_cols %in% names(baseline)]
common_aa <- intersect(str_remove(p_cols, "_plasma"), str_remove(u_cols, "_urine"))

corr_vec <- sapply(common_aa, function(aa) {
  x <- baseline[[paste0(aa, "_plasma")]]
  y <- baseline[[paste0(aa, "_urine")]]
  ok <- complete.cases(x, y)
  if (sum(ok) > 2) cor(x[ok], y[ok]) else NA_real_
})

corr_df <- data.frame(aa = names(corr_vec), r = corr_vec, stringsAsFactors = FALSE) %>%
  filter(!is.na(r)) %>%
  arrange(r) %>%
  mutate(aa = factor(aa, levels = aa),
         direction = ifelse(r >= 0, "Positive", "Negative"))

p <- ggplot(corr_df, aes(x = aa, y = r, fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0) +
  scale_fill_manual(values = c(Positive = "#43A047", Negative = "#E53935")) +
  coord_flip() +
  labs(title = "Same-AA Correlation: Plasma vs Urine (Baseline)",
       x = "", y = "Pearson r", fill = "") +
  theme_pub

ggsave(file.path(FIG_DIR, "fig05_plasma_urine_corr.png"), p, width = 8, height = 8, dpi = 300)


# ============================================================
# FIG 6: AA vs SECA / BLOOD CORRELATION HEATMAP
# ============================================================
cat("  Fig 06: AA vs SECA/Blood correlation heatmap...\n")

baseline2 <- df %>% filter(week == 0)

aa_feats <- c()
for (pref in c("BCAA_sum_log10", "EAA_sum_log10", "Total_AA_sum_log10")) {
  for (mx in c("plasma", "urine")) {
    col <- paste0(pref, "_", mx)
    if (col %in% names(baseline2)) aa_feats <- c(aa_feats, col)
  }
}
for (aa in c("Leucine", "Glutamine", "Glycine", "Alanine", "Taurine", "Arginine")) {
  for (mx in c("plasma", "urine")) {
    col <- paste0(aa, "_", mx)
    if (col %in% names(baseline2)) aa_feats <- c(aa_feats, col)
  }
}

body_feats <- c(SECA_COLS, BLOOD_COLS)
body_feats <- body_feats[body_feats %in% names(baseline2)]

all_feats <- c(aa_feats, body_feats)
corr_mat <- cor(baseline2[, all_feats], use = "pairwise.complete.obs")
corr_sub <- corr_mat[aa_feats, body_feats]

corr_long <- as.data.frame(as.table(corr_sub))
names(corr_long) <- c("AA", "Body", "r")
corr_long$AA <- factor(corr_long$AA, levels = rev(aa_feats))
corr_long$Body <- factor(corr_long$Body, levels = body_feats)

p <- ggplot(corr_long, aes(x = Body, y = AA, fill = r)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.5) +
  scale_fill_gradient2(low = "#2196F3", mid = "white", high = "#F44336",
                       midpoint = 0, limits = c(-0.7, 0.7)) +
  labs(title = "Correlations: Amino Acids vs Body Composition & Blood (Baseline)",
       x = "", y = "", fill = "r") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8))

ggsave(file.path(FIG_DIR, "fig06_aa_vs_seca_blood_corr.png"), p, width = 16, height = 10, dpi = 300)


# ============================================================
# FIG 7: SECA TIME COURSE
# ============================================================
cat("  Fig 07: SECA time course...\n")

seca_targets <- c(body_mass = "Body Mass (kg)", BMI = "BMI",
                  relative_fat_mass = "Relative Fat Mass (%)",
                  SMM = "Skeletal Muscle Mass (kg)",
                  PhaseAngle = "Phase Angle (°)", ECW_TBW = "ECW/TBW")
seca_targets <- seca_targets[names(seca_targets) %in% names(df)]

seca_plots <- list()
for (i in seq_along(seca_targets)) {
  col <- names(seca_targets)[i]
  label <- seca_targets[i]
  
  means <- df %>%
    filter(!is.na(.data[[col]])) %>%
    group_by(supplement, week) %>%
    summarise(mean = mean(.data[[col]], na.rm = TRUE),
              se   = sd(.data[[col]], na.rm = TRUE) / sqrt(n()),
              .groups = "drop")
  
  p <- ggplot(means, aes(x = week, y = mean, color = supplement)) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3,
                  position = position_dodge(0.5)) +
    geom_line(position = position_dodge(0.5), linewidth = 0.8) +
    geom_point(position = position_dodge(0.5), size = 2.5) +
    scale_color_manual(values = PALETTE) +
    scale_x_continuous(breaks = c(0, 4, 8), labels = c("W0", "W4", "W8")) +
    labs(title = label, x = "", y = "", color = "Supplement") +
    theme_pub +
    theme(legend.position = if (i == 1) "bottom" else "none")
  seca_plots[[i]] <- p
}

tryCatch({
  library(patchwork)
  combined <- wrap_plots(seca_plots, ncol = 3) +
    plot_annotation(title = "Body Composition Changes Over Time",
                    theme = theme(plot.title = element_text(face = "bold", size = 14)))
  ggsave(file.path(FIG_DIR, "fig07_seca_timecourse.png"), combined, width = 16, height = 10, dpi = 300)
}, error = function(e) {
  for (i in seq_along(seca_plots)) {
    ggsave(file.path(FIG_DIR, paste0("fig07_seca_", i, ".png")),
           seca_plots[[i]], width = 6, height = 5, dpi = 300)
  }
  cat("    (patchwork not available — saved individually)\n")
})


# ============================================================
# FIG 8: BLOOD BIOCHEMISTRY BOXPLOTS
# ============================================================
cat("  Fig 08: Blood biochemistry boxplots...\n")

blood_targets <- c(cholesterol = "Cholesterol", hdl = "HDL", ldl = "LDL",
                   triglycerides = "Triglycerides", CRP = "CRP", albumin = "Albumin",
                   creatinine = "Creatinine", uric_acid = "Uric Acid",
                   AST = "AST", ALT = "ALT", GGT = "GGT", LDH = "LDH")
blood_targets <- blood_targets[names(blood_targets) %in% names(df)]

blood_long <- df %>%
  select(supplement, week_fct, all_of(names(blood_targets))) %>%
  pivot_longer(-c(supplement, week_fct), names_to = "marker", values_to = "value") %>%
  filter(!is.na(value)) %>%
  mutate(marker_label = blood_targets[marker],
         marker_label = factor(marker_label, levels = blood_targets))

p <- ggplot(blood_long, aes(x = week_fct, y = value, fill = supplement)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.3) +
  facet_wrap(~marker_label, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = PALETTE) +
  labs(title = "Blood Biochemistry Markers by Supplement Group and Timepoint",
       x = "", y = "", fill = "Supplement") +
  theme_pub

ggsave(file.path(FIG_DIR, "fig08_blood_boxplots.png"), p, width = 18, height = 12, dpi = 300)


# ============================================================
# FIG 9: URINE/PLASMA RATIO
# ============================================================
cat("  Fig 09: Urine/plasma ratio...\n")

key_aa_ratio <- c("Leucine", "Isoleucine", "Valine", "Glycine", "Alanine",
                  "Glutamine", "Taurine", "Arginine", "Tryptophan")
ratio_cols <- paste0("ratio_log10_", key_aa_ratio)
ratio_cols <- ratio_cols[ratio_cols %in% names(df)]

if (length(ratio_cols) > 0) {
  ratio_long <- df %>%
    select(supplement, week, all_of(ratio_cols)) %>%
    pivot_longer(-c(supplement, week), names_to = "aa", values_to = "ratio") %>%
    filter(!is.na(ratio)) %>%
    mutate(aa = str_remove(aa, "ratio_log10_"))
  
  means_ratio <- ratio_long %>%
    group_by(supplement, week, aa) %>%
    summarise(mean = mean(ratio, na.rm = TRUE),
              se   = sd(ratio, na.rm = TRUE) / sqrt(n()),
              .groups = "drop")
  
  p <- ggplot(means_ratio, aes(x = week, y = mean, color = supplement)) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3,
                  position = position_dodge(0.5)) +
    geom_line(position = position_dodge(0.5), linewidth = 0.8) +
    geom_point(position = position_dodge(0.5), size = 2) +
    facet_wrap(~aa, scales = "free_y", ncol = 3) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    scale_color_manual(values = PALETTE) +
    scale_x_continuous(breaks = c(0, 4, 8), labels = c("W0", "W4", "W8")) +
    labs(title = "Urine/Plasma Amino Acid Ratio Over Time",
         x = "", y = expression(log[10]~(Urine/Plasma)), color = "Supplement") +
    theme_pub
  
  ggsave(file.path(FIG_DIR, "fig09_urine_plasma_ratio.png"), p, width = 14, height = 10, dpi = 300)
}


# ============================================================
# FIG 10: INDIVIDUAL TRAJECTORY (SPAGHETTI) — BCAA
# ============================================================
cat("  Fig 10: Individual trajectories...\n")

if ("BCAA_sum_log10_plasma" %in% names(df)) {
  sub <- df %>% filter(!is.na(BCAA_sum_log10_plasma))
  
  p <- ggplot(sub, aes(x = week, y = BCAA_sum_log10_plasma, color = supplement)) +
    geom_line(aes(group = participant), alpha = 0.3, linewidth = 0.4) +
    stat_summary(fun = mean, geom = "line", linewidth = 1.5, aes(group = supplement)) +
    stat_summary(fun = mean, geom = "point", size = 3) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.3, linewidth = 0.8) +
    facet_wrap(~supplement, ncol = 4) +
    scale_color_manual(values = PALETTE) +
    scale_x_continuous(breaks = c(0, 4, 8), labels = c("W0", "W4", "W8")) +
    labs(title = "Individual Trajectories: BCAA Sum (Plasma)",
         x = "Timepoint", y = expression(log[10]~BCAA~Sum), color = "Supplement") +
    theme_pub +
    theme(legend.position = "none")
  
  ggsave(file.path(FIG_DIR, "fig10_spaghetti_bcaa.png"), p, width = 16, height = 5, dpi = 300)
}


# ============================================================
# FIG 11: FULL CORRELATION SUMMARY — CLUSTERED
# ============================================================
cat("  Fig 11: Cross-domain correlation dendro-heatmap...\n")

baseline3 <- df %>% filter(week == 0)
feat_cols <- c()
for (pref in c("BCAA_sum_log10", "EAA_sum_log10", "NEAA_sum_log10", "Total_AA_sum_log10")) {
  for (mx in c("plasma", "urine")) {
    col <- paste0(pref, "_", mx)
    if (col %in% names(baseline3)) feat_cols <- c(feat_cols, col)
  }
}
for (aa in c("Leucine", "Valine", "Glutamine", "Glycine", "Taurine")) {
  for (mx in c("plasma", "urine")) {
    col <- paste0(aa, "_", mx)
    if (col %in% names(baseline3)) feat_cols <- c(feat_cols, col)
  }
}
feat_cols <- c(feat_cols, SECA_COLS[SECA_COLS %in% names(baseline3)],
               BLOOD_COLS[BLOOD_COLS %in% names(baseline3)])

corr_full <- cor(baseline3[, feat_cols], use = "pairwise.complete.obs")

# Use base R heatmap as fallback
png(file.path(FIG_DIR, "fig11_full_corr_heatmap.png"), width = 2400, height = 2200, res = 200)
heatmap(corr_full, col = colorRampPalette(c("#2196F3", "white", "#F44336"))(100),
        symm = TRUE, margins = c(12, 12),
        main = "Cross-Domain Correlation (Baseline) — Clustered")
dev.off()


cat(sprintf("\n%s\nALL FIGURES SAVED: %s\n", strrep("=", 50), FIG_DIR))
for (f in sort(list.files(FIG_DIR, full.names = FALSE))) {
  sz <- file.info(file.path(FIG_DIR, f))$size
  cat(sprintf("  %s (%s bytes)\n", f, formatC(sz, big.mark = ",")))
}
