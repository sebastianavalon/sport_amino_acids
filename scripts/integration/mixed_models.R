#!/usr/bin/env Rscript
# Purpose: Run linear mixed models and Tukey post-hoc summaries.
# Usage: see README.md.

# ============================================================
# Mixed models: supplement × week for each data block
# Fixed: supplement, week (numeric), supplement:week
# Random: (1 | participant)
# p_threshold = 0.1 for plotting
# ============================================================

suppressWarnings({
  suppressMessages({
    library(lme4)
    library(lmerTest)
    library(emmeans)
    library(multcomp)
    library(multcompView)
    library(ggplot2)
    library(patchwork)
    library(dplyr)
    library(tidyr)
    library(broom)
  })
})

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
SCRIPT_DIR <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
REPO_DIR   <- normalizePath(file.path(SCRIPT_DIR, "../.."))
DATA_DIR   <- file.path(SCRIPT_DIR, "output")
FIG_DIR    <- file.path(DATA_DIR, "figures")
FINAL_DIR  <- file.path(REPO_DIR, "results", "final")
dir.create(FIG_DIR,   showWarnings = FALSE)
dir.create(FINAL_DIR, showWarnings = FALSE)

P_THR <- 0.10   # threshold for "trend or significant"

# ── Load data ────────────────────────────────────────────────
cat("Loading data...\n")
df <- read.csv(file.path(DATA_DIR, "final_analytic_table.csv"),
               stringsAsFactors = FALSE, check.names = FALSE)

df$supplement <- factor(df$supplement, levels = c("WPC", "RPI", "PPI", "MIX"))
df$week_f     <- factor(df$week, levels = c(0, 4, 8))
df$week_n     <- as.numeric(df$week)
df$participant <- factor(df$participant)

cat("  Rows:", nrow(df), " | Participants:", nlevels(df$participant),
    " | Weeks:", paste(levels(df$week_f), collapse=","), "\n")

# ── Block definitions ─────────────────────────────────────────
AA_NAMES <- c("Glycine","Alanine","Serine","Proline","Valine","Threonine",
              "Isoleucine","Asparagine","Lysine","Glutamine","Methionine",
              "Histidine","Phenylalanine","Arginine","Tyrosine","Aspartic acid",
              "Glutamic acid","Tryptophan","Sarcosine","Beta-alanine","Ornithine",
              "Citrulline","Homoarginine","GABA","Leucine","Taurine")
AA_SUMS  <- paste0(c("BCAA","EAA","NEAA","Total_AA"), "_sum_log10")

plasma_vars    <- c(paste0(AA_SUMS, "_plasma"), paste0(AA_NAMES, "_plasma"))
urine_vars     <- c(paste0(AA_SUMS, "_urine"),  paste0(AA_NAMES, "_urine"))
retention_vars <- paste0("ratio_log10_", AA_NAMES)
blood_vars     <- c("sodium","potassium","chloride","cholesterol","triglycerides",
                    "hdl","ldl","non_hdl","albumin","total_protein","bilirubin",
                    "urea","creatinine","uric_acid","AST","ALT","GGT","LDH","CRP")
body_vars      <- c("BMI","body_mass","relative_fat_mass","fat_free_mass","SMM",
                    "TBW","ECW","waist_circumference","FFMI","visceral_fat",
                    "ECW_TBW","PhaseAngle","BIVA_R","BIVA_Xc")

blocks <- list(
  plasma_aa          = plasma_vars,
  urine_aa           = urine_vars,
  aa_retention       = retention_vars,
  blood_biochemistry = blood_vars,
  body_composition   = body_vars
)

# Block display names and colors
block_labels <- c(
  plasma_aa          = "Plasma Amino Acids",
  urine_aa           = "Urine Amino Acids",
  aa_retention       = "AA Retention (log\u2081\u2080 plasma/urine)",
  blood_biochemistry = "Blood Biochemistry",
  body_composition   = "Body Composition"
)
SUPP_COLORS <- c(WPC="#5E35B1", RPI="#EF5350", PPI="#66BB6A", MIX="#FFA726")

# ── Helper: clean variable name for display ───────────────────
clean_name <- function(x) {
  x <- sub("_plasma$", " (plasma)", x)
  x <- sub("_urine$",  " (urine)",  x)
  x <- sub("^ratio_log10_", "",     x)
  x <- sub("_sum_log10_(plasma|urine)", " sum (\\1)", x)
  x
}

# ── Mixed model function ───────────────────────────────────────
run_lmm <- function(outcome, data) {
  d <- data %>%
    select(participant, supplement, week_n, week_f, all_of(outcome)) %>%
    rename(y = all_of(outcome)) %>%
    filter(!is.na(y))

  if (nlevels(droplevels(d$supplement)) < 2 || nrow(d) < 20) return(NULL)

  tryCatch({
    m <- lmerTest::lmer(y ~ supplement * week_n + (1 | participant),
                        data = d, REML = TRUE,
                        control = lmerControl(optimizer = "bobyqa",
                                              optCtrl = list(maxfun = 2e5)))
    at <- as.data.frame(anova(m, type = "III"))
    at$term <- rownames(at)
    at$outcome <- outcome
    at
  }, error = function(e) NULL)
}

# ── Emmeans time-course (for plotting) ───────────────────────
get_emmeans <- function(outcome, data) {
  d <- data %>%
    select(participant, supplement, week_n, week_f, all_of(outcome)) %>%
    rename(y = all_of(outcome)) %>%
    filter(!is.na(y))

  tryCatch({
    m <- lmerTest::lmer(y ~ supplement * week_n + (1 | participant),
                        data = d, REML = TRUE,
                        control = lmerControl(optimizer = "bobyqa",
                                              optCtrl = list(maxfun = 2e5)))
    em <- emmeans(m, ~ supplement | week_n, at = list(week_n = c(0, 4, 8)))
    as.data.frame(em)
  }, error = function(e) NULL)
}

# ── Run all models ─────────────────────────────────────────────
cat("\nRunning mixed models...\n")
all_results <- list()

for (block_name in names(blocks)) {
  vars <- intersect(blocks[[block_name]], names(df))
  cat(sprintf("  Block: %-22s  %d variables\n", block_name, length(vars)))

  res_list <- lapply(vars, function(v) run_lmm(v, df))
  res_list <- Filter(Negate(is.null), res_list)

  if (length(res_list) > 0) {
    res_df <- bind_rows(res_list)
    res_df$block <- block_name
    all_results[[block_name]] <- res_df
  }
}

results_all <- bind_rows(all_results)

# Rename anova columns (may vary by lmerTest version)
if ("Pr(>F)" %in% names(results_all)) {
  results_all$p_value <- results_all[["Pr(>F)"]]
} else if ("p.value" %in% names(results_all)) {
  results_all$p_value <- results_all$p.value
}

# Save full results
write.csv(results_all,
          file.path(DATA_DIR, "mixed_models_full_results.csv"),
          row.names = FALSE)
cat("  Saved: mixed_models_full_results.csv\n")

# ── Identify trending/significant variables ────────────────────
cat("\nFinding p <", P_THR, "variables...\n")

trending <- results_all %>%
  filter(!is.na(p_value), p_value < P_THR) %>%
  group_by(block, outcome) %>%
  summarise(
    min_p        = min(p_value, na.rm = TRUE),
    sig_terms    = paste(term[p_value < P_THR], collapse = "; "),
    supp_p       = min(p_value[grepl("^supplement$", term)],   na.rm = TRUE),
    week_p       = min(p_value[grepl("^week_n$",     term)],   na.rm = TRUE),
    interaction_p= min(p_value[grepl(":",             term)],  na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(block, min_p)

write.csv(trending,
          file.path(DATA_DIR, "mixed_models_trending.csv"),
          row.names = FALSE)
cat(sprintf("  %d variable × block combinations trending\n", nrow(trending)))
print(trending %>% select(block, outcome, min_p, sig_terms))

# ── P-value formatter with "ns" ───────────────────────────────
plab <- function(p, label) {
  if (is.na(p) || is.infinite(p)) return(paste0(label, ": ns"))
  stars <- if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "\u2020"
  if (p >= P_THR) return(paste0(label, ": ns"))
  paste0(label, ": p=", sprintf("%.3f", p), " ", stars)
}

# ── Tukey pairwise → letter groups ────────────────────────────
get_tukey_cld <- function(outcome, data) {
  d <- data %>%
    select(participant, supplement, week_n, all_of(outcome)) %>%
    rename(y = all_of(outcome)) %>%
    filter(!is.na(y))
  tryCatch({
    m   <- lmerTest::lmer(y ~ supplement * week_n + (1 | participant),
                          data = d, REML = TRUE,
                          control = lmerControl(optimizer = "bobyqa",
                                                optCtrl = list(maxfun = 2e5)))
    em  <- emmeans(m, ~ supplement)
    # Use multcomp::cld with multcompView installed
    cld <- suppressMessages(
      multcomp::cld(em, adjust = "tukey", Letters = letters, quiet = TRUE)
    )
    df_cld <- as.data.frame(cld)
    df_cld$supplement <- as.character(df_cld$supplement)
    df_cld$.group     <- trimws(df_cld$.group)
    df_cld
  }, error = function(e) NULL)
}

# ── Single-panel plot ──────────────────────────────────────────
make_timecourse_plot <- function(outcome, data, p_supp, p_week, p_int, cld_df) {

  raw <- data %>%
    select(supplement, week_f, all_of(outcome)) %>%
    rename(y = all_of(outcome)) %>%
    filter(!is.na(y)) %>%
    group_by(supplement, week_f) %>%
    summarise(mean = mean(y), se = sd(y) / sqrt(n()), .groups = "drop") %>%
    mutate(week_n = as.numeric(as.character(week_f)))

  # Stats subtitle inside plot (below title, above data)
  stat_line <- paste(plab(p_supp, "Supp"),
                     plab(p_week, "Week"),
                     plab(p_int,  "Int"),
                     sep = "  |  ")

  # Clean name: strip suffixes like (plasma)/(urine) added by clean_name
  title_txt <- clean_name(outcome)
  # Remove parenthetical matrix tags entirely
  title_txt <- gsub("\\s*\\(plasma\\)|\\s*\\(urine\\)", "", title_txt)

  # Tukey letters at W8 — only if more than one distinct group exists
  letter_df <- NULL
  if (!is.null(cld_df)) {
    n_distinct_groups <- length(unique(trimws(cld_df$.group)))
    if (n_distinct_groups > 1) {
      w8 <- raw %>% filter(week_n == 8) %>%
        select(supplement, mean, se) %>%
        left_join(cld_df %>% select(supplement, .group), by = "supplement")
      # Place letters to the right of W8 point
      letter_df <- w8 %>% mutate(x_letter = 8.35)
    }
  }

  y_range <- max(raw$mean + raw$se, na.rm = TRUE) - min(raw$mean - raw$se, na.rm = TRUE)

  p <- ggplot(raw, aes(x = week_n, y = mean,
                       color = supplement, fill = supplement,
                       group = supplement)) +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se),
                alpha = 0.12, color = NA) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.2) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.35, linewidth = 0.55) +
    scale_color_manual(values = SUPP_COLORS) +
    scale_fill_manual(values  = SUPP_COLORS, guide = "none") +
    scale_x_continuous(breaks = c(0, 4, 8), labels = c("W0", "W4", "W8"),
                       limits = c(-0.5, if (!is.null(letter_df)) 10.2 else 9.5)) +
    labs(title    = title_txt,
         subtitle = stat_line,
         x = NULL, y = NULL,
         color = NULL, fill = NULL) +
    theme_classic(base_size = 9) +
    theme(
      plot.title      = element_text(size = 8, face = "bold", hjust = 0,
                                     margin = margin(b = 1)),
      plot.subtitle   = element_text(size = 5.5, color = "grey40", hjust = 0,
                                     margin = margin(b = 3)),
      legend.position = "none",
      axis.text       = element_text(size = 7),
      plot.margin     = margin(4, 6, 2, 4)
    )

  # Add Tukey letters to the right of each W8 point
  if (!is.null(letter_df) && nrow(letter_df) > 0) {
    p <- p + geom_text(data = letter_df,
                       aes(x = x_letter, y = mean, label = .group,
                           color = supplement),
                       size = 2.6, fontface = "bold", show.legend = FALSE,
                       hjust = 0)
  }
  p
}

# ── Generate panels per block ──────────────────────────────────
cat("\nGenerating panel plots...\n")

# A4 usable: 7.28 × 10.47 in (at 25.4mm/in, 185mm × 266mm)
A4_W <- 7.28
A4_H <- 10.47

for (block_name in names(blocks)) {
  tr_block <- trending %>% filter(block == block_name)
  if (nrow(tr_block) == 0) {
    cat(sprintf("  %s: no trending variables, skipping\n", block_name))
    next
  }
  cat(sprintf("  %s: %d trending variables\n", block_name, nrow(tr_block)))

  plot_list <- list()
  for (i in seq_len(nrow(tr_block))) {
    v      <- tr_block$outcome[i]
    p_s    <- tr_block$supp_p[i]
    p_w    <- tr_block$week_p[i]
    p_i    <- tr_block$interaction_p[i]

    cld_df <- get_tukey_cld(v, df)
    pp     <- make_timecourse_plot(v, df, p_s, p_w, p_i, cld_df)
    plot_list[[v]] <- pp
  }

  # Square-ish grid: 3 cols max, or 2 if <= 4 plots
  n_plots <- length(plot_list)
  n_col   <- if (n_plots <= 4) 2 else 3
  n_row   <- ceiling(n_plots / n_col)

  # Each cell: A4_W / n_col wide, proportional height
  cell_w  <- A4_W / n_col
  cell_h  <- min(cell_w * 1.05, (A4_H - 0.9) / n_row)   # slight portrait ratio
  fig_w   <- A4_W
  fig_h   <- min(A4_H, n_row * cell_h + 0.9)             # 0.9 for title+legend

  # Set legend on first plot so patchwork collects it
  plot_list[[1]] <- plot_list[[1]] +
    theme(legend.position = "bottom",
          legend.title    = element_blank(),
          legend.text     = element_text(size = 8),
          legend.key.size = unit(0.4, "cm"))

  panel_final <- wrap_plots(plot_list, ncol = n_col, guides = "collect") +
    plot_annotation(
      title    = block_labels[[block_name]],
      subtitle = sprintf(
        "LMM: y ~ supplement \u00d7 week + (1|participant)  |  Post-hoc: Tukey  |  mean \u00b1 SE  |  p < %.2f shown",
        P_THR),
      theme = theme(
        plot.title    = element_text(size = 12, face = "bold"),
        plot.subtitle = element_text(size = 7.5, color = "grey40"),
        legend.position = "bottom",
        legend.title  = element_blank(),
        legend.text   = element_text(size = 8)
      )
    )

  fname <- file.path(FIG_DIR, sprintf("mixed_%s_trending.png", block_name))
  ggsave(fname, panel_final,
         width = fig_w, height = fig_h, dpi = 250, limitsize = FALSE)
  cat(sprintf("    Saved: %s  [%.1f x %.1f in]\n", fname, fig_w, fig_h))

  file.copy(fname, file.path(FINAL_DIR, basename(fname)), overwrite = TRUE)
}

cat("\n=== DONE ===\n")
