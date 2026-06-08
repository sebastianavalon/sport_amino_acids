#!/usr/bin/env Rscript
# Purpose: R implementation of the integrated processing pipeline.
# Usage: see README.md.

# ============================================================
# Amino Acid Integration Pipeline (R version)
# ============================================================
# Mirrors pipeline.py: merges AA (plasma + urine), SECA, and blood
# into unified analytic table with derived variables.
# ============================================================

suppressPackageStartup <- function(pkg) {
  suppressWarnings(suppressMessages(library(pkg, character.only = TRUE)))
}
suppressPackageStartup("dplyr")
suppressPackageStartup("tidyr")
suppressPackageStartup("tibble")
suppressPackageStartup("stringr")
suppressPackageStartup("purrr")

# Utility: write_csv replacement using base R
write_csv_base <- function(df, path) {
  write.csv(df, path, row.names = FALSE, fileEncoding = "UTF-8")
}

# Utility: read_tsv replacement using base R
read_tsv_base <- function(path, col_types_all_char = FALSE, encoding = "UTF-8") {
  if (col_types_all_char) {
    df <- tryCatch(
      read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                 colClasses = "character", fileEncoding = encoding, check.names = FALSE),
      error = function(e) {
        for (enc in c("latin1", "CP1252")) {
          res <- tryCatch(
            read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                       colClasses = "character", fileEncoding = enc, check.names = FALSE),
            error = function(e2) NULL)
          if (!is.null(res)) return(res)
        }
        stop(e)
      }
    )
  } else {
    df <- tryCatch(
      read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                 fileEncoding = encoding, check.names = FALSE),
      error = function(e) {
        for (enc in c("latin1", "CP1252")) {
          res <- tryCatch(
            read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                       fileEncoding = enc, check.names = FALSE),
            error = function(e2) NULL)
          if (!is.null(res)) return(res)
        }
        stop(e)
      }
    )
  }
  as_tibble(df)
}

# ============================================================
# CONFIGURATION
# ============================================================

DATA_DIR <- "/home/avalon/aminokwasy/zbiorcze_wszystko"

OUTPUT_DIR <- file.path(DATA_DIR, "output")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("Data directory:", DATA_DIR, "\n")
cat("Output directory:", OUTPUT_DIR, "\n\n")

# Amino acid groups
BCAA <- c("Leucine", "Isoleucine", "Valine")
EAA  <- c(BCAA, "Threonine", "Methionine", "Phenylalanine", "Tryptophan", "Lysine", "Histidine")
NEAA <- c("Glycine", "Alanine", "Serine", "Proline", "Asparagine", "Glutamine",
           "Arginine", "Tyrosine", "Aspartic acid", "Glutamic acid")
OTHER_AA <- c("Sarcosine", "Beta-alanine", "Ornithine", "Citrulline", "Homoarginine", "GABA", "Taurine")
ALL_AA_NAMES <- unique(c(EAA, NEAA, OTHER_AA))

GROUP_MAP <- c("1" = "WPC", "2" = "RPI", "3" = "PPI", "4" = "MIX")

BLOOD_COLS_CLEAN <- c(
  "sample_code", "supplement", "sodium", "potassium", "chloride",
  "cholesterol", "triglycerides", "hdl", "ldl", "non_hdl",
  "albumin", "total_protein", "bilirubin", "urea", "creatinine",
  "uric_acid", "AST", "ALT", "GGT", "LDH", "CRP"
)
BLOOD_NUMERIC_COLS <- BLOOD_COLS_CLEAN[3:length(BLOOD_COLS_CLEAN)]

SECA_PATTERNS <- list(
  "BMI value"                                        = "BMI",
  "Masa cia"                                         = "body_mass",
  "Relative fat mass value"                          = "relative_fat_mass",
  "Fat-free mass value"                              = "fat_free_mass",
  "Skeletal muscle mass value"                       = "SMM",
  "Total Body Water value"                           = "TBW",
  "Extracellular water value"                        = "ECW",
  "waist circumference value"                        = "waist_circumference",
  "FFMI value"                                       = "FFMI",
  "visceral adipose tissue value"                    = "visceral_fat",
  "Ecw by Tbw value"                                 = "ECW_TBW",
  "PhaseAngle value"                                 = "PhaseAngle",
  "Bioelectric impedance vector analysis R value"    = "BIVA_R",
  "Bioelectric impedance vector analysis Xc value"   = "BIVA_Xc"
)

# ============================================================
# HELPER: clean blood values
# ============================================================
clean_blood_val <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("brak", "", "-", "NA")] <- NA_character_

  # Handle "<X" (below LOD) -> LOD/2
  lod_mask <- grepl("^<", x) & !is.na(x)
  lod_vals <- gsub("^<", "", x[lod_mask])
  lod_vals <- gsub(",", ".", lod_vals)
  x[lod_mask] <- as.character(as.numeric(lod_vals) / 2)

  # Handle text (letters present)
  has_text <- grepl("[a-zA-Z\u0105\u0107\u0119\u0142\u0144\u00f3\u015b\u017a\u017c]", x) & !is.na(x)
  x[has_text] <- NA_character_

  # Comma -> dot
  x <- gsub(",", ".", x)

  # Multiple dots -> NA
  multi_dot <- sapply(x, function(s) {
    if (is.na(s)) return(FALSE)
    sum(charToRaw(s) == charToRaw(".")) > 1
  })
  x[multi_dot] <- NA_character_

  suppressWarnings(as.numeric(x))
}

# ============================================================
# PHASE 1a: LOAD AMINO ACIDS
# ============================================================
cat(strrep("=", 60), "\n")
cat("PHASE 1a: Loading amino acid data...\n")

mocz <- read_tsv_base(file.path(DATA_DIR, "mocz__A_wide__log10.txt"))
names(mocz) <- trimws(names(mocz))
mocz <- mocz %>%
  rename(participant = uczestnik, week = czas, supplement = suplement) %>%
  mutate(matrix = "urine")

osocze <- read_tsv_base(file.path(DATA_DIR, "osocze__A_wide__log10.txt"))
names(osocze) <- trimws(names(osocze))
osocze <- osocze %>% mutate(matrix = "plasma")

aa <- bind_rows(mocz, osocze) %>% mutate(week = as.integer(week))

id_cols  <- c("participant", "week", "supplement", "matrix")
aa_cols  <- setdiff(names(aa), id_cols)

cat("  Urine:", nrow(mocz), "rows\n")
cat("  Plasma:", nrow(osocze), "rows\n")
cat("  Combined:", nrow(aa), "rows,", n_distinct(aa$participant), "participants\n")
cat("  Amino acids (", length(aa_cols), "):", paste(aa_cols, collapse = ", "), "\n")

# ============================================================
# PHASE 1b: LOAD BLOOD
# ============================================================
cat("\nPHASE 1b: Loading blood data...\n")

read_blood_file <- function(fpath, week_val) {
  df <- read_tsv_base(fpath, col_types_all_char = TRUE, encoding = "latin1")
  names(df) <- BLOOD_COLS_CLEAN[seq_len(ncol(df))]
  df$week <- week_val
  cat("  ", basename(fpath), ":", nrow(df), "rows\n")
  return(df)
}

blood_files <- list(
  list(file = "KREW UŁOZONA_czas_0.txt", week = 0L),
  list(file = "KREW UŁOZONA_czas_1.txt", week = 4L),
  list(file = "KREW UŁOZONA_czas_2.txt", week = 8L)
)

blood_list <- lapply(blood_files, function(bf) {
  read_blood_file(file.path(DATA_DIR, bf$file), bf$week)
})
blood <- bind_rows(blood_list)

# Parse codes A.B.CC
blood <- blood %>%
  mutate(
    code_prefix = sapply(strsplit(sample_code, "\\."), `[`, 1),
    group_code  = sapply(strsplit(sample_code, "\\."), `[`, 2),
    participant = paste0("participant_", str_pad(sapply(strsplit(sample_code, "\\."), `[`, 3), 2, pad = "0")),
    group       = unname(GROUP_MAP[group_code])
  )

# Validate group vs supplement
mismatch <- blood %>% filter(group != supplement)
if (nrow(mismatch) > 0) {
  cat("  WARNING:", nrow(mismatch), "group/supplement mismatches!\n")
} else {
  cat("  Group/supplement validation: OK (100% match)\n")
}

# Clean numeric columns
for (col in BLOOD_NUMERIC_COLS) {
  if (col %in% names(blood)) {
    blood[[col]] <- clean_blood_val(blood[[col]])
  }
}

blood <- blood %>%
  filter(!is.na(participant)) %>%
  mutate(supplement = group)

# --- Fix known data-entry errors in source file ---
# LDL 7822 → 78.22 (missing decimal; confirmed by Friedewald: 169.9-72.5-95.9/5=78.22)
mask_ldl <- blood$participant == "participant_47" & blood$week == 0 & !is.na(blood$ldl) & blood$ldl == 7822
if (any(mask_ldl)) {
  blood$ldl[mask_ldl] <- 78.22
  cat("  FIX: participant_47 W0 LDL 7822 → 78.22\n")
}
# Creatinine 10.4 → 1.04 (missing decimal; same participant W4=0.97)
mask_cr <- blood$participant == "participant_16" & blood$week == 0 & !is.na(blood$creatinine) & blood$creatinine == 10.4
if (any(mask_cr)) {
  blood$creatinine[mask_cr] <- 1.04
  cat("  FIX: participant_16 W0 creatinine 10.4 → 1.04\n")
}

# Keep relevant columns
blood_keep <- c("participant", "supplement", "week", "sample_code", "code_prefix",
                intersect(BLOOD_NUMERIC_COLS, names(blood)))
blood <- blood %>% select(all_of(blood_keep))

cat("  Combined:", nrow(blood), "rows,", n_distinct(blood$participant), "participants\n")

# ============================================================
# PHASE 1c: LOAD SECA
# ============================================================
cat("\nPHASE 1c: Loading SECA data...\n")

seca_raw <- read_tsv_base(file.path(DATA_DIR, "SECA.txt"), encoding = "latin1")
cat("  Raw:", nrow(seca_raw), "rows,", ncol(seca_raw), "columns\n")

# Timepoint from id suffix: A.B.CC-T (T: 0->0, 1->4, 2->8)
tp_map <- c("0" = 0L, "1" = 4L, "2" = 8L)
seca_raw <- seca_raw %>%
  mutate(
    tp_suffix = str_extract(id, "\\d+$"),
    week = tp_map[tp_suffix]
  ) %>%
  filter(!is.na(week))

seca_raw <- seca_raw %>%
  rename(participant = uczestnik, supplement = Typ_produktu)

# Select target columns by partial matching
selected_cols <- c(participant = "participant", supplement = "supplement", week = "week")
for (pattern in names(SECA_PATTERNS)) {
  clean_name <- SECA_PATTERNS[[pattern]]
  matched <- names(seca_raw)[grepl(pattern, names(seca_raw), fixed = TRUE)]
  if (length(matched) > 0) {
    selected_cols[matched[1]] <- clean_name
  } else {
    cat("  WARNING: no column matching '", pattern, "'\n")
  }
}

seca <- seca_raw %>%
  select(all_of(names(selected_cols)))
names(seca) <- unname(selected_cols[names(seca)])

# Convert to numeric
seca_num_cols <- setdiff(names(seca), c("participant", "supplement", "week"))
for (col in seca_num_cols) {
  seca[[col]] <- seca[[col]] %>%
    as.character() %>%
    gsub(",", ".", .) %>%
    trimws()
  seca[[col]][seca[[col]] %in% c("-", "", "nan", "None")] <- NA_character_
  seca[[col]] <- suppressWarnings(as.numeric(seca[[col]]))
}
seca$week <- as.integer(seca$week)

cat("  Reduced:", nrow(seca), "rows,", ncol(seca), "columns\n")
cat("  Participants:", n_distinct(seca$participant), "\n")

# ============================================================
# PHASE 1d: CROSS-VALIDATION
# ============================================================
cat("\n", strrep("=", 60), "\n")
cat("PHASE 1d: Cross-validation...\n")

aa_parts    <- unique(aa$participant)
blood_parts <- unique(blood$participant)
seca_parts  <- unique(seca$participant)
all_parts   <- sort(unique(c(aa_parts, blood_parts, seca_parts)))

cat("  AA participants:   ", length(aa_parts), "\n")
cat("  Blood participants:", length(blood_parts), "\n")
cat("  SECA participants: ", length(seca_parts), "\n")
cat("  Union (total):     ", length(all_parts), "\n")
cat("  In all 3 sources:  ", length(intersect(intersect(aa_parts, blood_parts), seca_parts)), "\n")

# Presence table
presence_rows <- lapply(all_parts, function(p) {
  get_group <- function(df) {
    sub <- df %>% filter(participant == p)
    if (nrow(sub) > 0) unique(na.omit(sub$supplement)) else character(0)
  }
  groups <- unique(c(get_group(aa), get_group(blood), get_group(seca)))

  get_weeks <- function(df) {
    sub <- df %>% filter(participant == p)
    if (nrow(sub) > 0) sort(unique(sub$week)) else integer(0)
  }

  aa_w    <- get_weeks(aa %>% filter(matrix == "plasma"))
  blood_w <- get_weeks(blood)
  seca_w  <- get_weeks(seca)

  tibble(
    participant   = p,
    group         = paste(sort(groups), collapse = "/"),
    in_aa         = length(aa_w) > 0,
    in_blood      = length(blood_w) > 0,
    in_seca       = length(seca_w) > 0,
    aa_weeks      = paste(aa_w, collapse = ","),
    blood_weeks   = paste(blood_w, collapse = ","),
    seca_weeks    = paste(seca_w, collapse = ","),
    aa_n_tp       = length(aa_w),
    blood_n_tp    = length(blood_w),
    seca_n_tp     = length(seca_w),
    n_sources     = sum(c(length(aa_w) > 0, length(blood_w) > 0, length(seca_w) > 0))
  )
})
presence <- bind_rows(presence_rows)
write_csv_base(presence, file.path(OUTPUT_DIR, "presence_table_R.csv"))
cat("  Presence table:", nrow(presence), "participants saved\n")

# ============================================================
# PHASE 2: DERIVED VARIABLES
# ============================================================
cat("\n", strrep("=", 60), "\n")
cat("PHASE 2a: Computing amino acid sums...\n")

available_aa <- intersect(aa_cols, names(aa))
aa_group_defs <- list(
  BCAA     = intersect(BCAA, available_aa),
  EAA      = intersect(EAA, available_aa),
  NEAA     = intersect(NEAA, available_aa),
  Total_AA = intersect(ALL_AA_NAMES, available_aa)
)

for (gname in names(aa_group_defs)) {
  gcols <- aa_group_defs[[gname]]
  if (length(gcols) > 0) {
    linear_sum <- rowSums(10^aa[, gcols, drop = FALSE], na.rm = FALSE)
    aa[[paste0(gname, "_sum_log10")]]  <- log10(linear_sum)
    aa[[paste0(gname, "_sum_linear")]] <- linear_sum
    cat("  ", gname, ":", length(gcols), "AA\n")
  }
}

# ---- Deltas ----
cat("PHASE 2b: Computing deltas...\n")

compute_deltas <- function(df, value_cols, id_cols) {
  baseline <- df %>% filter(week == 0)
  results <- list()
  for (tw in c(4, 8)) {
    target <- df %>% filter(week == tw)
    joined <- inner_join(baseline, target, by = id_cols, suffix = c("_base", "_target"))
    if (nrow(joined) == 0) next

    delta_df <- joined %>% select(all_of(id_cols))
    delta_df$week <- tw
    for (vc in value_cols) {
      delta_df[[paste0("delta_", vc)]] <- joined[[paste0(vc, "_target")]] - joined[[paste0(vc, "_base")]]
    }
    results[[length(results) + 1]] <- delta_df
  }
  if (length(results) > 0) bind_rows(results) else tibble()
}

sum_cols_log10 <- grep("_sum_log10$", names(aa), value = TRUE)
all_val_cols <- c(aa_cols, sum_cols_log10)

deltas_aa <- compute_deltas(aa, all_val_cols, id_cols = c("participant", "supplement", "matrix"))
cat("  AA delta rows:", nrow(deltas_aa), "\n")

seca_num_cols2 <- setdiff(names(seca), c("participant", "supplement", "week"))
deltas_seca <- compute_deltas(seca, seca_num_cols2, id_cols = c("participant", "supplement"))
cat("  SECA delta rows:", nrow(deltas_seca), "\n")

blood_num_cols2 <- intersect(BLOOD_NUMERIC_COLS, names(blood))
deltas_blood <- compute_deltas(blood, blood_num_cols2, id_cols = c("participant", "supplement"))
cat("  Blood delta rows:", nrow(deltas_blood), "\n")

# ---- AUC ----
cat("PHASE 2c: Computing AUC...\n")

compute_auc <- function(df, value_cols, id_cols) {
  # Filter to participants that have all 3 timepoints
  complete_ids <- df %>%
    group_by(across(all_of(id_cols))) %>%
    summarise(has_all = all(c(0, 4, 8) %in% week), .groups = "drop") %>%
    filter(has_all)

  if (nrow(complete_ids) == 0) return(tibble())

  grp_df <- semi_join(df, complete_ids, by = id_cols)

  w0 <- grp_df %>% filter(week == 0)
  w4 <- grp_df %>% filter(week == 4)
  w8 <- grp_df %>% filter(week == 8)

  joined <- inner_join(w0, w4, by = id_cols, suffix = c("_0", "_4")) %>%
    inner_join(w8 %>% rename_with(~paste0(., "_8"), all_of(value_cols)), by = id_cols)

  auc_df <- joined %>% select(all_of(id_cols))
  for (vc in value_cols) {
    auc_df[[paste0("AUC_", vc)]] <- 2 * joined[[paste0(vc, "_0")]] +
      4 * joined[[paste0(vc, "_4")]] +
      2 * joined[[paste0(vc, "_8")]]
  }
  auc_df
}

auc_aa <- compute_auc(aa, all_val_cols, id_cols = c("participant", "supplement", "matrix"))
cat("  AUC rows:", nrow(auc_aa), "\n")

# ---- Urine/Plasma ratio ----
cat("PHASE 2d: Computing urine/plasma ratios...\n")

urine_df  <- aa %>% filter(matrix == "urine")
plasma_df <- aa %>% filter(matrix == "plasma")

ratios <- inner_join(
  urine_df %>% select(participant, supplement, week, all_of(aa_cols)),
  plasma_df %>% select(participant, supplement, week, all_of(aa_cols)),
  by = c("participant", "supplement", "week"),
  suffix = c("_u", "_p")
)

ratio_result <- ratios %>% select(participant, supplement, week)
for (ac in aa_cols) {
  ratio_result[[paste0("ratio_log10_", ac)]] <- ratios[[paste0(ac, "_u")]] - ratios[[paste0(ac, "_p")]]
}
cat("  Ratio rows:", nrow(ratio_result), "\n")

# ============================================================
# PHASE 3: MERGE FINAL TABLE
# ============================================================
cat("\n", strrep("=", 60), "\n")
cat("PHASE 3: Building final analytic table...\n")

id_vars <- c("participant", "supplement", "week")
sum_cols_all <- grep("_sum_", names(aa), value = TRUE)
val_cols_all <- c(aa_cols, sum_cols_all)

# Pivot AA to wide
plasma_wide <- aa %>%
  filter(matrix == "plasma") %>%
  select(all_of(c(id_vars, val_cols_all))) %>%
  rename_with(~ paste0(., "_plasma"), all_of(val_cols_all))

urine_wide <- aa %>%
  filter(matrix == "urine") %>%
  select(all_of(c(id_vars, val_cols_all))) %>%
  rename_with(~ paste0(., "_urine"), all_of(val_cols_all))

merged <- full_join(plasma_wide, urine_wide, by = id_vars)
cat("  AA wide:", nrow(merged), "x", ncol(merged), "\n")

# + SECA
merged <- full_join(merged, seca, by = id_vars)
cat("  + SECA:", nrow(merged), "x", ncol(merged), "\n")

# + Blood
blood_for_merge <- blood %>% select(-any_of(c("sample_code", "code_prefix")))
merged <- full_join(merged, blood_for_merge, by = id_vars)
cat("  + Blood:", nrow(merged), "x", ncol(merged), "\n")

# + Ratios
if (nrow(ratio_result) > 0) {
  ratio_cols <- grep("^ratio_log10_", names(ratio_result), value = TRUE)
  merged <- left_join(merged, ratio_result %>% select(all_of(c(id_vars, ratio_cols))),
                      by = id_vars)
}

# + AA deltas (by matrix)
if (nrow(deltas_aa) > 0) {
  d_cols <- grep("^delta_", names(deltas_aa), value = TRUE)
  for (mx in c("plasma", "urine")) {
    d <- deltas_aa %>%
      filter(matrix == mx) %>%
      select(-matrix) %>%
      rename_with(~ paste0(., "_", mx), all_of(d_cols))
    merged <- left_join(merged, d, by = id_vars)
  }
}

# + SECA deltas
if (nrow(deltas_seca) > 0) {
  merged <- left_join(merged, deltas_seca, by = id_vars)
}

# + Blood deltas
if (nrow(deltas_blood) > 0) {
  merged <- left_join(merged, deltas_blood, by = id_vars)
}

# + AUC (broadcast to all weeks)
if (nrow(auc_aa) > 0) {
  for (mx in c("plasma", "urine")) {
    a <- auc_aa %>%
      filter(matrix == mx) %>%
      select(-matrix)
    a_cols <- grep("^AUC_", names(a), value = TRUE)
    a <- a %>% rename_with(~ paste0(., "_", mx), all_of(a_cols))
    merged <- left_join(merged, a, by = c("participant", "supplement"))
  }
}

# Completeness flags
plasma_val_cols <- head(grep("_plasma$", names(merged), value = TRUE), 3)
seca_val_cols2  <- head(intersect(unname(unlist(SECA_PATTERNS)), names(merged)), 3)
blood_val_cols2 <- head(intersect(BLOOD_NUMERIC_COLS, names(merged)), 3)

merged <- merged %>%
  mutate(
    has_aa    = if (length(plasma_val_cols) > 0) rowSums(!is.na(across(all_of(plasma_val_cols)))) > 0 else FALSE,
    has_seca  = if (length(seca_val_cols2) > 0) rowSums(!is.na(across(all_of(seca_val_cols2)))) > 0 else FALSE,
    has_blood = if (length(blood_val_cols2) > 0) rowSums(!is.na(across(all_of(blood_val_cols2)))) > 0 else FALSE,
    completeness = has_aa + has_seca + has_blood
  ) %>%
  arrange(participant, week)

write_csv_base(merged, file.path(OUTPUT_DIR, "final_analytic_table_R.csv"))
cat("\n  Final:", nrow(merged), "rows x", ncol(merged), "columns\n")
cat("  Saved:", file.path(OUTPUT_DIR, "final_analytic_table_R.csv"), "\n")

# ============================================================
# PHASE 4a: PLS-PM BLOCKS
# ============================================================
cat("\n", strrep("=", 60), "\n")
cat("PHASE 4a: Building PLS-PM blocks...\n")

top_aa_names <- c("Leucine", "Isoleucine", "Valine", "Glutamine", "Alanine", "Glycine")

pls_blocks <- list(
  diet = "supplement",
  plasma_aa = c(
    paste0(c("BCAA", "EAA", "NEAA", "Total_AA"), "_sum_log10_plasma"),
    paste0(top_aa_names, "_plasma")
  ),
  urine_aa = c(
    paste0(c("BCAA", "EAA", "NEAA", "Total_AA"), "_sum_log10_urine"),
    paste0(top_aa_names, "_urine")
  ),
  body_composition = c("relative_fat_mass", "SMM", "PhaseAngle", "ECW_TBW",
                        "visceral_fat", "waist_circumference"),
  blood_biochemistry = c("cholesterol", "hdl", "ldl", "CRP", "albumin",
                          "creatinine", "triglycerides", "uric_acid")
)

# Filter to existing columns
pls_blocks <- lapply(pls_blocks, function(cols) intersect(cols, names(merged)))
all_pls_cols <- unique(c(id_vars, unlist(pls_blocks)))

pls <- merged %>% select(all_of(all_pls_cols))
write_csv_base(pls, file.path(OUTPUT_DIR, "pls_pm_blocks_R.csv"))

# Block definitions
sink(file.path(OUTPUT_DIR, "pls_pm_block_definitions_R.txt"))
for (bn in names(pls_blocks)) {
  cat(sprintf("\n[%s]\n", bn))
  for (c in pls_blocks[[bn]]) cat(sprintf("  %s\n", c))
}
sink()

cat("  PLS-PM:", nrow(pls), "rows,", ncol(pls), "cols\n")
for (bn in names(pls_blocks)) cat("    ", bn, ":", length(pls_blocks[[bn]]), "vars\n")

# ============================================================
# PHASE 4b: NETWORK ANALYSIS FILES
# ============================================================
cat("\nPHASE 4b: Building network analysis files...\n")

net_plasma <- paste0(intersect(aa_cols, colnames(aa)), "_plasma")
net_plasma <- intersect(net_plasma, names(merged))
net_urine  <- paste0(intersect(aa_cols, colnames(aa)), "_urine")
net_urine  <- intersect(net_urine, names(merged))
net_ratios <- grep("^ratio_log10_", names(merged), value = TRUE)
net_seca   <- intersect(c("relative_fat_mass", "SMM", "PhaseAngle", "ECW_TBW",
                            "visceral_fat", "waist_circumference", "BMI", "FFMI", "body_mass"),
                         names(merged))
net_blood  <- intersect(c("cholesterol", "hdl", "ldl", "CRP", "albumin",
                            "triglycerides", "uric_acid", "creatinine"), names(merged))
net_cols <- c(net_plasma, net_urine, net_ratios, net_seca, net_blood)

# Raw
net_raw <- merged %>% select(all_of(c(id_vars, net_cols)))
write_csv_base(net_raw, file.path(OUTPUT_DIR, "network_analysis_raw_R.csv"))
cat("  Raw:", nrow(net_raw), "x", ncol(net_raw), "\n")

# Delta
delta_all_cols <- grep("^delta_", names(merged), value = TRUE)
if (length(delta_all_cols) > 0) {
  net_delta <- merged %>%
    filter(week %in% c(4, 8)) %>%
    select(all_of(c(id_vars, delta_all_cols)))
  write_csv_base(net_delta, file.path(OUTPUT_DIR, "network_analysis_delta_R.csv"))
  cat("  Delta:", nrow(net_delta), "x", ncol(net_delta), "\n")
}

# Z-score
net_zs <- merged %>% select(all_of(c(id_vars, net_cols)))
for (col in net_cols) {
  vals <- net_zs[[col]]
  vals_clean <- vals[!is.na(vals)]
  if (length(vals_clean) > 1 && sd(vals_clean) > 0) {
    net_zs[[col]] <- (vals - mean(vals_clean)) / sd(vals_clean)
  }
}
write_csv_base(net_zs, file.path(OUTPUT_DIR, "network_analysis_zscore_R.csv"))
cat("  Z-score:", nrow(net_zs), "x", ncol(net_zs), "\n")

# ============================================================
# PHASE 5: QUALITY REPORT
# ============================================================
cat("\n", strrep("=", 60), "\n")
cat("PHASE 5: Quality report\n")
cat(strrep("=", 60), "\n")

report <- character()
report <- c(report, "DATA QUALITY REPORT (R)", strrep("=", 40))
report <- c(report, sprintf("\n1. DIMENSIONS"))
report <- c(report, sprintf("   Rows: %d, Columns: %d", nrow(merged), ncol(merged)))
report <- c(report, sprintf("   Participants: %d", n_distinct(merged$participant)))
report <- c(report, sprintf("   Weeks: %s", paste(sort(unique(merged$week)), collapse = ", ")))
report <- c(report, sprintf("   Supplements: %s",
                              paste(sort(unique(na.omit(merged$supplement))), collapse = ", ")))

report <- c(report, sprintf("\n2. COMPLETENESS"))
report <- c(report, sprintf("   Total participants: %d", nrow(presence)))
for (src in c("aa", "blood", "seca")) {
  col_name <- paste0(src, "_n_tp")
  for (n in c(3, 2, 1, 0)) {
    cnt <- sum(presence[[col_name]] == n)
    if (cnt > 0) report <- c(report, sprintf("   %s: %d timepoints -> %d participants", src, n, cnt))
  }
}

report <- c(report, sprintf("\n3. MISSING VALUES (top 30)"))
miss_counts <- colSums(is.na(merged))
miss_counts <- sort(miss_counts, decreasing = TRUE)
miss_pct <- round(miss_counts / nrow(merged) * 100, 1)
for (i in seq_len(min(30, length(miss_counts)))) {
  if (miss_pct[i] > 0) {
    report <- c(report, sprintf("   %s: %.1f%% (%d/%d)",
                                 names(miss_counts)[i], miss_pct[i],
                                 miss_counts[i], nrow(merged)))
  }
}

report <- c(report, sprintf("\n4. DUPLICATES"))
dupes <- sum(duplicated(merged %>% select(all_of(c("participant", "supplement", "week")))))
report <- c(report, sprintf("   Duplicate rows: %d", dupes))

cat(paste(report, collapse = "\n"), "\n")
writeLines(report, file.path(OUTPUT_DIR, "quality_report_R.txt"))

# ============================================================
cat("\n", strrep("=", 60), "\n")
cat("PIPELINE COMPLETE (R)\n")
cat("Output:", OUTPUT_DIR, "\n")
for (f in sort(list.files(OUTPUT_DIR, pattern = "_R\\."))) {
  sz <- file.size(file.path(OUTPUT_DIR, f))
  cat(sprintf("  %s (%s bytes)\n", f, format(sz, big.mark = ",")))
}
