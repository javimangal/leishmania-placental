#### About this script ####
## Title: Table 1 – Comparison of maternal and infant characteristics by
##        Leishmania PCR group
##
## Author: Liliana Fernandez-Urrutia, Javier Mancilla-Galindo
## ORCiD (LFU): https://orcid.org/0009-0001-9252-2636
## ORCiD (JMG): https://orcid.org/0000-0002-0718-467X
##
## Purpose: Builds Table 1 comparing maternal sociodemographic, reproductive,
##          and clinical characteristics, as well as infant sex and newborn oral
##          PCR results, between PCR-negative and PCR-positive groups.
##          The summary format (mean ± SD, median (IQR), or n (%)) is indicated
##          directly in each row label rather than in the column header.
##          Statistical tests:
##            ^a^ Welch's two-sample t-test          (continuous, approx. normal)
##            ^b^ Chi-squared test                   (categorical, > 2 categories)
##            ^c^ Wilcoxon rank-sum test             (continuous/ordinal, skewed)
##            ^d^ Fisher's exact test                (binary categorical variables)
##          Raw p-values are supplemented by Benjamini-Hochberg (BH) adjusted
##          q-values computed across all hypothesis tests in the table.
##          Exports HTML (for manuscript .qmd), CSV, and RDS to output_tables/.
##
## Note: Sourced into Leish_Placenta_Analysis.qmd after load_data.R.
##       Relies on packages and directories already loaded by load_data.R.

#### START ####

# ── Helper functions ───────────────────────────────────────────────────────────

fmt_mean_sd <- function(x) {
  sprintf("%.1f \u00b1 %.1f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

fmt_median_iqr <- function(x) {
  q <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
  sprintf("%.1f (%.1f\u2013%.1f)", q[2], q[1], q[3])
}

fmt_n_pct <- function(x) {
  n <- sum(x == 1L, na.rm = TRUE)
  N <- sum(!is.na(x))
  sprintf("%d (%.1f)", n, 100 * n / N)
}

fmt_p <- function(p, label = "") {
  if (is.na(p)) return("")
  p_str <- if (p < 0.001) "<0.001" else sprintf("%.2f", p)
  if (nchar(label) > 0) paste0(p_str, label) else p_str
}

fmt_q <- function(q) {
  if (is.na(q)) return("")
  if (q < 0.001) "<0.001" else sprintf("%.2f", q)
}

# ── Superscripts  ─────────────────────────────────────────────────────────────
SUP_A <- "\u1d43"      # Welch's t-test
SUP_B <- "\u1d47"      # Chi-squared test
SUP_C <- "\u1d9c"      # Wilcoxon rank-sum
SUP_D <- "\u1d48"      # Fisher's exact

# ── Working subsets ───────────────────────────────────────────────────────────

all <- data_leishmania
neg <- data_leishmania |> filter(pcr_bin == 0L)
pos <- data_leishmania |> filter(pcr_bin == 1L)

multi     <- all |> filter(multipara == 1L)
multi_neg <- neg |> filter(multipara == 1L)
multi_pos <- pos |> filter(multipara == 1L)

hb_all <- all |> filter(!is.na(hemoglobin))
hb_neg <- neg |> filter(!is.na(hemoglobin))
hb_pos <- pos |> filter(!is.na(hemoglobin))

buccal_all     <- all |> filter(!is.na(buccal_pos))
buccal_neg     <- buccal_all |> filter(pcr_bin == 0L)
buccal_pos_grp <- buccal_all |> filter(pcr_bin == 1L)

n_total  <- nrow(all)
n_neg    <- nrow(neg)
n_pos    <- nrow(pos)
n_hb     <- nrow(hb_all)
n_buccal <- nrow(buccal_all)

# ── Statistical tests ─────────────────────────────────────────────────────────

p_age_cont    <- t.test(maternal_age ~ pcr_bin, data = all)$p.value              # ^a^
p_age_cat     <- chisq.test(table(all$pcr_bin, all$age_cat))$p.value             # ^b^
p_parity      <- wilcox.test(parity ~ pcr_bin, data = all, exact = FALSE)$p.value# ^c^
p_multipara   <- fisher.test(table(all$pcr_bin, all$multipara))$p.value          # ^d^
p_miscarriage <- fisher.test(table(multi$pcr_bin, multi$prior_miscarriage))$p.value # ^d^
p_stillbirth  <- fisher.test(table(multi$pcr_bin, multi$prior_stillbirth))$p.value  # ^d^
p_csection    <- fisher.test(table(multi$pcr_bin, multi$prior_c_section))$p.value   # ^d^
p_hypertension<- fisher.test(table(all$pcr_bin, all$hypertension))$p.value       # ^d^
p_gest_diab   <- fisher.test(table(all$pcr_bin, all$gestational_diabetes))$p.value  # ^d^
p_hemoglobin  <- t.test(hemoglobin ~ pcr_bin, data = hb_all)$p.value             # ^a^
p_anemia      <- fisher.test(table(hb_all$pcr_bin, hb_all$anemia))$p.value       # ^d^
p_sex         <- fisher.test(table(all$pcr_bin, all$infant_sex))$p.value         # ^d^
p_buccal      <- fisher.test(table(buccal_all$pcr_bin, buccal_all$buccal_pos))$p.value # ^d^

# ── Benjamini-Hochberg adjustment ─────────────────────────────────────────────

bh_raw <- c(
  age_cont    = p_age_cont,
  age_cat     = p_age_cat,
  parity      = p_parity,
  multipara   = p_multipara,
  miscarriage = p_miscarriage,
  stillbirth  = p_stillbirth,
  csection    = p_csection,
  hypert      = p_hypertension,
  gest_diab   = p_gest_diab,
  hemoglobin  = p_hemoglobin,
  anemia      = p_anemia,
  sex         = p_sex,
  buccal      = p_buccal
)

bh_adj <- p.adjust(bh_raw, method = "BH")

# ── Assemble rows ─────────────────────────────────────────────────────────────
# Format is indicated in each row label after a comma.
# Sub-category rows (indented) are prefixed with two spaces.

table1_df <- tribble(
  ~section, ~label, ~total, ~neg_col, ~pos_col, ~p_raw, ~sup, ~p_adj_key,

  # Maternal age
  "Maternal age", "Maternal age (yrs), mean \u00b1 SD",
    fmt_mean_sd(all$maternal_age), fmt_mean_sd(neg$maternal_age), fmt_mean_sd(pos$maternal_age),
    p_age_cont, SUP_A, "age_cont",

  "Maternal age", "  < 20 yrs, n (%)",
    fmt_n_pct(as.integer(all$age_cat == "< 20 yrs")),
    fmt_n_pct(as.integer(neg$age_cat == "< 20 yrs")),
    fmt_n_pct(as.integer(pos$age_cat == "< 20 yrs")),
    p_age_cat, SUP_B, "age_cat",

  "Maternal age", "  20\u201334 yrs, n (%)",
    fmt_n_pct(as.integer(all$age_cat == "20\u201334 yrs")),
    fmt_n_pct(as.integer(neg$age_cat == "20\u201334 yrs")),
    fmt_n_pct(as.integer(pos$age_cat == "20\u201334 yrs")),
    NA_real_, "", NA_character_,

  "Maternal age", "  \u2265 35 yrs, n (%)",
    fmt_n_pct(as.integer(all$age_cat == "\u2265 35 yrs")),
    fmt_n_pct(as.integer(neg$age_cat == "\u2265 35 yrs")),
    fmt_n_pct(as.integer(pos$age_cat == "\u2265 35 yrs")),
    NA_real_, "", NA_character_,

  # Reproductive history
  "Reproductive history", "Parity, median (IQR)",
    fmt_median_iqr(all$parity), fmt_median_iqr(neg$parity), fmt_median_iqr(pos$parity),
    p_parity, SUP_C, "parity",

  "Reproductive history", "Primiparas, n (%)",
    fmt_n_pct(as.integer(all$multipara == 0L)),
    fmt_n_pct(as.integer(neg$multipara == 0L)),
    fmt_n_pct(as.integer(pos$multipara == 0L)),
    p_multipara, SUP_D, "multipara",

  "Reproductive history", "Multiparas, n (%)",
    fmt_n_pct(all$multipara),
    fmt_n_pct(neg$multipara),
    fmt_n_pct(pos$multipara),
    NA_real_, "", NA_character_,

  "Reproductive history", "  Prior miscarriage (multiparas), n (%)",
    fmt_n_pct(as.integer(multi$prior_miscarriage     == 1L)),
    fmt_n_pct(as.integer(multi_neg$prior_miscarriage == 1L)),
    fmt_n_pct(as.integer(multi_pos$prior_miscarriage == 1L)),
    p_miscarriage, SUP_D, "miscarriage",

  "Reproductive history", "  Prior stillbirth (multiparas), n (%)",
    fmt_n_pct(as.integer(multi$prior_stillbirth     == 1L)),
    fmt_n_pct(as.integer(multi_neg$prior_stillbirth == 1L)),
    fmt_n_pct(as.integer(multi_pos$prior_stillbirth == 1L)),
    p_stillbirth, SUP_D, "stillbirth",

  "Reproductive history", "  Prior caesarean section (multiparas), n (%)",
    fmt_n_pct(as.integer(multi$prior_c_section     == 1L)),
    fmt_n_pct(as.integer(multi_neg$prior_c_section == 1L)),
    fmt_n_pct(as.integer(multi_pos$prior_c_section == 1L)),
    p_csection, SUP_D, "csection",

  # Clinical & laboratory
  "Maternal clinical & laboratory findings", "Hypertension, n (%)",
    fmt_n_pct(as.integer(all$hypertension == 1L)),
    fmt_n_pct(as.integer(neg$hypertension == 1L)),
    fmt_n_pct(as.integer(pos$hypertension == 1L)),
    p_hypertension, SUP_D, "hypert",

  "Maternal clinical & laboratory findings", "Gestational diabetes, n (%)",
    fmt_n_pct(as.integer(all$gestational_diabetes == 1L)),
    fmt_n_pct(as.integer(neg$gestational_diabetes == 1L)),
    fmt_n_pct(as.integer(pos$gestational_diabetes == 1L)),
    p_gest_diab, SUP_D, "gest_diab",

  "Maternal clinical & laboratory findings",
    paste0("Haemoglobin (g/dL), mean \u00b1 SD (n\u00a0=\u00a0", n_hb, ")"),
    fmt_mean_sd(hb_all$hemoglobin),
    fmt_mean_sd(hb_neg$hemoglobin),
    fmt_mean_sd(hb_pos$hemoglobin),
    p_hemoglobin, SUP_A, "hemoglobin",

  "Maternal clinical & laboratory findings",
    paste0("  Anaemia (Hb\u00a0<\u00a011.0\u00a0g/dL), n (%) (n\u00a0=\u00a0", n_hb, ")"),
    fmt_n_pct(hb_all$anemia),
    fmt_n_pct(hb_neg$anemia),
    fmt_n_pct(hb_pos$anemia),
    p_anemia, SUP_D, "anemia",

  # Infant sex
  "Infant sex", "Male, n (%)",
    fmt_n_pct(as.integer(all$infant_sex == "Male")),
    fmt_n_pct(as.integer(neg$infant_sex == "Male")),
    fmt_n_pct(as.integer(pos$infant_sex == "Male")),
    p_sex, SUP_D, "sex",

  "Infant sex", "Female, n (%)",
    fmt_n_pct(as.integer(all$infant_sex == "Female")),
    fmt_n_pct(as.integer(neg$infant_sex == "Female")),
    fmt_n_pct(as.integer(pos$infant_sex == "Female")),
    NA_real_, "", NA_character_,

  # Infant PCR
  "Infant PCR",
    paste0("Buccal swabs, n positive (%) (n\u00a0=\u00a0", n_buccal, ")"),
    fmt_n_pct(buccal_all$buccal_pos),
    fmt_n_pct(buccal_neg$buccal_pos),
    fmt_n_pct(buccal_pos_grp$buccal_pos),
    p_buccal, SUP_D, "buccal"

) |>
  left_join(
    tibble(p_adj_key = names(bh_adj), q_val = bh_adj),
    by = "p_adj_key"
  ) |>
  mutate(
    p_fmt  = map2_chr(p_raw, sup,  fmt_p),
    q_fmt  = map_chr(q_val,       fmt_q),
    p_bold = !is.na(p_raw) & p_raw < 0.05,
    q_bold = !is.na(q_val) & q_val < 0.05
  )

# ── Build gt table ────────────────────────────────────────────────────────────

table1_gt <- table1_df |>
  select(section, label, total, neg_col, pos_col, p_fmt, q_fmt, p_bold, q_bold) |>
  gt(groupname_col = "section") |>
  cols_hide(c("p_bold", "q_bold")) |>
  cols_label(
    label   = "Variable",
    total   = md(paste0("**Total**<br>(n\u00a0=\u00a0", n_total, ")")),
    neg_col = md(paste0("**PCR negative**<br>(n\u00a0=\u00a0", n_neg, ")")),
    pos_col = md(paste0("**PCR positive**<br>(n\u00a0=\u00a0", n_pos, ")")),
    p_fmt   = md("***p*-value**"),
    q_fmt   = md("***q*-value**")
  ) |>
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) |>
  tab_style(
    style     = cell_text(color = "darkred", weight = "bold"),
    locations = cells_body(columns = p_fmt, rows = p_bold)
  ) |>
  tab_style(
    style     = cell_text(color = "darkred", weight = "bold"),
    locations = cells_body(columns = q_fmt, rows = q_bold)
  ) |>
  # Indent rows that start with two spaces
  tab_style(
    style     = cell_text(indent = px(16)),
    locations = cells_body(
      columns = label,
      rows    = grepl("^  ", label)
    )
  ) |>
  tab_footnote(
    footnote  = paste0(SUP_A, " Welch's two-sample t-test."),
    locations = cells_column_labels(columns = p_fmt)
  ) |>
  tab_footnote(
    footnote  = paste0(SUP_B, " Chi-squared test."),
    locations = cells_column_labels(columns = p_fmt)
  ) |>
  tab_footnote(
    footnote  = paste0(SUP_C, " Wilcoxon rank-sum test."),
    locations = cells_column_labels(columns = p_fmt)
  ) |>
  tab_footnote(
    footnote  = paste0(SUP_D, " Fisher's exact test."),
    locations = cells_column_labels(columns = p_fmt)
  ) |>
  tab_footnote(
    footnote  = paste0(
      "Benjamini-Hochberg (BH) adjusted p-values (q-values). ",
      "The BH procedure controls the expected false discovery rate (FDR) ",
      "across all hypothesis tests in this table. ",
      "q < 0.05 indicates the expected proportion of false discoveries ",
      "among all rejected hypotheses does not exceed 5%."
    ),
    locations = cells_column_labels(columns = q_fmt)
  ) |>
  tab_options(
    table.font.size           = 11,
    row_group.font.weight     = "bold",
    column_labels.font.weight = "bold"
  )

# ── Save outputs ───────────────────────────────────────────────────────────────

gtsave(table1_gt, filename = file.path(tabfolder, "Table1.html"))

table1_df |>
  select(section, label, total, neg_col, pos_col, p_fmt, q_fmt) |>
  write_csv(file.path(tabfolder, "Table1.csv"))

saveRDS(table1_gt, file.path(tabfolder, "Table1.rds"))

message("Table 1 saved to: ", tabfolder)

#### END OF SCRIPT ####
