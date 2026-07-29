#### About this script ####
## Title: Table 2 – Comparison of perinatal outcomes by Leishmania PCR group
##
## Author: Liliana Fernandez-Urrutia, Javier Mancilla-Galindo
## ORCiD (LFU): https://orcid.org/0009-0001-9252-2636
## ORCiD (JMG): https://orcid.org/0000-0002-0718-467X
##
## Purpose: Builds Table 2 comparing perinatal outcomes between PCR-negative
##          and PCR-positive placental leishmaniasis groups.
##          The summary format (median (IQR) or n (%)) is indicated directly in
##          each row label rather than in the column header.
##          Statistical tests:
##            ^a^ Wilcoxon rank-sum test   (all continuous outcomes; small and
##                                          unequal group sizes preclude reliance
##                                          on normality assumptions)
##            ^b^ Fisher's exact test      (all binary/categorical outcomes)
##          Raw p-values are supplemented by Benjamini-Hochberg (BH) adjusted
##          p-values (column "adj. p-value") computed across the perinatal-
##          outcome hypothesis tests in this table to control the false
##          discovery rate (FDR).
##          Note: the previous "Any adverse perinatal outcome (MC + SB + SGA)"
##          row has been removed from this descriptive table; that composite
##          outcome is reported instead in the regression analysis section
##          (modified Poisson PR with robust SE) of Leish_Placenta_Analysis.qmd.
##          Exports HTML (for manuscript .qmd), CSV, and RDS to output_tables/.
##
## Note: Sourced into Leish_Placenta_Analysis.qmd after load_data.R.
##       Relies on packages and directories already loaded by load_data.R.

#### START ####

# ── Helper functions ───────────────────────────────────────────────────────────

fmt_median_iqr <- function(x) {
  q <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
  sprintf("%.1f (%.1f\u2013%.1f)", q[2], q[1], q[3])
}

fmt_n_pct <- function(x) {
  n <- sum(x == 1L, na.rm = TRUE)
  N <- sum(!is.na(x))
  sprintf("%d (%.1f)", n, 100 * n / N)
}

fmt_n_pct_with_denom <- function(x) {
  n <- sum(x == 1L, na.rm = TRUE)
  N <- sum(!is.na(x))
  sprintf("%d/%d (%.1f)", n, N, 100 * n / N)
}

fmt_p <- function(p, label = "") {
  if (is.na(p)) return("---")
  p_str <- if (p < 0.001) "<0.001" else sprintf("%.2f", p)
  if (nchar(label) > 0) paste0(p_str, label) else p_str
}

fmt_padj <- function(padj) {
  if (is.na(padj)) return("")
  if (padj < 0.001) "<0.001" else sprintf("%.2f", padj)
}

# ── Superscript unicode constants ──────────────────────────────────────────────
SUP_A <- "\u1d43"   # Wilcoxon rank-sum
SUP_B <- "\u1d47"   # Fisher's exact

# ── Working subsets ───────────────────────────────────────────────────────────

all <- data_leishmania
neg <- data_leishmania |> filter(pcr_bin == 0L)
pos <- data_leishmania |> filter(pcr_bin == 1L)

apgar_data <- all |> filter(!is.na(apgar_5_min))

n_total <- nrow(all)
n_neg   <- nrow(neg)
n_pos   <- nrow(pos)

# ── Statistical tests ─────────────────────────────────────────────────────────

p_ga    <- wilcox.test(gestational_age   ~ pcr_bin, data = all,        exact = FALSE)$p.value # ^a^
p_bw    <- wilcox.test(newborn_weight     ~ pcr_bin, data = all,        exact = FALSE)$p.value # ^a^
p_hl    <- wilcox.test(crown_heel_length  ~ pcr_bin, data = all,        exact = FALSE)$p.value # ^a^
p_wtp   <- wilcox.test(weight_percentile  ~ pcr_bin, data = all,        exact = FALSE)$p.value # ^a^
p_apgar <- wilcox.test(apgar_5_min        ~ pcr_bin, data = apgar_data, exact = FALSE)$p.value # ^a^
p_sga   <- fisher.test(table(all$pcr_bin, all$sga))$p.value                                   # ^b^

# Apgar < 7: all zeros in both groups -> test not applicable
p_apgar_low <- NA_real_

# ── Benjamini-Hochberg adjustment ─────────────────────────────────────────────
# Family: all perinatal-outcome hypothesis tests reported in this table.

bh_raw <- c(
  gest_age    = p_ga,
  birthweight = p_bw,
  crown_heel  = p_hl,
  weight_pct  = p_wtp,
  apgar       = p_apgar,
  sga         = p_sga
)

bh_adj <- p.adjust(bh_raw, method = "BH")

# ── Assemble rows ─────────────────────────────────────────────────────────────
# Format is indicated in each row label after a comma.
# Sub-category rows (indented) are prefixed with two spaces.

table2_df <- tribble(
  ~section, ~label, ~total, ~neg_col, ~pos_col, ~p_raw, ~sup, ~p_adj_key,

  # Continuous perinatal outcomes
  "Perinatal outcomes", "Gestational age (wks), median (IQR)",
    fmt_median_iqr(all$gestational_age),
    fmt_median_iqr(neg$gestational_age),
    fmt_median_iqr(pos$gestational_age),
    p_ga, SUP_A, "gest_age",

  "Perinatal outcomes", "Birthweight (g), median (IQR)",
    fmt_median_iqr(all$newborn_weight),
    fmt_median_iqr(neg$newborn_weight),
    fmt_median_iqr(pos$newborn_weight),
    p_bw, SUP_A, "birthweight",

  "Perinatal outcomes", "Crown-heel length (cm), median (IQR)",
    fmt_median_iqr(all$crown_heel_length),
    fmt_median_iqr(neg$crown_heel_length),
    fmt_median_iqr(pos$crown_heel_length),
    p_hl, SUP_A, "crown_heel",

  # Birthweight classification
  "Birthweight classification", "Weight percentile, median (IQR)",
    fmt_median_iqr(all$weight_percentile),
    fmt_median_iqr(neg$weight_percentile),
    fmt_median_iqr(pos$weight_percentile),
    p_wtp, SUP_A, "weight_pct",

  "Birthweight classification", "  Small-for-gestational age (< 10th percentile), n/N (%)",
    fmt_n_pct_with_denom(all$sga),
    fmt_n_pct_with_denom(neg$sga),
    fmt_n_pct_with_denom(pos$sga),
    p_sga, SUP_B, "sga",

  # Apgar score
  "Apgar score", "5-min. Apgar score, median (IQR)",
    fmt_median_iqr(all$apgar_5_min),
    fmt_median_iqr(neg$apgar_5_min),
    fmt_median_iqr(pos$apgar_5_min),
    p_apgar, SUP_A, "apgar",

  "Apgar score", "  5-min. Apgar score < 7, n (%)",
    fmt_n_pct(all$apgar5_low),
    fmt_n_pct(neg$apgar5_low),
    fmt_n_pct(pos$apgar5_low),
    p_apgar_low, "", NA_character_   # all zeros; test not applicable

) |>
  left_join(
    tibble(p_adj_key = names(bh_adj), p_adj_val = bh_adj),
    by = "p_adj_key"
  ) |>
  mutate(
    p_fmt      = map2_chr(p_raw, sup, fmt_p),
    p_adj_fmt  = map_chr(p_adj_val,   fmt_padj),
    p_bold     = !is.na(p_raw)     & p_raw     < 0.05,
    p_adj_bold = !is.na(p_adj_val) & p_adj_val < 0.05
  )

# ── Build gt table ────────────────────────────────────────────────────────────

table2_gt <- table2_df |>
  select(section, label, total, neg_col, pos_col, p_fmt, p_adj_fmt, p_bold, p_adj_bold) |>
  gt(groupname_col = "section") |>
  cols_hide(c("p_bold", "p_adj_bold")) |>
  cols_label(
    label     = "Variable",
    total     = md(paste0("**Total**<br>(n\u00a0=\u00a0", n_total, ")")),
    neg_col   = md(paste0("**PCR negative**<br>(n\u00a0=\u00a0", n_neg, ")")),
    pos_col   = md(paste0("**PCR positive**<br>(n\u00a0=\u00a0", n_pos, ")")),
    p_fmt     = md("***p*-value**"),
    p_adj_fmt = md("**adj. *p*-value**")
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
    locations = cells_body(columns = p_adj_fmt, rows = p_adj_bold)
  ) |>
  tab_style(
    style     = cell_text(indent = px(16)),
    locations = cells_body(
      columns = label,
      rows    = grepl("^  ", label)
    )
  ) |>
  tab_footnote(
    footnote  = paste0(SUP_A, " Wilcoxon rank-sum test."),
    locations = cells_column_labels(columns = p_fmt)
  ) |>
  tab_footnote(
    footnote  = paste0(SUP_B, " Fisher's exact test."),
    locations = cells_column_labels(columns = p_fmt)
  ) |>
  tab_footnote(
    footnote  = paste0(
      "Adj. p-value: p-value adjusted using the Benjamini-Hochberg (BH) ",
      "procedure to control the false discovery rate (FDR) across the ",
      "perinatal-outcome hypothesis tests in this table. An adj. p-value ",
      "< 0.05 indicates that the expected proportion of false discoveries ",
      "among all rejected hypotheses does not exceed 5%."
    ),
    locations = cells_column_labels(columns = p_adj_fmt)
  ) |>
  tab_source_note(
    source_note = "--- test not applicable (no events observed in either group)."
  ) |>
  tab_options(
    table.font.size           = 11,
    row_group.font.weight     = "bold",
    column_labels.font.weight = "bold"
  )

# ── Save outputs ───────────────────────────────────────────────────────────────

gtsave(table2_gt, filename = file.path(tabfolder, "Table2.html"))

table2_df |>
  select(section, label, total, neg_col, pos_col, p_fmt, p_adj_fmt) |>
  write_csv(file.path(tabfolder, "Table2.csv"))

saveRDS(table2_gt, file.path(tabfolder, "Table2.rds"))

message("Table 2 saved to: ", tabfolder)

#### END OF SCRIPT ####
