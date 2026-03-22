#### About this script ####
## Title: Load and pre-process placental leishmaniasis and perinatal outcomes data
##
## Author: Liliana Fernandez-Urrutia, Javier Mancilla-Galindo
## ORCiD (LFU): https://orcid.org/0009-0001-9252-2636
## ORCiD (JMG): https://orcid.org/0000-0002-0718-467X
##
## Purpose: Loads the raw Excel dataset (placental leishmaniasis study,
##          Cunduacán and neighbouring municipalities, Tabasco, Mexico 2017–2019)
##          and the INEGI 2020 population census data for Tabasco.
##          Renames variables to grammatically correct English, creates derived
##          analytic variables, and defines shared directory paths used across
##          all scripts in this project.
##
## Note: This script is sourced as the first chunk of the main .qmd document.
##       All packages and output directories are managed here; individual
##       scripts in R/scripts/ assume this has already been sourced and do not
##       reload packages or recreate directories themselves.
##       Refer to the README for instructions on how to use this repository.

#### START ####

# ── Packages ──────────────────────────────────────────────────────────────────
# Loaded once here; all sourced scripts rely on this having been run first.

if (!require("pacman", quietly = TRUE)) install.packages("pacman")

pacman::p_load(
  here,
  tidyverse,
  readxl,
  janitor,
  gt,
  glue,
  sandwich,
  lmtest,
  boot,
  ggbeeswarm,
  ggdist,
  patchwork,
  htmltools,
  report,
  # --- Geographic analysis (added for Leish_Placenta_Geography.qmd) ---
  sf,             # Spatial data handling (read/transform/crop shapefiles)
  stringdist,     # Jaro-Winkler fuzzy matching in geocodificar_leishmania.R
  ggrepel,        # Non-overlapping locality labels on maps
  scales,         # label_comma() for map size legends
  ggnewscale,     # Multiple fill scales in the same ggplot (figure1.R)
  cowplot,        # Composite figure assembly (figure1.R)
  rnaturalearth,  # Mexico states polygons for Panel A (figure1.R)
  rnaturalearthdata  # Data dependency for rnaturalearth
)
# ── Directory paths ────────────────────────────────────────────────────────────

inputfolder   <- here("data", "raw")
psfolder      <- here("data", "processed")
tempfolder    <- here("data", "temp")
figfolder     <- here("results", "output_figures")
tabfolder     <- here("results", "output_tables")
imgfolder     <- here("docs", "manuscript", "images")
sessionfolder <- here("R", "sessions")

walk(
  c(psfolder, tempfolder, figfolder, tabfolder, imgfolder, sessionfolder),
  ~ dir.create(.x, showWarnings = FALSE, recursive = TRUE)
)

# Aliases for compatibility with legacy script conventions
output_figures <- figfolder
output_tables  <- tabfolder

# ── Load and clean data ────────────────────────────────────────────────────────

data_leishmania <- read_excel(
  file.path(inputfolder, "Jun25.xlsx"),
  na = c("", "NA", ".", "Nd")
) |>
  clean_names() |>

  # ── Rename to grammatically correct English ────────────────────────────────
  # Original name (post clean_names())  →  New name
  rename(
    prior_miscarriage    = misscarriage,        # typo corrected
    prior_stillbirth     = still_born,
    prior_c_section      = cesareas,
    hypertension         = hipertension,        # typo corrected
    hemoglobin           = hemoglobine,         # typo corrected
    gestational_age      = gestacional_age,     # typo corrected
    gestational_diabetes = gestacional_diabetes,# typo corrected
    crown_heel_length    = height,              # clarifies neonatal measurement
    blood_type           = grupo_1o_2a_3b_4ab_21,
    erythrocytes         = erithrocites,        # typo corrected
    smoking              = tabaquismo,
    alcohol_use          = alcoholismo,
    drug_use             = toxicomanias,
    leishmania_lesions   = leishmaniasis_lesions
  ) |>

  # ── Derived analytic variables ─────────────────────────────────────────────
  mutate(

    # PCR group (binary integer and labelled factor)
    pcr_bin = as.integer(pcr_placenta),
    pcr_grp = factor(
      pcr_bin,
      levels = c(0L, 1L),
      labels = c("PCR negative", "PCR positive")
    ),

    # Infant sex from numeric coding (1 = Male, 2 = Female)
    infant_sex = factor(
      male_1_female_2,
      levels = c(1L, 2L),
      labels = c("Male", "Female")
    ),

    # Maternal age categories
    age_cat = cut(
      maternal_age,
      breaks = c(-Inf, 19, 34, Inf),
      labels = c("< 20 yrs", "20\u201334 yrs", "\u2265 35 yrs"),
      right  = TRUE
    ),

    # Multiparity indicator (parity > 1 deliveries)
    multipara = as.integer(parity > 1),

    # Low 5-minute Apgar score
    apgar5_low = as.integer(!is.na(apgar_5_min) & apgar_5_min < 7),

    # Birthweight percentile on [0, 1] for fractional logit model
    weight_percentile_frac = weight_percentile / 100,

    # Infant buccal swab PCR result (harmonise heterogeneous codings)
    buccal_pos = case_when(
      pcr_newborn_oral_mucose %in%
        c(1, "1", "positive", "Positive", "POS", "pos", "yes", "Yes") ~ 1L,
      pcr_newborn_oral_mucose %in%
        c(0, "0", "negative", "Negative", "NEG", "neg", "no", "No") ~ 0L,
      TRUE ~ NA_integer_
    )

    # Note: `anemia` is present in the raw dataset and needs no derivation.
    # Obesity is absent from the dataset and is therefore not included.
  )

# ── INEGI 2020 Census (ITER) – Tabasco (state code 27) ────────────────────────

data_inegi <- read.csv(
  file.path(inputfolder, "ITER2020 - 27 Tabasco.csv"),
  quote = ""
)

# ── Sanity check ──────────────────────────────────────────────────────────────

message(sprintf(
  "data_leishmania: %d rows \u00d7 %d columns | PCR positive: %d | PCR negative: %d",
  nrow(data_leishmania),
  ncol(data_leishmania),
  sum(data_leishmania$pcr_bin == 1L, na.rm = TRUE),
  sum(data_leishmania$pcr_bin == 0L, na.rm = TRUE)
))

#### END OF SCRIPT ####
