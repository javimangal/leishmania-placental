###############################################################################
# geo_setup.R
# ─────────────────────────────────────────────────────────────────────────────
# Geographic infrastructure for the placental leishmaniasis study.
#
# NOTE ON STUDY REGION
# ─────────────────────────────────────────────────────────────────────────────
# Sampling was conducted in THREE municipalities in Tabasco:
#   Cunduacán       (CVE_MUN 006)  — primary study site
#   Cárdenas        (CVE_MUN 002)  — adjacent municipality with participants
#   Jalpa de Méndez (CVE_MUN 010)  — adjacent municipality with participants
#
# geocodificar_leishmania.R assigns mun_default="006" to all records because
# data_leishmania has no municipality column. Consequently pcr_geo$geo_cve_mun
# equals "006" for every record. This script corrects this via a spatial join
# after coordinates are assigned, and falls back to the known protocol
# municipalities if the join still returns only "006".
#
# Prerequisites:
#   Packages : tidyverse, sf (loaded via load_data.R)
#   Objects  : data_leishmania, cat_inegi  (from geocodificar_leishmania.R)
#   Files    : 2020_1_27_MUN.shp  in  data/raw/
#   Variables: inputfolder, output_tables  (from load_data.R)
#
# Objects produced (see summary at bottom for full list):
#   cve_col_shp, study_mun_codes, shp_study_mun  ← new vs. previous version
###############################################################################

cat("═══════════════════════════════════════════════════════════════\n")
cat("  Geographic setup — Cunduacán + Cárdenas + Jalpa, Tabasco\n")
cat("═══════════════════════════════════════════════════════════════\n\n")


# ═══════════════════════════════════════════════════════════════════════════
# 1. COORDINATE PARSER  (DMS → decimal degrees)
# ═══════════════════════════════════════════════════════════════════════════

parsear_coord <- function(columna_texto) {
  texto_limpio <- stringr::str_replace_all(columna_texto, "[\\s\\u00A0]+", " ")
  regex        <- "(\\d+)°(\\d+)'([\\d.]+)\"\\s*([NSEWO])"
  match        <- stringr::str_match(texto_limpio, regex)
  grados       <- as.numeric(match[, 2])
  minutos      <- as.numeric(match[, 3])
  segundos     <- as.numeric(match[, 4])
  dir          <- match[, 5]
  decimal      <- grados + (minutos / 60) + (segundos / 3600)
  ifelse(dir %in% c("W", "S", "O"), -decimal, decimal)
}


# ═══════════════════════════════════════════════════════════════════════════
# 2. CUNDUACÁN LOCALITY CATALOGUE WITH COORDINATES
# ═══════════════════════════════════════════════════════════════════════════

loc_cunduacan <- cat_inegi %>%
  dplyr::filter(CVE_MUN == "006") %>%
  dplyr::mutate(
    lon       = parsear_coord(LONGITUD),
    lat       = parsear_coord(LATITUD),
    P_15A49_F = suppressWarnings(as.numeric(P_15A49_F)),
    POBTOT    = suppressWarnings(as.numeric(POBTOT))
  )

n_localidades_inegi <- nrow(loc_cunduacan)
cat(sprintf("  Cunduacán localities in INEGI catalogue: %d\n\n",
            n_localidades_inegi))


# ═══════════════════════════════════════════════════════════════════════════
# 3. MUNICIPAL SHAPEFILE (INEGI 2020)
# ═══════════════════════════════════════════════════════════════════════════

shp_municipios <- sf::st_read(
  file.path(inputfolder, "2020_1_27_MUN.shp"),
  quiet = TRUE
)

if (is.na(sf::st_crs(shp_municipios)$epsg) ||
    sf::st_crs(shp_municipios)$epsg != 4326) {
  message("  Reprojecting to WGS84...")
  shp_municipios <- sf::st_transform(shp_municipios, 4326)
}

# Detect the CVE_MUN column
cve_col_shp <- intersect(c("CVE_MUN"), names(shp_municipios))
mun_cols    <- names(shp_municipios)[
  stringr::str_detect(names(shp_municipios),
                      regex("CVE_MUN|CVEGEO|CVE_ENT", ignore_case = TRUE))
]
cat(sprintf("  SHP: key columns detected = %s\n", paste(mun_cols, collapse = ", ")))

# Identify Cunduacán polygon
cund_found <- FALSE
for (col in mun_cols) {
  vals <- as.character(shp_municipios[[col]])
  mask <- stringr::str_detect(vals, "006$") | vals == "006" | vals == "27006"
  if (any(mask)) {
    shp_cunduacan <- shp_municipios[mask, ]
    shp_vecinos   <- shp_municipios[!mask, ]
    cund_found    <- TRUE
    cat(sprintf("  Cunduacán found via column '%s'\n", col))
    break
  }
}
if (!cund_found) {
  warning("Cunduacán not found in SHP. Using full shapefile.")
  shp_cunduacan <- NULL
  shp_vecinos   <- shp_municipios
}


# ═══════════════════════════════════════════════════════════════════════════
# 4. DATA_LEISHMANIA: CUNDUACÁN SUBSET
# ═══════════════════════════════════════════════════════════════════════════

leish_cund <- data_leishmania %>%
  dplyr::filter(geo_cve_mun == "006", !is.na(geo_cve_loc))

cat(sprintf("\n  Leishmania records geocoded to Cunduacán: %d\n", nrow(leish_cund)))


# ═══════════════════════════════════════════════════════════════════════════
# 5. BOUNDING BOX AND SHARED MAP THEME
# ═══════════════════════════════════════════════════════════════════════════

if (!is.null(shp_cunduacan) && nrow(shp_cunduacan) > 0) {
  bbox <- sf::st_bbox(shp_cunduacan)
} else {
  lon_vals <- loc_cunduacan$lon[is.finite(loc_cunduacan$lon)]
  lat_vals <- loc_cunduacan$lat[is.finite(loc_cunduacan$lat)]
  bbox     <- c(xmin = min(lon_vals), ymin = min(lat_vals),
                xmax = max(lon_vals), ymax = max(lat_vals))
}
margen_lon <- (bbox["xmax"] - bbox["xmin"]) * 0.05
margen_lat <- (bbox["ymax"] - bbox["ymin"]) * 0.05

tema_mapa <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold", size = 12),
    plot.subtitle    = ggplot2::element_text(color = "grey40", size = 9,
                                             lineheight = 1.2),
    plot.caption     = ggplot2::element_text(color = "grey50", size = 7,
                                             lineheight = 1.2),
    legend.position  = "right",
    legend.title     = ggplot2::element_text(size = 8, face = "bold"),
    legend.text      = ggplot2::element_text(size = 7),
    panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.2),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text        = ggplot2::element_text(size = 7, color = "grey50")
  )


# ═══════════════════════════════════════════════════════════════════════════
# 6. REGIONAL PCR DATA
# ═══════════════════════════════════════════════════════════════════════════

cat("\n── Preparing regional PCR data ────────────────────────────────\n\n")

leish_todos <- data_leishmania %>%
  dplyr::filter(!is.na(geo_cve_mun), !is.na(geo_cve_loc), !is.na(pcr_bin))

pcr_regional <- leish_todos %>%
  dplyr::group_by(geo_cve_mun, geo_cve_loc) %>%
  dplyr::summarise(
    n_muestras = dplyr::n(),
    n_pcr_pos  = sum(pcr_bin == 1, na.rm = TRUE),
    .groups    = "drop"
  )

loc_coords_regional <- cat_inegi %>%
  dplyr::mutate(
    lon       = parsear_coord(LONGITUD),
    lat       = parsear_coord(LATITUD),
    POBTOT    = suppressWarnings(as.numeric(POBTOT)),
    P_15A49_F = suppressWarnings(as.numeric(P_15A49_F))
  ) %>%
  dplyr::filter(is.finite(lon), is.finite(lat)) %>%
  dplyr::select(CVE_MUN, CVE_LOC, NOM_LOC, NOM_MUN, POBTOT, P_15A49_F, lon, lat)

pcr_geo <- pcr_regional %>%
  dplyr::left_join(loc_coords_regional,
                   by = c("geo_cve_mun" = "CVE_MUN",
                           "geo_cve_loc" = "CVE_LOC")) %>%
  dplyr::filter(is.finite(lon), is.finite(lat),
                !is.na(P_15A49_F), P_15A49_F > 0) %>%
  dplyr::mutate(
    es_cunduacan  = geo_cve_mun == "006",
    pcr_status    = ifelse(n_pcr_pos > 0, "PCR+",      "PCR\u2212"),
    pcr_status_en = ifelse(n_pcr_pos > 0, "PCR+",      "PCR\u2212")
  )

pcr_sf_reg <- sf::st_as_sf(pcr_geo, coords = c("lon", "lat"), crs = 4326)
sf_reg_neg <- pcr_sf_reg %>% dplyr::filter(n_pcr_pos == 0)
sf_reg_pos <- pcr_sf_reg %>% dplyr::filter(n_pcr_pos > 0)

cat("  Cases by municipality (geocoded):\n")
pcr_geo %>%
  dplyr::group_by(geo_cve_mun, NOM_MUN) %>%
  dplyr::summarise(localities = dplyr::n(),
                   samples    = sum(n_muestras),
                   pcr_pos    = sum(n_pcr_pos),
                   .groups    = "drop") %>%
  print()

total_pos_reg   <- sum(pcr_geo$n_pcr_pos)
total_muest_reg <- sum(pcr_geo$n_muestras)
n_loc_pos_reg   <- nrow(sf_reg_pos)
n_mun_reg       <- dplyr::n_distinct(pcr_geo$geo_cve_mun)

# ── Merged label data for all sampled localities ──────────────────────────
# Three label variants are pre-computed so downstream figures can choose
# without further string manipulation:
#
#   label_full     → "NOM_LOC\n(n_pos/n_total)"   (locality name + fraction)
#   label_fraction → "n_pos/n_total"              (fraction only — privacy)
#   label_locality → "NOM_LOC"                    (locality name only)
#
# `label` is kept as an alias of label_full for backward compatibility.
etiq_todos <- dplyr::bind_rows(
  sf_reg_pos %>%
    dplyr::mutate(
      x              = sf::st_coordinates(geometry)[, 1],
      y              = sf::st_coordinates(geometry)[, 2],
      label_full     = paste0(NOM_LOC, "\n(", n_pcr_pos, "/", n_muestras, ")"),
      label_fraction = paste0(n_pcr_pos, "/", n_muestras),
      label_locality = NOM_LOC,
      status         = "PCR+"
    ) %>%
    sf::st_drop_geometry(),
  sf_reg_neg %>%
    dplyr::mutate(
      x              = sf::st_coordinates(geometry)[, 1],
      y              = sf::st_coordinates(geometry)[, 2],
      label_full     = paste0(NOM_LOC, "\n(0/", n_muestras, ")"),
      label_fraction = paste0("0/", n_muestras),
      label_locality = NOM_LOC,
      status         = "PCR\u2212"
    ) %>%
    sf::st_drop_geometry()
) %>%
  dplyr::mutate(label = label_full)   # backward-compatible default

# ═══════════════════════════════════════════════════════════════════════════
# 7. REGIONAL BOUNDING BOX AND ZOOM
# ═══════════════════════════════════════════════════════════════════════════

bbox_reg       <- sf::st_bbox(pcr_sf_reg)
margen_reg_lon <- (bbox_reg["xmax"] - bbox_reg["xmin"]) * 0.10
margen_reg_lat <- (bbox_reg["ymax"] - bbox_reg["ymin"]) * 0.10

cund_centroid <- sf::st_coordinates(
  suppressWarnings(sf::st_centroid(shp_cunduacan))
)

zoom_regional <- ggplot2::coord_sf(
  xlim = c(bbox_reg["xmin"] - margen_reg_lon,
           bbox_reg["xmax"] + margen_reg_lon),
  ylim = c(bbox_reg["ymin"] - margen_reg_lat,
           bbox_reg["ymax"] + margen_reg_lat),
  default_crs = sf::st_crs(4326),
  expand      = FALSE
)


# ═══════════════════════════════════════════════════════════════════════════
# 8. STUDY MUNICIPALITY CODES AND POLYGONS
#
# geocodificar_leishmania.R assigns mun_default="006" to ALL records because
# data_leishmania has no municipality column. As a result, pcr_sf_reg points
# all have coordinates from Cunduacán's INEGI catalogue, and a spatial join
# will also return only "006".
#
# Therefore we use a spatial join first, then fall back to the known protocol
# municipalities (006, 002, 010) when the join cannot resolve beyond "006".
# ═══════════════════════════════════════════════════════════════════════════

cat("\n── Determining study municipalities ────────────────────────────\n\n")

if (length(cve_col_shp) > 0) {
  sf::sf_use_s2(FALSE)
  pcr_mun_sj <- sf::st_join(
    pcr_sf_reg["geometry"],
    shp_municipios[, c(cve_col_shp, "geometry"), drop = FALSE],
    join = sf::st_within,
    left = TRUE
  )
  sf::sf_use_s2(TRUE)
  sj_codes <- unique(na.omit(as.character(pcr_mun_sj[[cve_col_shp]])))
} else {
  sj_codes <- character(0)
}

# Fall back to known protocol municipalities when spatial join returns ≤ 1 code
if (length(sj_codes) > 1) {
  study_mun_codes <- sj_codes
  cat(sprintf("  study_mun_codes (spatial join): %s\n",
              paste(study_mun_codes, collapse = ", ")))
} else {
  study_mun_codes <- c("006", "002", "010")
  cat(paste0(
    "  study_mun_codes: spatial join returned only '",
    paste(sj_codes, collapse = ", "),
    "' (all geocoded to Cunduacán default).\n",
    "  Using known protocol municipalities: 006, 002, 010\n"
  ))
}

# Subset SHP to study municipalities
if (length(cve_col_shp) > 0) {
  shp_study_mun <- shp_municipios |>
    dplyr::filter(.data[[cve_col_shp]] %in% study_mun_codes)
} else {
  shp_study_mun <- shp_municipios
}

cat(sprintf("  shp_study_mun: %d polygon(s)\n", nrow(shp_study_mun)))


# ═══════════════════════════════════════════════════════════════════════════
# 9. SUMMARY OUTPUT
# ═══════════════════════════════════════════════════════════════════════════

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  OBJECTS AVAILABLE:\n")
cat("───────────────────────────────────────────────────────────────\n")
cat("  parsear_coord()     → DMS to decimal converter\n")
cat("  loc_cunduacan       → INEGI catalogue + coordinates (Cunduacán)\n")
cat("  shp_municipios      → sf: all Tabasco municipalities\n")
cat("  shp_cunduacan       → sf: Cunduacán polygon\n")
cat("  shp_vecinos         → sf: remaining municipalities\n")
cat("  cve_col_shp         → CVE_MUN column name in shp_municipios\n")
cat("  study_mun_codes     → character vector of study municipality codes\n")
cat("  shp_study_mun       → sf: study municipality polygons\n")
cat("  leish_cund          → data_leishmania filtered to Cunduacán\n")
cat("  bbox, margen_lon/lat → Cunduacán bounding box + margins\n")
cat("  tema_mapa           → shared ggplot theme\n")
cat("  pcr_geo, pcr_sf_reg → regional PCR data with coordinates\n")
cat("  sf_reg_neg/pos      → subsets by PCR result\n")
cat("  etiq_todos          → labels (label_full / label_fraction / label_locality)\n")
cat("  bbox_reg, zoom_regional → regional spatial extent\n")
cat("  cund_centroid       → Cunduacán centroid coordinates\n")
cat(sprintf(
  "  total_pos_reg=%d  total_muest_reg=%d  n_loc_pos=%d\n",
  total_pos_reg, total_muest_reg, n_loc_pos_reg
))
cat("═══════════════════════════════════════════════════════════════\n")
