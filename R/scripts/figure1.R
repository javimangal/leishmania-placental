###############################################################################
# figure1.R
# ─────────────────────────────────────────────────────────────────────────────
# Generates Figure 1 of the manuscript.
#
# LAYOUT
# ─────────────────────────────────────────────────────────────────────────────
#   Row 1 (≈ 28 % height)  — Panel A: three equal location maps
#     A1  Mexico, Tabasco highlighted
#     A2  Tabasco, three study municipalities highlighted
#     A3  Study municipalities with sampled localities (PCR+ / PCR−)
#   Row 2 (≈ 72 % height)  — Panel B: land use + roads + PCR+ (Mapa 11 equivalent)
#
# VISUAL NOTES
# ─────────────────────────────────────────────────────────────────────────────
# • Panel A sub-panels have no box border (clean look).
# • Sub-panel labels (A1/A2/A3) are inside each panel as plot.title.
# • All three sub-panels are forced to equal width via cowplot nrow=1 / equal
#   rel_widths.
# • Panel B uses escala_size_mujeres_solo_casos (limits 1–2000, max_size 5)
#   matching the original Mapa 11, which shows sampled localities only.
# • Cunduacán border is highlighted in Panel B (grey20, linewidth 0.7) as in
#   the original Mapa 11; Cárdenas and Jalpa de Méndez are labelled in italic.
# • Road layer (INEGI RNC 2020): Carreteras and Caminos filtered to
#   Escala_Vis ≤ 3, Estatus "Habilitado", Condicion "En operación".
#   Purpose is to show road accessibility of sampled localities.
#
# Prerequisites:
#   Packages : sf, tidyverse, ggrepel, ggnewscale, cowplot,
#              rnaturalearth, rnaturalearthdata  (loaded via load_data.R)
#   Objects  : from geo_setup.R — study_mun_codes, shp_study_mun, cve_col_shp,
#              pcr_sf_reg, sf_reg_neg, sf_reg_pos, etiq_reg,
#              zoom_regional, bbox_reg, margen_reg_lon/lat,
#              cund_centroid, shp_municipios, shp_cunduacan
#   Files    : usv250s7gw.shp, catp50s3gw.shp, red_vial.shp  in  data/raw/
#   Variables: inputfolder, output_figures, imgfolder  (from load_data.R)
###############################################################################

cat("═══════════════════════════════════════════════════════════════\n")
cat("  Figure 1 — Location maps + Land use + Roads + PCR+ leishmaniasis\n")
cat("═══════════════════════════════════════════════════════════════\n\n")


# ═══════════════════════════════════════════════════════════════════════════
# 0. EXTRA PACKAGES
# ═══════════════════════════════════════════════════════════════════════════

for (pkg in c("cowplot", "ggnewscale", "rnaturalearth", "rnaturalearthdata")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, repos = "https://cloud.r-project.org")
}
library(cowplot)
library(ggnewscale)
library(rnaturalearth)
library(rnaturalearthdata)

sf::sf_use_s2(FALSE)


# ═══════════════════════════════════════════════════════════════════════════
# 1. PANEL A SPATIAL DATA
# ═══════════════════════════════════════════════════════════════════════════

cat("── Building Panel A ────────────────────────────────────────────\n")

mexico_states <- rnaturalearth::ne_states(country = "Mexico",
                                           returnclass = "sf") |>
  sf::st_transform(4326)

tabasco_sf <- mexico_states |>
  dplyr::filter(stringr::str_detect(name, regex("tabasco", ignore_case = TRUE)))

# Tight bboxes with small margins
bbox_tab  <- sf::st_bbox(tabasco_sf)
dx_tab    <- (bbox_tab["xmax"] - bbox_tab["xmin"]) * 0.04
dy_tab    <- (bbox_tab["ymax"] - bbox_tab["ymin"]) * 0.04

bbox_a3   <- sf::st_bbox(shp_study_mun)
dx_a3     <- (bbox_a3["xmax"] - bbox_a3["xmin"]) * 0.10
dy_a3     <- (bbox_a3["ymax"] - bbox_a3["ymin"]) * 0.10

# Municipality labels for A3
nom_col <- intersect(c("NOM_MUN", "NOMGEO", "NOMBRE"), names(shp_study_mun))
mun_labels_a3 <- shp_study_mun |>
  dplyr::mutate(
    cx    = sf::st_coordinates(suppressWarnings(sf::st_centroid(geometry)))[, 1],
    cy    = sf::st_coordinates(suppressWarnings(sf::st_centroid(geometry)))[, 2],
    label = dplyr::case_when(
      .data[[cve_col_shp]] == "006" ~ "Cunduacán",
      .data[[cve_col_shp]] == "002" ~ "Cárdenas",
      .data[[cve_col_shp]] == "010" ~ "Jalpa de\nMéndez",
      length(nom_col) > 0           ~ .data[[nom_col[1]]],
      TRUE                          ~ .data[[cve_col_shp]]
    )
  ) |>
  sf::st_drop_geometry()

# ─── Shared location theme: no border, no background, title inside ────────
tema_loc <- ggplot2::theme_void(base_size = 9) +
  ggplot2::theme(
    plot.background  = ggplot2::element_blank(),
    panel.background = ggplot2::element_rect(fill = "white", color = NA),
    plot.margin      = ggplot2::margin(2, 2, 2, 2),
    plot.title       = ggplot2::element_text(
      size = 8, face = "bold", hjust = 0.02, vjust = 0,
      margin = ggplot2::margin(t = 3, l = 3)
    )
  )

col_highlight <- "#1a7a45"   # Tabasco green in A1
col_study     <- "#c0392b"   # Study municipalities red in A2/A3


# ─── A1 ───────────────────────────────────────────────────────────────────

p_a1 <- ggplot2::ggplot() +
  ggplot2::geom_sf(data = mexico_states,
                   fill = "grey82", color = "white", linewidth = 0.12) +
  ggplot2::geom_sf(data = tabasco_sf,
                   fill = col_highlight, color = "white", linewidth = 0.35) +
  ggplot2::coord_sf(xlim = c(-118.5, -86.5), ylim = c(14.3, 32.9),
                    default_crs = sf::st_crs(4326), expand = FALSE) +
  ggplot2::labs(title = "Mexico (Country)") +
  tema_loc


# ─── A2 ───────────────────────────────────────────────────────────────────

p_a2 <- ggplot2::ggplot() +
  ggplot2::geom_sf(data = shp_municipios,
                   fill = "grey82", color = "white", linewidth = 0.22) +
  ggplot2::geom_sf(data = shp_study_mun,
                   fill = col_study, color = "white", linewidth = 0.35) +
  ggplot2::coord_sf(
    xlim = c(bbox_tab["xmin"] - dx_tab, bbox_tab["xmax"] + dx_tab),
    ylim = c(bbox_tab["ymin"] - dy_tab, bbox_tab["ymax"] + dy_tab),
    default_crs = sf::st_crs(4326), expand = FALSE
  ) +
  ggplot2::labs(title = "Tabasco (State)") +
  tema_loc


# ─── A3 ───────────────────────────────────────────────────────────────────

shp_non_study <- shp_municipios |>
  dplyr::filter(!.data[[cve_col_shp]] %in% study_mun_codes)

p_a3 <- ggplot2::ggplot() +
  ggplot2::geom_sf(data = shp_non_study,
                   fill = "grey82", color = "white", linewidth = 0.22) +
  ggplot2::geom_sf(data = shp_study_mun,
                   fill = col_study, color = "white",
                   linewidth = 0.40, alpha = 0.50) +
  # PCR− localities
  ggplot2::geom_sf(data = sf_reg_neg,
                   fill = "#00BFFF", color = "black",
                   shape = 21, size = 1.6, stroke = 0.30, alpha = 0.85) +
  # PCR+ localities
  ggplot2::geom_sf(data = sf_reg_pos,
                   fill = "#e31a1c", color = "black",
                   shape = 21, size = 2.0, stroke = 0.40, alpha = 0.95) +
  ggplot2::geom_text(
    data = mun_labels_a3,
    ggplot2::aes(x = cx, y = cy, label = label),
    size = 2.0, fontface = "bold", color = "white", lineheight = 0.85
  ) +
  ggplot2::coord_sf(
    xlim = c(bbox_a3["xmin"] - dx_a3, bbox_a3["xmax"] + dx_a3),
    ylim = c(bbox_a3["ymin"] - dy_a3, bbox_a3["ymax"] + dy_a3),
    default_crs = sf::st_crs(4326), expand = FALSE
  ) +
  ggplot2::labs(title = "Municipalities") +
  tema_loc

cat("  ✓ A1, A2, A3 built\n")


# ═══════════════════════════════════════════════════════════════════════════
# 2. LAND USE & VEGETATION
# ═══════════════════════════════════════════════════════════════════════════

cat("\n── Loading Land Use & Vegetation (INEGI Serie VII) ────────────\n\n")

usv_path <- file.path(inputfolder, "usv250s7gw.shp")
if (!file.exists(usv_path)) {
  usv_cands <- list.files(c(inputfolder, tempfolder),
                          pattern = "usv.*\\.shp$",
                          recursive = TRUE, full.names = TRUE)
  if (length(usv_cands) > 0) {
    usv_path <- usv_cands[1]
    cat(sprintf("  usv250s7gw.shp found at: %s\n", usv_path))
  } else {
    stop("Land Use & Vegetation SHP not found in inputfolder or tempfolder.")
  }
}

usv_full <- sf::st_read(usv_path, quiet = TRUE)
if (!is.na(sf::st_crs(usv_full)$epsg) && sf::st_crs(usv_full)$epsg != 4326) {
  usv_full <- sf::st_transform(usv_full, 4326)
} else if (is.na(sf::st_crs(usv_full))) {
  sf::st_crs(usv_full) <- 4326
}
usv_full <- sf::st_make_valid(usv_full)

veg_cols <- intersect(
  c("DESCRIPCIO", "CVE_UNION", "TIPOVEG", "TIPO_VEG", "USO",
    "DESVEG", "CLAVE", "descripcio", "cve_union"),
  names(usv_full)
)
col_veg <- if (length(veg_cols) > 0) veg_cols[1] else names(usv_full)[1]

clasificar_uso_suelo <- function(df, cv) {
  df |>
    dplyr::mutate(
      uso_suelo = dplyr::case_when(
        stringr::str_detect(.data[[cv]],
                            regex("temporal permanente$", ignore_case = TRUE))             ~ "Permanent crops",
        stringr::str_detect(.data[[cv]],
                            regex("semipermanente", ignore_case = TRUE))                   ~ "Semi-permanent crops",
        stringr::str_detect(.data[[cv]],
                            regex("anual y permanente", ignore_case = TRUE))               ~ "Permanent crops",
        stringr::str_detect(.data[[cv]],
                            regex("temporal anual", ignore_case = TRUE))                   ~ "Annual cropland",
        stringr::str_detect(.data[[cv]],
                            regex("riego", ignore_case = TRUE))                            ~ "Irrigated cropland",
        stringr::str_detect(.data[[cv]],
                            regex("pastizal", ignore_case = TRUE))                         ~ "Managed grassland",
        stringr::str_detect(.data[[cv]],
                            regex("selva|vegetacion secundaria|veg.*secundaria",
                                  ignore_case = TRUE))                                     ~ "Secondary tropical forest",
        stringr::str_detect(.data[[cv]],
                            regex("bosque cultivado", ignore_case = TRUE))                 ~ "Forest plantation",
        stringr::str_detect(.data[[cv]],
                            regex("bosque", ignore_case = TRUE))                           ~ "Forest",
        stringr::str_detect(.data[[cv]],
                            regex("popal|tular|manglar|pantano|humedal",
                                  ignore_case = TRUE))                                     ~ "Herbaceous wetland",
        stringr::str_detect(.data[[cv]],
                            regex("asentamiento|urbano|humano",
                                  ignore_case = TRUE))                                     ~ "Urban / Built-up",
        stringr::str_detect(.data[[cv]],
                            regex("cuerpo de agua|water|laguna|lago",
                                  ignore_case = TRUE))                                     ~ "Inland water body",
        stringr::str_detect(.data[[cv]],
                            regex("desprovisto|degradad|sin vegetacion",
                                  ignore_case = TRUE))                                     ~ "Bare land",
        TRUE                                                              ~ "Other"
      )
    )
}

paleta_uso_en <- c(
  "Permanent crops"           = "#C4A265",
  "Semi-permanent crops"      = "#D4A96A",
  "Annual cropland"           = "#F5DEB3",
  "Irrigated cropland"        = "#E6D17E",
  "Managed grassland"         = "#D2E6A0",
  "Secondary tropical forest" = "#2D6A2D",
  "Forest plantation"         = "#3E8B3E",
  "Forest"                    = "#1A5C1A",
  "Herbaceous wetland"        = "#5F9EA0",
  "Urban / Built-up"          = "#CCCCCC",
  "Inland water body"         = "#87CEEB",
  "Bare land"                 = "#E8E0D0",
  "Other"                     = "#F0F0F0"
)

crop_bbox_reg <- c(
  xmin = unname(bbox_reg["xmin"] - margen_reg_lon * 2),
  ymin = unname(bbox_reg["ymin"] - margen_reg_lat * 2),
  xmax = unname(bbox_reg["xmax"] + margen_reg_lon * 2),
  ymax = unname(bbox_reg["ymax"] + margen_reg_lat * 2)
)

usv_regional <- tryCatch(
  sf::st_crop(usv_full, crop_bbox_reg),
  error = function(e)
    sf::st_intersection(
      usv_full,
      sf::st_as_sfc(sf::st_bbox(crop_bbox_reg, crs = sf::st_crs(usv_full)))
    )
)
usv_regional <- clasificar_uso_suelo(usv_regional, col_veg)
cats_present <- usv_regional |> sf::st_drop_geometry() |>
  dplyr::count(uso_suelo, sort = TRUE) |>
  dplyr::filter(n > 0) |> dplyr::pull(uso_suelo)
usv_regional <- usv_regional |>
  dplyr::mutate(uso_suelo = factor(uso_suelo, levels = cats_present))
paleta_filtered <- paleta_uso_en[names(paleta_uso_en) %in% cats_present]
rm(usv_full); gc(verbose = FALSE)
cat(sprintf("  USV: %d polygons, %d categories\n",
            nrow(usv_regional), length(cats_present)))


# ═══════════════════════════════════════════════════════════════════════════
# 3. WATER BODIES
# ═══════════════════════════════════════════════════════════════════════════

cat("\n── Loading water bodies (INEGI Serie III, 1:50,000) ───────────\n\n")

agua_path <- file.path(inputfolder, "catp50s3gw.shp")
if (!file.exists(agua_path)) {
  agua_cands <- list.files(c(inputfolder, tempfolder),
                           pattern = "catp50.*\\.shp$",
                           recursive = TRUE, full.names = TRUE)
  if (length(agua_cands) > 0) {
    agua_path <- agua_cands[1]
    cat(sprintf("  catp50s3gw.shp found at: %s\n", agua_path))
  }
}

tiene_agua              <- file.exists(agua_path)
agua_lineas_regional    <- NULL
agua_poligonos_regional <- NULL

if (tiene_agua) {
  agua_full <- sf::st_read(agua_path, quiet = TRUE)
  if (!is.na(sf::st_crs(agua_full)$epsg) && sf::st_crs(agua_full)$epsg != 4326) {
    agua_full <- sf::st_transform(agua_full, 4326)
  } else if (is.na(sf::st_crs(agua_full))) {
    sf::st_crs(agua_full) <- 4326
  }
  agua_full <- sf::st_make_valid(agua_full)
  agua_reg  <- tryCatch(
    sf::st_crop(agua_full, crop_bbox_reg),
    error = function(e)
      sf::st_intersection(
        agua_full,
        sf::st_as_sfc(sf::st_bbox(crop_bbox_reg, crs = sf::st_crs(agua_full)))
      )
  )
  if (!is.null(agua_reg) && nrow(agua_reg) > 0) {
    tipos <- sf::st_geometry_type(agua_reg)
    es_l  <- tipos %in% c("LINESTRING", "MULTILINESTRING")
    es_p  <- tipos %in% c("POLYGON",    "MULTIPOLYGON")
    if (any(es_l)) agua_lineas_regional    <- agua_reg[es_l, ]
    if (any(es_p)) agua_poligonos_regional <- agua_reg[es_p, ]
    cat(sprintf("  Water: %d lines, %d polygons\n", sum(es_l), sum(es_p)))
  }
  rm(agua_full); gc(verbose = FALSE)
} else {
  cat("  catp50s3gw.shp not found.\n")
}

sf::sf_use_s2(TRUE)

capas_agua_reg <- list(
  if (!is.null(agua_poligonos_regional) && nrow(agua_poligonos_regional) > 0)
    ggplot2::geom_sf(data = agua_poligonos_regional,
                     fill = "#B0D4F1", color = "#6A9FD9",
                     linewidth = 0.2, alpha = 0.5),
  if (!is.null(agua_lineas_regional) && nrow(agua_lineas_regional) > 0)
    ggplot2::geom_sf(data = agua_lineas_regional,
                     color = "#4A90D9", linewidth = 0.4, alpha = 0.7)
)


# ═══════════════════════════════════════════════════════════════════════════
# 4. ROAD NETWORK (INEGI Red Nacional de Caminos, 2020)
# ─────────────────────────────────────────────────────────────────────────
# Purpose: show road accessibility of sampled localities.
# Filtering strategy (from RNC data dictionary):
#   • Tipo_Vial  : "Carretera" and "Camino" only — excludes urban streets,
#                  pedestrian paths, links, roundabouts, and ramps.
#   • Estatus    : "Habilitado" — currently open roads only.
#   • Condicion  : "En operación" — excludes roads under construction or
#                  planned but not yet open.
#   • Escala_Vis : ≤ 3 — retains federal highways, state roads, and main
#                  rural roads at the regional map scale; drops fine-grained
#                  urban street networks that would clutter the figure.
# Styling:
#   • Carretera (highway): solid dark grey, linewidth 0.55
#   • Camino (rural road): dashed medium grey, linewidth 0.30
#
# Column names per RNC data dictionary (December 2020):
#   Tipo_Vial, Estatus, Condicion, Escala_Vis
# The lookup below also checks for truncated DBF names (10-char limit in
# shapefiles) in case the file was saved with truncated headers.
# ═══════════════════════════════════════════════════════════════════════════

cat("\n── Loading Road Network (INEGI RNC 2020) ───────────────────────\n\n")

sf::sf_use_s2(FALSE)

# ── Helper: find a column by a list of candidate names (case-insensitive) ──
find_col <- function(df, candidates) {
  nms <- tolower(names(df))
  hit <- match(tolower(candidates), nms)
  hit <- hit[!is.na(hit)]
  if (length(hit) == 0L) return(NA_character_)
  names(df)[hit[1]]
}

# Flexible file detection: the national download may live in a sub-folder
rnc_path <- file.path(inputfolder, "red_vial.shp")
if (!file.exists(rnc_path)) {
  rnc_cands <- list.files(c(inputfolder, tempfolder),
                          pattern = "red_vial\\.shp$",
                          recursive = TRUE, full.names = TRUE,
                          ignore.case = TRUE)
  if (length(rnc_cands) > 0) {
    rnc_path <- rnc_cands[1]
    cat(sprintf("  red_vial.shp found at: %s\n", rnc_path))
  } else {
    warning("red_vial.shp not found in inputfolder or tempfolder. ",
            "Road layer will be omitted from Panel B.")
    rnc_path <- NULL
  }
}

carreteras_regional <- NULL
caminos_regional    <- NULL

if (!is.null(rnc_path)) {

  rnc_full <- sf::st_read(rnc_path, quiet = TRUE)
  cat(sprintf("  RNC loaded: %d segments | columns: %s\n",
              nrow(rnc_full), paste(names(rnc_full), collapse = ", ")))

  # Reproject to WGS84 if needed
  if (!is.na(sf::st_crs(rnc_full)$epsg) && sf::st_crs(rnc_full)$epsg != 4326) {
    rnc_full <- sf::st_transform(rnc_full, 4326)
  } else if (is.na(sf::st_crs(rnc_full))) {
    sf::st_crs(rnc_full) <- 4326
  }

  # ── Column name resolution ────────────────────────────────────────────────
  # Primary names from data dictionary + common DBF truncations
  col_tipo      <- find_col(rnc_full, c("Tipo_Vial", "tipo_vial", "Tipo", "tipo"))
  col_estatus   <- find_col(rnc_full, c("Estatus",   "estatus",   "Funcionam", "funcionam"))
  col_condicion <- find_col(rnc_full, c("Condicion", "condicion", "Condici",   "condici"))
  col_escala    <- find_col(rnc_full, c("Escala_Vis","escala_vis","Escala_Vi", "escala_vi"))

  cat(sprintf(
    "  Columns matched — Tipo_Vial: %s | Estatus: %s | Condicion: %s | Escala_Vis: %s\n",
    col_tipo, col_estatus, col_condicion, col_escala
  ))

  # ── Filter ────────────────────────────────────────────────────────────────
  rnc_filtered <- rnc_full

  # Road type: Carretera and Camino only
  if (!is.na(col_tipo)) {
    rnc_filtered <- dplyr::filter(
      rnc_filtered,
      stringr::str_detect(.data[[col_tipo]],
                          regex("^Carretera$|^Camino", ignore_case = TRUE))
    )
    cat(sprintf("  After Tipo_Vial filter: %d segments\n", nrow(rnc_filtered)))
  } else {
    cat("  WARNING: Tipo_Vial column not found — skipping road type filter.\n")
  }

  # Operational status: Habilitado only
  if (!is.na(col_estatus)) {
    rnc_filtered <- dplyr::filter(
      rnc_filtered,
      stringr::str_detect(.data[[col_estatus]],
                          regex("habilitado", ignore_case = TRUE))
    )
    cat(sprintf("  After Estatus filter: %d segments\n", nrow(rnc_filtered)))
  }

  # Condition: En operación only
  if (!is.na(col_condicion)) {
    rnc_filtered <- dplyr::filter(
      rnc_filtered,
      stringr::str_detect(.data[[col_condicion]],
                          regex("operaci", ignore_case = TRUE))
    )
    cat(sprintf("  After Condicion filter: %d segments\n", nrow(rnc_filtered)))
  }

  # Visualisation scale: ≤ 4 keeps regional-scale roads
  if (!is.na(col_escala)) {
    rnc_filtered <- dplyr::filter(
      rnc_filtered,
      suppressWarnings(as.numeric(.data[[col_escala]])) <= 4
    )
    cat(sprintf("  After Escala_Vis filter: %d segments\n", nrow(rnc_filtered)))
  }

  # ── Clip to study region ──────────────────────────────────────────────────
  if (nrow(rnc_filtered) > 0) {
    rnc_filtered <- sf::st_make_valid(rnc_filtered)
    rnc_reg <- tryCatch(
      sf::st_crop(rnc_filtered, crop_bbox_reg),
      error = function(e)
        sf::st_intersection(
          rnc_filtered,
          sf::st_as_sfc(sf::st_bbox(crop_bbox_reg, crs = sf::st_crs(rnc_filtered)))
        )
    )
    rm(rnc_full, rnc_filtered); gc(verbose = FALSE)

    if (!is.null(rnc_reg) && nrow(rnc_reg) > 0) {
      # Split into highway vs rural road for separate styling
      if (!is.na(col_tipo)) {
        carreteras_regional <- dplyr::filter(
          rnc_reg,
          stringr::str_detect(.data[[col_tipo]],
                              regex("^Carretera$", ignore_case = TRUE))
        )
        caminos_regional <- dplyr::filter(
          rnc_reg,
          stringr::str_detect(.data[[col_tipo]],
                              regex("^Camino", ignore_case = TRUE))
        )
        # Discard empty sf objects so NULL checks downstream work cleanly
        if (nrow(carreteras_regional) == 0L) carreteras_regional <- NULL
        if (nrow(caminos_regional)    == 0L) caminos_regional    <- NULL
      } else {
        carreteras_regional <- rnc_reg
      }
      cat(sprintf("  Roads in region — Carreteras: %d | Caminos: %d\n",
                  if (!is.null(carreteras_regional)) nrow(carreteras_regional) else 0L,
                  if (!is.null(caminos_regional))    nrow(caminos_regional)    else 0L))
    } else {
      cat("  No road segments within study region bounding box.\n")
      rm(rnc_full, rnc_filtered); gc(verbose = FALSE)
    }
  } else {
    cat("  No road segments remain after filtering.\n")
    rm(rnc_full, rnc_filtered); gc(verbose = FALSE)
  }
}

sf::sf_use_s2(TRUE)

# Build road layer list for Panel B (NULL-safe, drawn caminos below carreteras)
capas_roads_reg <- list(
  if (!is.null(caminos_regional) && nrow(caminos_regional) > 0)
    ggplot2::geom_sf(data      = caminos_regional,
                     ggplot2::aes(color    = "Rural road",
                                  linetype = "Rural road"),
                     linewidth = 0.25,
                     alpha     = 0.80,
                     key_glyph = "path"),       
  if (!is.null(carreteras_regional) && nrow(carreteras_regional) > 0)
    ggplot2::geom_sf(data      = carreteras_regional,
                     ggplot2::aes(color    = "Highway",
                                  linetype = "Highway"),
                     linewidth = 0.55,
                     alpha     = 0.90,
                     key_glyph = "path")        
)


# ═══════════════════════════════════════════════════════════════════════════
# 5. PANEL B — Land use + roads + PCR+
#
# Layer order (bottom to top):
#   1. Land use fill
#   2. Water polygons and lines
#   3. Rural roads (Camino) — dashed, grey
#   4. Highways (Carretera) — solid, dark grey
#   5. Municipality borders
#   6. Cunduacán thick border
#   7. PCR− locality circles
#   8. PCR+ locality circles
#   9. Locality labels
#  10. Municipality name annotations
# ═══════════════════════════════════════════════════════════════════════════

cat("── Building Panel B ────────────────────────────────────────────\n")

# ── Choose label style for Panel B ─────────────────────────────────────────
# Edit `label_choice` to switch label content. Valid values:
#   "full"      → locality name + fraction, e.g. "El Carmen\n(2/15)"
#   "fraction"  → fraction only,            e.g. "2/15"          (privacy)
#   "locality"  → locality name only,       e.g. "El Carmen"
label_choice <- "locality"

label_col <- switch(
  label_choice,
  full     = "label_full",
  fraction = "label_fraction",
  locality = "label_locality",
  stop("Invalid label_choice: '", label_choice,
       "'. Use 'full', 'fraction', or 'locality'.")
)

tema_b <- ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(
    plot.background  = ggplot2::element_rect(fill = "white", color = NA),
    plot.caption     = ggplot2::element_text(color = "grey50", size = 6.5,
                                              lineheight = 1.2, hjust = 1),
    legend.position  = "right",
    legend.title     = ggplot2::element_text(size = 8, face = "bold"),
    legend.text      = ggplot2::element_text(size = 7),
    legend.key.size  = ggplot2::unit(0.4, "cm"),
    panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.2),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text        = ggplot2::element_text(size = 7, color = "grey50"),
    plot.margin      = ggplot2::margin(4, 4, 4, 4)
  )

escala_size_b <- ggplot2::scale_size_area(
  limits   = c(0, 1700),
  max_size = 8,
  breaks   = c(100, 500, 1000, 1500),
  labels   = scales::label_comma(),
  name     = "Women aged 15\u201349",
  guide    = ggplot2::guide_legend(order = 3)
)

colores_pcr <- c("PCR+" = "#e31a1c", "PCR\u2212" = "#00FFFF")

p_b <- ggplot2::ggplot() +
  # 1. Land use (first fill scale)
  ggplot2::geom_sf(data = usv_regional,
                   ggplot2::aes(fill = uso_suelo),
                   color = NA, alpha = 0.65) +
  ggplot2::scale_fill_manual(values = paleta_filtered,
                              name = "Land use", drop = TRUE) +
  ggplot2::guides(fill = ggplot2::guide_legend(
    ncol = 1, order = 2, override.aes = list(alpha = 0.9))) +
  ggnewscale::new_scale_fill() +
  # 2. Water bodies
  capas_agua_reg +
  # 3–4. Roads (rural roads below highways)
  ggnewscale::new_scale_color() +
  capas_roads_reg +
  ggplot2::scale_color_manual(
    name   = "Road network",
    values = c("Highway"    = "#E6A817",
               "Rural road" = "#F0C96B"),
    guide  = ggplot2::guide_legend(order = 4)
  ) +
  ggplot2::scale_linetype_manual(
    name   = "Road network",
    values = c("Highway"    = "solid",
               "Rural road" = "dashed"),
    guide  = ggplot2::guide_legend(order = 4)
  ) +
  ggnewscale::new_scale_color() +
  # 5. All municipality borders (thin, grey60)
  ggplot2::geom_sf(data = shp_municipios,
                   fill = NA, color = "grey60", linewidth = 0.3) +
  # 6. Cunduacán border highlighted (grey20, thick)
  ggplot2::geom_sf(data = shp_cunduacan,
                   fill = NA, color = "grey20", linewidth = 0.7) +
  # 7. PCR− localities
  ggplot2::geom_sf(data = sf_reg_neg,
                   ggplot2::aes(size = P_15A49_F, fill = pcr_status_en),
                   shape = 21, color = "black", stroke = 0.5, alpha = 0.8) +
  # 8. PCR+ localities (on top)
  ggplot2::geom_sf(data = sf_reg_pos,
                   ggplot2::aes(size = P_15A49_F, fill = pcr_status_en),
                   shape = 21, color = "black", stroke = 0.7, alpha = 0.9) +
  ggplot2::scale_fill_manual(
    values = colores_pcr, name = "PCR result",
    breaks = c("PCR+", "PCR\u2212")
  ) +
  ggplot2::guides(fill = ggplot2::guide_legend(
    order = 1, override.aes = list(size = 4, alpha = 1))) +
  # 9. Locality labels
  {
    if (nrow(etiq_todos) > 0)
      ggrepel::geom_text_repel(
        data = etiq_todos,
        ggplot2::aes(x = x, y = y,
                     label = .data[[label_col]],
                     color = status),
        size = 2.5, fontface = "bold",
        segment.color      = "grey40",
        segment.size       = 0.3,
        segment.curvature  = -0.1,
        box.padding        = 0.5,
        point.padding      = 1.0,
        force              = 3,
        force_pull         = 0.3,
        max.overlaps       = Inf,
        min.segment.length = 0.1,
        lineheight         = 0.9,
        bg.color = "white", bg.r = 0.12,
        seed = 42
      )
  } +
  ggplot2::scale_color_manual(
    values = c("PCR+"       = "#800026",
               "PCR\u2212"  = "#006994"),
    guide  = "none"
  ) +
  # 10. Municipality name annotations
  ggplot2::annotate("text",
                    x = cund_centroid[1, 1], y = cund_centroid[1, 2] - 0.01,
                    label = "Cunduacán",
                    size = 3.8, color = "grey15", fontface = "bold") +
  ggplot2::annotate("text", x = -93.50, y = 18.08,
                    label = "Cárdenas",
                    size = 3.8, color = "grey35", fontface = "bold.italic") +
  ggplot2::annotate("text", x = -93.17, y = 18.175,
                    label = "Jalpa de Méndez",
                    size = 3.8, color = "grey35", fontface = "bold.italic") +
  escala_size_b +
  zoom_regional +
  ggplot2::labs(
    x = NULL, y = NULL,
    caption = paste0(
      "Sources: Instituto Nacional de Estadística y Geografía (INEGI) Population Census, 2020 · ",
      "Municipal Geostatistical Framework, 2020 ·\n",
      "Land Use & Vegetation Series VII (1:250,000), 2018 · ",
      "National Topographic Series III (1:50,000), 2022 · ",
      "National Road Network, 2020"
    )
  ) +
  tema_b

cat("  ✓ Panel B built\n")


# ═══════════════════════════════════════════════════════════════════════════
# 6. COMPOSITE FIGURE (cowplot)
# ═══════════════════════════════════════════════════════════════════════════

cat("── Assembling composite figure ─────────────────────────────────\n")

panel_a_row <- cowplot::plot_grid(
  p_a1, p_a2, p_a3,
  ncol       = 3,
  rel_widths = c(1, 1, 1)
)

fig1_composite <- cowplot::plot_grid(
  panel_a_row,
  p_b,
  ncol        = 1,
  rel_heights = c(1, 2.6),
  labels      = c("A", "B"),
  label_size  = 13,
  label_fontface = "bold",
  label_x     = c(0, 0),
  label_y     = c(1.01, 1.01)
)

cat("  ✓ Composite figure assembled\n")


# ═══════════════════════════════════════════════════════════════════════════
# 7. SAVE
# ─────────────────────────────────────────────────────────────────────────
# PNG  → output_figures/ (results) AND imgfolder (docs/manuscript/images)
# TIFF → imgfolder only  (submission-ready, not cluttering results/)
# EPS  → imgfolder only  (submission-ready, not cluttering results/)
# ═══════════════════════════════════════════════════════════════════════════

cat("── Saving outputs ──────────────────────────────────────────────\n")

dir.create(imgfolder, showWarnings = FALSE, recursive = TRUE)

# Shared dimensions — the figure is designed at this canvas size.
# All three formats use the same width/height so that text, point sizes,
# and line weights remain identical across PNG, TIFF and EPS.
#
# PLOS NTD resolution check:
#   14 inches × 300 DPI = 4200 px wide.
#   At PLOS double-column print width (7.5"):  4200 / 7.5 = 560 DPI  ✓
#   At PLOS single-column print width (3.54"): 4200 / 3.54 = 1186 DPI ✓
#   Both are within or above the required 300–600 DPI range after scaling.
fig_width  <- 14
fig_height <- 10
fig_dpi    <- 300

# ── PNG: both output_figures/ and imgfolder/ ─────────────────────────────

ggplot2::ggsave(
  filename = file.path(output_figures, "Figure_1.png"),
  plot     = fig1_composite,
  width    = fig_width, height = fig_height, dpi = fig_dpi, bg = "white"
)
cat(sprintf("  ✓ PNG saved: %s\n", file.path(output_figures, "Figure_1.png")))

ggplot2::ggsave(
  filename = file.path(imgfolder, "Figure_1.png"),
  plot     = fig1_composite,
  width    = fig_width, height = fig_height, dpi = fig_dpi, bg = "white"
)
cat(sprintf("  ✓ PNG saved: %s\n", file.path(imgfolder, "Figure_1.png")))

# ── TIFF: imgfolder only (PLOS NTD submission) ────────────────────────────
# Same canvas as PNG; LZW compression (lossless).
# No visual difference from the PNG — fonts, dots, and lines are identical.

ggplot2::ggsave(
  filename    = file.path(imgfolder, "Figure_1.tif"),
  plot        = fig1_composite,
  device      = grDevices::tiff,
  width       = fig_width,
  height      = fig_height,
  dpi         = fig_dpi,
  bg          = "white",
  compression = "lzw"
)
cat(sprintf("  ✓ TIFF saved: %s\n", file.path(imgfolder, "Figure_1.tif")))

# ── EPS: imgfolder only (vector; recommended by PLOS for R/RStudio output)
# Same canvas dimensions as PNG and TIFF.

ggplot2::ggsave(
  filename = file.path(imgfolder, "Figure_1.eps"),
  plot     = fig1_composite,
  device   = function(...) grDevices::cairo_ps(..., fallback_resolution = 300),
  width    = fig_width,
  height   = fig_height,
  bg       = "white"
)

cat(sprintf("  ✓ EPS  saved: %s\n", file.path(imgfolder, "Figure_1.eps")))

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  Figure 1 generated successfully.\n")
cat("  Objects: fig1_composite, panel_a_row, p_a1, p_a2, p_a3, p_b\n")
cat("═══════════════════════════════════════════════════════════════\n")
