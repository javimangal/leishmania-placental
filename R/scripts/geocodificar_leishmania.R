###############################################################################
# geocodificar_leishmania.R
# ─────────────────────────────────────────────────────────────────────────────
# Assigns INEGI geostatistical keys (CVE_ENT, CVE_MUN, CVE_LOC) to locality
# names in data_leishmania (field: localidad_2).
#
# KEY DIFFERENCE FROM geocodificar_cunduacan.R
# ─────────────────────────────────────────────────────────────────────────────
# data_leishmania has NO municipality column. Participants may come from any
# municipality in Tabasco (primarily Cunduacán 006, but also Cárdenas 002
# and Jalpa de Méndez 010). Therefore:
#   • The matching searches the FULL Tabasco catalogue, not just Cunduacán.
#   • mun_default = "006" is used ONLY as the fallback when no match is found
#     anywhere in Tabasco.
#   • After geocoding, a spatial correction step re-assigns geo_cve_mun based
#     on which municipality polygon contains each geocoded point.
#
# Prerequisites:
#   Packages : tidyverse, sf, stringdist  (loaded via load_data.R)
#   Objects  : data_leishmania, data_inegi  (from load_data.R)
#   Variables: psfolder  (from load_data.R)
#
# Output: appends geo_* columns to data_leishmania:
#   geo_cve_ent, geo_cve_mun, geo_cve_loc, geo_cvegeo,
#   geo_nom_loc_inegi, geo_nivel_match, geo_notas, geo_nivel,
#   geo_lon, geo_lat  (coordinates from INEGI for the matched locality)
###############################################################################

cat("═══════════════════════════════════════════════════════════════\n")
cat("  INEGI Geocoding — Tabasco 2020 (data_leishmania, all Tabasco)\n")
cat("═══════════════════════════════════════════════════════════════\n\n")


# ═══════════════════════════════════════════════════════════════════════════
# 0. INEGI CATALOGUE (all Tabasco)
# ═══════════════════════════════════════════════════════════════════════════

cat_inegi <- data_inegi %>%
  mutate(
    across(c(ENTIDAD, MUN, LOC), as.character),
    CVE_ENT = str_pad(ENTIDAD, 2, pad = "0"),
    CVE_MUN = str_pad(MUN,     3, pad = "0"),
    CVE_LOC = str_pad(LOC,     4, pad = "0")
  ) %>%
  filter(
    CVE_MUN != "000",
    !CVE_LOC %in% c("0000", "9998", "9999")
  ) %>%
  mutate(
    CVEGEO    = paste0(CVE_ENT, CVE_MUN, CVE_LOC),
    P_15A49_F = suppressWarnings(as.numeric(P_15A49_F)),
    lon_cat   = suppressWarnings(as.numeric(LONGITUD)),
    lat_cat   = suppressWarnings(as.numeric(LATITUD))
  ) %>%
  select(
    CVE_ENT, NOM_ENT, CVE_MUN, NOM_MUN, CVE_LOC, NOM_LOC,
    CVEGEO, LONGITUD, LATITUD, ALTITUD,
    lon_cat, lat_cat,
    POBTOT, POBFEM, P_15A49_F
  )

cat_municipios <- cat_inegi %>% distinct(CVE_MUN, NOM_MUN)
cat(sprintf("  INEGI catalogue: %d localities in %d municipalities\n\n",
            nrow(cat_inegi), nrow(cat_municipios)))


# ═══════════════════════════════════════════════════════════════════════════
# 1. HELPER FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════

normalizar <- function(x) {
  x <- str_trim(x)
  x <- str_to_lower(x)
  x <- chartr("áéíóúüñ", "aeiouun", x)
  x <- str_replace_all(x, "[\\?\\!\\.,;:\\-\\/]+", " ")
  x <- str_replace_all(x, "\\s+", " ")
  str_trim(x)
}

quitar_prefijo <- function(x) {
  x %>%
    str_remove(
      "^(ejido|ej|poblado|pob|rancheria|racheria|ra|colonia|col|rural)[\\.\\s]+"
    ) %>%
    str_trim()
}

quitar_anotacion_nacimiento <- function(x) {
  x %>%
    str_remove(",?\\s*nacio\\s+(en\\s+)?.*$") %>%
    str_trim()
}


# ═══════════════════════════════════════════════════════════════════════════
# 2. MANUAL DICTIONARY  (Cunduacán, Cárdenas, Jalpa de Méndez variants)
# ═══════════════════════════════════════════════════════════════════════════
# Key  : normalised name WITHOUT locality-category prefix.
# Scope: entries cover only localities present in data_leishmania$localidad_2.
# Cunduacán (006), Cárdenas (002), Jalpa de Méndez (010).

dic_manual <- tribble(
  ~nombre_norm,                                    ~CVE_MUN, ~CVE_LOC, ~notas,
  
  # ── EMPTY / UNRESOLVABLE ─────────────────────────────────────────────
  "",                                               NA,    NA,      "Empty record",
  
  # ── CUNDUACÁN (006) ──────────────────────────────────────────────────
  
  # Carlos Rovirosa / Tulipán (CVE_LOC 0007) ───────────────────────────
  "tulipan",                                        "006", "0007",  "",
  "poblado tulipan",                                "006", "0007",  "Poblado prefix variant",
  "pob tulipan nacio qr",                           "006", "0007",  "Resident born in QR; locality is Tulipán",
  
  # Cúlico 1ra. Sección (CVE_LOC 0013) ────────────────────────────────
  "culico",                                         "006", "0013",  "Ambiguous → Cúlico 1ra",
  "culico 1ra",                                     "006", "0013",  "",
  "pob culico 1ra",                                 "006", "0013",  "Pob. prefix variant",
  "pob culico 1ra seccion",                         "006", "0013",  "Pob. Cúlico, 1ra. Sección — full form",
  
  # Cúlico 2da. Sección (CVE_LOC 0014) ────────────────────────────────
  "culico 2da",                                     "006", "0014",  "",
  "ra culico 2da",                                  "006", "0014",  "Ra prefix variant",
  "rancheria culico 2da",                           "006", "0014",  "Ranchería prefix variant",
  
  # Ejido 11 de Febrero (CVE_LOC 0044) ────────────────────────────────
  "ej 11 febrero",                                  "006", "0044",  "Ejido 11 de Febrero",
  "11 febrero",                                     "006", "0044",  "Ejido 11 de Febrero — post-strip form of 'Ej 11 Febrero'",
  
  # El Carmen Cumuapa (CVE_LOC 0071) ───────────────────────────────────
  "ej el carmen cumuapa",                           "006", "0071",  "Ej prefix variant",
  "ejido el carmen cumuapa",                        "006", "0071",  "",
  
  # Huimango 1ra. Sección (CVE_LOC 0026) ──────────────────────────────
  "huimango 1ra",                                   "006", "0026",  "",
  "rancheria huimango 1ra",                         "006", "0026",  "Ranchería prefix variant — from 'Ranchería Huimango, 1ra.'",
  "huimango 1ra cunduacan",                         "006", "0026",  "Municipality suffix variant",
  "rancheria huimango 1ra cunduacan",               "006", "0026",  "Ranchería prefix + municipality suffix",
  
  # Huimango 2da. Sección — La Mona / La Ceiba (CVE_LOC 0117) ─────────
  "huimango 2da",                                   "006", "0117",  "",
  "huimango 2a",                                    "006", "0117",  "Abbreviated variant",
  "ra huimango 2da",                                "006", "0117",  "Ra prefix",
  "rancheria huimango 2da",                         "006", "0117",  "Ranchería prefix",
  "ej huimango 2da seccion",                        "006", "0117",  "Ej prefix + sección suffix",
  "huimango la mona",                               "006", "0117",  "La Mona sub-locality — from 'Huimango, La Mona'",
  "poblado huimango 2da la ceiba",                  "006", "0117",  "La Ceiba sub-locality",
  "ejido huimango 2da sec la mona",                 "006", "0117",  "Ejido prefix + sec + La Mona — from 'Ejido Huimango 2da Sec, La Mona'",
  "rancheria huimango 2da nacio en palenque",       "006", "0117",  "Resident born in Palenque; locality is Huimango 2da",
  
  # José María Pino Suárez (CVE_LOC 0030) ─────────────────────────────
  "jose ma pinosuarez",                             "006", "0030",  "Spelling variant (no space before surname)",
  
  # Libertad 3ra. Sección / Monte Grande (CVE_LOC 0040) ────────────────
  "libertad 3a monte grande",                       "006", "0040",  "From 'Libertad 3a / Monte grande' — slash → space",
  "libertad 3ra",                                   "006", "0040",  "From 'Ejido Libertad 3ra' after prefix strip",
  "ejido libertad 3ra",                             "006", "0040",  "Ejido prefix variant",
  
  # Pechucalco 2da. Sección / Las Cruces (CVE_LOC 0075) ────────────────
  "rancheria pechucalco 2da",                       "006", "0075",  "Ranchería prefix — from 'Rancheria Pechucalco 2da'",
  "racheria pechucalco 2da secc",                   "006", "0075",  "Typo racheria; from 'Racheria Pechucalco 2da Secc'",
  
  # La Piedra 3ra. Sección / Morelos (CVE_LOC 0050) ────────────────────
  "rancheria piedra 3ra",                           "006", "0050",  "La Piedra 3ra. Sección (Morelos)",
  
  # La Piedra 2da. Sección (CVE_LOC needs verification) ────────────────
  "rancheria la piedra 2da seccion",                "006", NA,      "La Piedra 2da. Sección — CVE_LOC not in current catalogue; verify in INEGI",
  
  # La Piedra 4ta. Sección (CVE_LOC 0051) ──────────────────────────────
  "piedra 4ta",                                     "006", "0051",  "",
  "ra piedra 4ta",                                  "006", "0051",  "Ra prefix variant",
  
  # Yoloxóchitl 2da. Sección (CVE_LOC 0067) ────────────────────────────
  "ra yoloxochilt 2da",                             "006", "0067",  "Ra prefix",
  "yoloxochilth 2da",                               "006", "0067",  "Spelling variant (extra h)",
  
  # Ejido Buena Ventura (CVE_LOC needs verification) ────────────────────
  "ejido buena ventura",                            "006", NA,      "CVE_LOC not found in current catalogue; verify in INEGI",
  
  # ── CÁRDENAS (002) ───────────────────────────────────────────────────
  
  # Poblado C-28 (CVE_LOC 0024) ─────────────────────────────────────
  "c28",                                            "002", "0024",  "Poblado C-28 — post-strip form of 'poblado c28'",
  
  # Poblado C-33 / 20 de Noviembre (CVE_LOC 0087) ───────────────────
  "c33 cardenas 20 de noviembre",                   "002", "0087",  "Poblado C-33 — post-strip form of 'Poblado C33 Cárdenas, 20 de Noviembre'",
  
  # ── JALPA DE MÉNDEZ (010) ────────────────────────────────────────────
  
  # Hermenegildo Galeana 2da. Sección (CVE_LOC 0015) ────────────────
  "galeana 2da seccion jalpa de mendez",            "010", "0015",  "Post-strip form of 'Rancheria Galeana 2da Seccion, Jalpa de Mendez'",
)

# ═══════════════════════════════════════════════════════════════════════════
# 3. GEOCODIFICATION FUNCTION
#    Searches ALL of Tabasco (not filtered by municipality) because
#    data_leishmania has no municipality column.
# ═══════════════════════════════════════════════════════════════════════════

geocodificar_tabasco_leish <- function(nombres_lugar,
                                       mun_default   = "006",
                                       umbral_jw     = 0.12,
                                       umbral_jw_debil = 0.20) {

  n   <- length(nombres_lugar)
  res <- tibble(
    geo_cve_mun       = rep(NA_character_, n),
    geo_cve_loc       = rep(NA_character_, n),
    geo_nom_loc_inegi = rep(NA_character_, n),
    geo_nivel_match   = rep(NA_character_, n),
    geo_notas         = rep(NA_character_,  n),
    geo_lon           = rep(NA_real_, n),
    geo_lat           = rep(NA_real_, n)
  )

  # Normalised full-Tabasco catalogue
  cat_all <- cat_inegi %>%
    mutate(nom_norm = normalizar(NOM_LOC) %>% quitar_prefijo())

  for (i in seq_len(n)) {

    raw_lugar   <- replace_na(as.character(nombres_lugar[i]), "")
    lugar_limpio <- normalizar(raw_lugar) %>%
      quitar_prefijo() %>%
      quitar_anotacion_nacimiento()

    # ── Layer 1: Manual dictionary ──────────────────────────────────────
    dic_match <- dic_manual %>%
      filter(normalizar(nombre_norm) == lugar_limpio)

    if (nrow(dic_match) == 1) {
      cve_mun_d <- if (!is.na(dic_match$CVE_MUN)) dic_match$CVE_MUN else mun_default
      res$geo_cve_mun[i]       <- cve_mun_d
      res$geo_cve_loc[i]       <- dic_match$CVE_LOC
      res$geo_nivel_match[i]   <- "manual"
      res$geo_notas[i]         <- dic_match$notas
      # Attach coordinates from catalogue
      if (!is.na(dic_match$CVE_LOC)) {
        coord_row <- cat_inegi %>%
          filter(CVE_MUN == cve_mun_d, CVE_LOC == dic_match$CVE_LOC) %>%
          slice(1)
        if (nrow(coord_row) > 0) {
          res$geo_lon[i] <- coord_row$lon_cat
          res$geo_lat[i] <- coord_row$lat_cat
        }
      }
      next
    }

    if (lugar_limpio == "" || is.na(lugar_limpio)) {
      res$geo_cve_mun[i]     <- mun_default
      res$geo_nivel_match[i] <- "vacio"
      next
    }

    # ── Layer 2: Exact match across ALL Tabasco ──────────────────────────
    match_exact <- cat_all %>% filter(nom_norm == lugar_limpio)

    if (nrow(match_exact) == 1) {
      res$geo_cve_mun[i]       <- match_exact$CVE_MUN
      res$geo_cve_loc[i]       <- match_exact$CVE_LOC
      res$geo_nom_loc_inegi[i] <- match_exact$NOM_LOC
      res$geo_nivel_match[i]   <- "exacto"
      res$geo_notas[i]         <- ""
      res$geo_lon[i]           <- match_exact$lon_cat
      res$geo_lat[i]           <- match_exact$lat_cat
      next
    } else if (nrow(match_exact) > 1) {
      # Multiple matches: prefer study municipalities, then most populated
      preferred <- match_exact %>%
        filter(CVE_MUN %in% c("006", "002", "010"))
      use_match <- if (nrow(preferred) > 0) {
        preferred %>%
          mutate(P_n = suppressWarnings(as.numeric(POBTOT))) %>%
          arrange(desc(P_n)) %>% slice(1)
      } else {
        match_exact %>%
          mutate(P_n = suppressWarnings(as.numeric(POBTOT))) %>%
          arrange(desc(P_n)) %>% slice(1)
      }
      res$geo_cve_mun[i]       <- use_match$CVE_MUN
      res$geo_cve_loc[i]       <- use_match$CVE_LOC
      res$geo_nom_loc_inegi[i] <- use_match$NOM_LOC
      res$geo_nivel_match[i]   <- "exacto_multiple"
      res$geo_notas[i]         <- sprintf(
        "Multiple matches. Used %s/%s", use_match$CVE_MUN, use_match$CVE_LOC)
      res$geo_lon[i] <- use_match$lon_cat
      res$geo_lat[i] <- use_match$lat_cat
      next
    }

    # ── Layer 3: Fuzzy match (Jaro-Winkler) across ALL Tabasco ──────────
    if (nchar(lugar_limpio) >= 3) {
      distancias <- stringdist(lugar_limpio, cat_all$nom_norm, method = "jw")
      mejor_idx  <- which.min(distancias)
      mejor_dist <- distancias[mejor_idx]

      if (mejor_dist < umbral_jw) {
        res$geo_cve_mun[i]       <- cat_all$CVE_MUN[mejor_idx]
        res$geo_cve_loc[i]       <- cat_all$CVE_LOC[mejor_idx]
        res$geo_nom_loc_inegi[i] <- cat_all$NOM_LOC[mejor_idx]
        res$geo_nivel_match[i]   <- "fuzzy"
        res$geo_notas[i]         <- sprintf("JW=%.3f: '%s' → '%s'",
                                            mejor_dist, lugar_limpio,
                                            cat_all$nom_norm[mejor_idx])
        res$geo_lon[i] <- cat_all$lon_cat[mejor_idx]
        res$geo_lat[i] <- cat_all$lat_cat[mejor_idx]
        next
      } else if (mejor_dist < umbral_jw_debil) {
        res$geo_cve_mun[i]       <- cat_all$CVE_MUN[mejor_idx]
        res$geo_cve_loc[i]       <- cat_all$CVE_LOC[mejor_idx]
        res$geo_nom_loc_inegi[i] <- cat_all$NOM_LOC[mejor_idx]
        res$geo_nivel_match[i]   <- "fuzzy_revisar"
        res$geo_notas[i]         <- sprintf("REVIEW JW=%.3f: '%s' → '%s'",
                                            mejor_dist, lugar_limpio,
                                            cat_all$nom_norm[mejor_idx])
        res$geo_lon[i] <- cat_all$lon_cat[mejor_idx]
        res$geo_lat[i] <- cat_all$lat_cat[mejor_idx]
        next
      }
    }

    # ── No match ────────────────────────────────────────────────────────
    res$geo_cve_mun[i]     <- mun_default
    res$geo_nivel_match[i] <- "sin_match"
    res$geo_notas[i]       <- paste0("No match: '", lugar_limpio, "'")
  }

  # Build full geokey
  res <- res %>%
    mutate(
      geo_cve_ent = ifelse(!is.na(geo_cve_loc), "27", NA_character_),
      geo_cvegeo  = ifelse(!is.na(geo_cve_loc),
                           paste0("27", geo_cve_mun, geo_cve_loc),
                           NA_character_)
    )

  # Fill official locality name where missing
  res <- res %>%
    left_join(
      cat_inegi %>% select(CVE_MUN, CVE_LOC, NOM_LOC),
      by = c("geo_cve_mun" = "CVE_MUN", "geo_cve_loc" = "CVE_LOC")
    ) %>%
    mutate(geo_nom_loc_inegi = coalesce(geo_nom_loc_inegi, NOM_LOC)) %>%
    select(-NOM_LOC)

  # Geographic level reached
  res <- res %>%
    mutate(
      geo_nivel = case_when(
        !is.na(geo_cve_loc) ~ "locality",
        !is.na(geo_cve_mun) ~ "municipality",
        TRUE                ~ "not_geocoded"
      )
    )

  return(res)
}


# ═══════════════════════════════════════════════════════════════════════════
# 4. PRE-PROCESS AND APPLY
# ═══════════════════════════════════════════════════════════════════════════

cat("── Geocoding data_leishmania (full Tabasco search) ─────────────\n")

data_leishmania <- data_leishmania %>%
  mutate(
    localidad_2_limpia = quitar_anotacion_nacimiento(
      replace_na(localidad_2, "")
    )
  )

geo_leish <- geocodificar_tabasco_leish(
  nombres_lugar = data_leishmania$localidad_2_limpia,
  mun_default   = "006"
)

data_leishmania <- bind_cols(data_leishmania, geo_leish)

cat(sprintf("   ✓ Locality-level: %d / %d records\n",
            sum(!is.na(geo_leish$geo_cve_loc)), nrow(geo_leish)))


# ═══════════════════════════════════════════════════════════════════════════
# 5. SPATIAL CORRECTION — re-assign geo_cve_mun from polygon containment
#    Many localities share names across municipalities. After coordinates are
#    assigned, a spatial join verifies which municipality polygon each point
#    actually falls within and corrects geo_cve_mun accordingly.
# ═══════════════════════════════════════════════════════════════════════════

cat("\n── Spatial correction of municipality codes ────────────────────\n")

# Load municipal SHP (needed here; geo_setup.R will re-load if not present)
shp_path <- file.path(inputfolder, "2020_1_27_MUN.shp")
if (file.exists(shp_path)) {
  shp_mun_corr <- sf::st_read(shp_path, quiet = TRUE)
  if (is.na(sf::st_crs(shp_mun_corr)$epsg) ||
      sf::st_crs(shp_mun_corr)$epsg != 4326) {
    shp_mun_corr <- sf::st_transform(shp_mun_corr, 4326)
  }
  cve_col_corr <- intersect(c("CVE_MUN"), names(shp_mun_corr))

  if (length(cve_col_corr) > 0) {
    # Points with valid coordinates
    has_coords <- !is.na(data_leishmania$geo_lon) &
                  !is.na(data_leishmania$geo_lat) &
                  is.finite(data_leishmania$geo_lon) &
                  is.finite(data_leishmania$geo_lat)

    if (sum(has_coords) > 0) {
      pts_sf <- sf::st_as_sf(
        data_leishmania[has_coords, ],
        coords = c("geo_lon", "geo_lat"), crs = 4326, remove = FALSE
      )
      sf::sf_use_s2(FALSE)
      pts_joined <- sf::st_join(
        pts_sf["geometry"],
        shp_mun_corr[, c(cve_col_corr, "geometry"), drop = FALSE],
        join = sf::st_within, left = TRUE
      )
      sf::sf_use_s2(TRUE)
      corrected_mun <- as.character(pts_joined[[cve_col_corr]])

      # Apply correction where spatial join succeeded
      original_mun <- data_leishmania$geo_cve_mun[has_coords]
      changed      <- !is.na(corrected_mun) & corrected_mun != original_mun
      if (any(changed)) {
        cat(sprintf("   Municipality corrected for %d record(s):\n", sum(changed)))
        correction_log <- data_leishmania[has_coords, ][changed, ] %>%
          select(localidad_2_limpia, geo_cve_mun, geo_nom_loc_inegi) %>%
          bind_cols(tibble(corrected_to = corrected_mun[changed]))
        print(correction_log)
        data_leishmania$geo_cve_mun[has_coords][changed] <- corrected_mun[changed]
        # Rebuild geo_cvegeo
        data_leishmania <- data_leishmania %>%
          mutate(
            geo_cvegeo = ifelse(
              !is.na(geo_cve_loc),
              paste0("27", geo_cve_mun, geo_cve_loc),
              NA_character_
            )
          )
      } else {
        cat("   All municipality codes confirmed — no spatial corrections needed.\n")
      }
    }
  }
} else {
  cat("   SHP not found at geocoding stage — spatial correction skipped.\n")
  cat("   geo_setup.R will re-verify municipality assignments.\n")
}


# ═══════════════════════════════════════════════════════════════════════════
# 6. QUALITY REPORT
# ═══════════════════════════════════════════════════════════════════════════

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  QUALITY REPORT — data_leishmania\n")
cat("═══════════════════════════════════════════════════════════════\n")
cat(sprintf("   Total: %d records\n", nrow(data_leishmania)))

data_leishmania %>%
  count(geo_nivel_match, name = "records") %>%
  mutate(pct = round(records / sum(records) * 100, 1)) %>%
  print()

cat("\n  Municipality breakdown:\n")
data_leishmania %>%
  count(geo_cve_mun, name = "records") %>%
  left_join(cat_municipios, by = c("geo_cve_mun" = "CVE_MUN")) %>%
  mutate(pct = round(records / sum(records) * 100, 1)) %>%
  arrange(desc(records)) %>%
  print()

leish_sin <- data_leishmania %>%
  filter(geo_nivel_match == "sin_match") %>%
  distinct(localidad_2, geo_notas)
if (nrow(leish_sin) > 0) {
  cat("\n  No match:\n")
  print(leish_sin, n = Inf)
}

leish_rev <- data_leishmania %>%
  filter(geo_nivel_match == "fuzzy_revisar") %>%
  distinct(localidad_2, geo_nom_loc_inegi, geo_notas)
if (nrow(leish_rev) > 0) {
  cat("\n  Require review (weak fuzzy match):\n")
  print(leish_rev, n = Inf)
}


# ═══════════════════════════════════════════════════════════════════════════
# 7. SAVE REFERENCE CATALOGUE
# ═══════════════════════════════════════════════════════════════════════════

write_csv(cat_inegi, file.path(psfolder, "catalogo_inegi_tabasco_2020.csv"))
cat("\n  Reference catalogue saved: catalogo_inegi_tabasco_2020.csv\n")
cat("═══════════════════════════════════════════════════════════════\n")
