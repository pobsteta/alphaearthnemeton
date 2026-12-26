# Zone d'etude et feux de reference : contours EFFIS (Copernicus) et
# incendies declares dans la BDIFF. Portage des sous-commandes zone, feux et
# bdiff de perturbations_alphaearth.py.

.EFFIS_URL <- "https://maps.effis.emergency.copernicus.eu/effis"
.EFFIS_COUCHE <- "ms:modis.ba.poly"
.EFFIS_SOURCE <- "EFFIS, Copernicus Emergency Management Service"
.BDIFF_URL <- "https://bdiff.agriculture.gouv.fr"
.BDIFF_SOURCE <- "BDIFF (minist\u00e8re de l'Agriculture, IGN), localisation \u00e0 la commune"
.COUCHE_COMMUNES <- "ADMINEXPRESS-COG-CARTO.LATEST:commune"

#' Square study area around a point
#'
#' @param lon,lat Centre, in decimal degrees (longitude first).
#' @param radius_km Half side of the square, in kilometres.
#' @param name Name stored in the `nom` column.
#' @return sf polygon in Lambert-93.
#' @export
aef_zone <- function(lon, lat, radius_km = 3, name = "zone") {
  if (!is.numeric(lon) || !is.numeric(lat) || abs(lon) > 180 || abs(lat) > 90) {
    cli::cli_abort("{.arg lon} then {.arg lat}, in decimal degrees.")
  }
  p <- sf::st_coordinates(sf::st_transform(sf::st_sfc(sf::st_point(c(lon, lat)), crs = 4326), 2154))
  if (p[1] < 0 || p[1] > 1.4e6 || p[2] < 6.0e6 || p[2] > 7.2e6) {
    cli::cli_warn("This point is outside mainland France: longitude comes first.")
  }
  r <- radius_km * 1000
  sf::st_sf(nom = name, geometry = .boite(c(p[1] - r, p[2] - r, p[1] + r, p[2] + r)))
}

#' Burnt areas mapped by EFFIS
#'
#' Fire perimeters of the European Forest Fire Information System
#' (Copernicus), which maps fires of about 30 ha and more. The public
#' service serves roughly 2016 onward; older perimeters go through the EFFIS
#' data request form (pass them to [aef_disturbances()] as `fires`).
#'
#' @param aoi Area, any CRS.
#' @param buffer Metres around `aoi`.
#' @param url,layer WFS service and layer.
#' @return sf in Lambert-93: `id_feu`, `debut`, `fin`, `commune`,
#'   `departement`, `surface_source_ha`, `annee`, `source`.
#' @export
effis_fires <- function(aoi, buffer = 500, url = .EFFIS_URL, layer = .EFFIS_COUCHE) {
  if (!requireNamespace("httr2", quietly = TRUE)) cli::cli_abort("Package {.pkg httr2} is required.")
  z <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  if (buffer > 0) z <- sf::st_buffer(z, buffer)
  bb <- sf::st_bbox(sf::st_transform(sf::st_as_sfc(sf::st_bbox(z)), 4326))
  # Shapefile zippe plutot que GeoJSON : la sortie JSON du serveur renvoie des
  # HTTP 502 par intermittence (constat de firexpovulnR, 2026-08-15).
  zf <- tempfile(fileext = ".zip")
  ex <- tempfile()
  on.exit(unlink(c(zf, ex), recursive = TRUE), add = TRUE)
  httr2::request(url) |>
    httr2::req_url_query(service = "WFS", version = "1.1.0", request = "getfeature",
                         typename = layer, outputformat = "SHAPEZIP",
                         bbox = paste(round(as.numeric(bb), 6), collapse = ",")) |>
    httr2::req_user_agent("alphaearthnemeton (R)") |>
    httr2::req_timeout(180) |>
    httr2::req_retry(max_tries = 3, backoff = function(i) 3 * i) |>
    httr2::req_perform(path = zf)
  shp <- tryCatch({
    utils::unzip(zf, exdir = ex)
    list.files(ex, "\\.shp$", full.names = TRUE, recursive = TRUE)
  }, error = function(e) character())
  if (!length(shp)) {
    cli::cli_abort("EFFIS answer without a shapefile: the service may have returned an error document; retry.")
  }
  cpg <- sub("\\.shp$", ".cpg", shp[1])
  enc <- if (file.exists(cpg)) character() else "ENCODING=CP1252"
  .effis_normaliser(sf::st_read(shp[1], quiet = TRUE, options = enc), z)
}

# EFFIS declare un .prj GCS_unknown pour des coordonnees WGS84 : le CRS est
# force a EPSG:4326. Toutes les colonnes arrivent en texte.
.effis_normaliser <- function(g, z) {
  g <- g[!sf::st_is_empty(g), ]
  if (!nrow(g)) return(.feux_vides())
  sf::st_crs(g) <- 4326
  nm <- stats::setNames(names(g), toupper(names(g)))
  col <- function(n) if (n %in% names(nm)) as.character(g[[nm[[n]]]]) else rep(NA_character_, nrow(g))
  out <- sf::st_sf(
    id_feu = col("ID"), debut = col("FIREDATE"), fin = col("FINALDATE"),
    commune = col("COMMUNE"), departement = col("PROVINCE"),
    surface_source_ha = suppressWarnings(as.numeric(col("AREA_HA"))),
    annee = .annee_de(col("FIREDATE")), source = .EFFIS_SOURCE,
    geometry = sf::st_make_valid(sf::st_geometry(g))
  )
  out <- sf::st_transform(out, 2154)
  out[lengths(sf::st_intersects(out, z)) > 0, ]
}

.feux_vides <- function() {
  sf::st_sf(id_feu = character(), debut = character(), fin = character(),
            commune = character(), departement = character(),
            surface_source_ha = numeric(), annee = integer(), source = character(),
            geometry = sf::st_sfc(crs = 2154))
}

.annee_de <- function(x) {
  m <- regmatches(x, regexpr("^\\s*[0-9]{4}(?=-[0-9]{2}-[0-9]{2})", x, perl = TRUE))
  out <- rep(NA_integer_, length(x))
  out[grepl("^\\s*[0-9]{4}-[0-9]{2}-[0-9]{2}", x)] <- as.integer(m)
  out
}

#' Fires declared in the BDIFF
#'
#' The French forest fire database (BDIFF) locates fires only to the
#' municipality. This function downloads the yearly national exports (or
#' reads exports made by hand on the portal), keeps the fires of the
#' municipalities that intersect `aoi`, and gives each fire the outline of its
#' municipality (from ADMIN EXPRESS, IGN).
#'
#' @param aoi Area, any CRS.
#' @param years Years.
#' @param buffer Metres around `aoi`.
#' @param files Optional CSV exports made by hand on the portal, used
#'   instead of the download.
#' @param cache_dir Where the yearly exports are kept.
#' @param url Portal of the BDIFF.
#' @return sf in Lambert-93: `annee`, `numero`, `code_insee`, `commune`,
#'   `date`, `surface_ha`, `surface_foret_ha`, `cause`, `source`. No fire:
#'   zero rows.
#' @export
bdiff_fires <- function(aoi, years, buffer = 0, files = NULL,
                        cache_dir = file.path(aef_cache_dir(), "bdiff"),
                        url = .BDIFF_URL) {
  z <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  if (buffer > 0) z <- sf::st_buffer(z, buffer)
  com <- .wfs_get(.WFS_GEOPF, .COUCHE_COMMUNES, as.numeric(sf::st_bbox(z)), 1000)$sf
  if (!nrow(com)) cli::cli_abort("No municipality found over {.arg aoi}.")
  bas <- stats::setNames(names(com), tolower(names(com)))
  c_insee <- intersect(c("insee_com", "code_insee"), names(bas))[1]
  if (is.na(c_insee)) c_insee <- grep("insee", setdiff(names(bas), grep("arr", names(bas), value = TRUE)), value = TRUE)[1]
  if (is.na(c_insee)) cli::cli_abort("No INSEE code in the municipality layer.")
  c_nom <- intersect(c("nom_officiel", "nom", "nom_com"), names(bas))[1]
  com <- com[lengths(sf::st_intersects(com, z)) > 0, ]
  com$code_insee <- .zfill5(as.character(com[[bas[[c_insee]]]]))
  com$nom <- if (is.na(c_nom)) NA_character_ else as.character(com[[bas[[c_nom]]]])

  morceaux <- list()
  if (length(files)) {
    morceaux <- lapply(files, function(f) .bdiff_lire(readBin(f, "raw", file.size(f))))
  } else {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    for (a in years) {
      f <- file.path(cache_dir, sprintf("bdiff_%s.csv", a))
      if (!file.exists(f)) {
        ok <- tryCatch({
          writeBin(.bdiff_export(url, a), f)
          TRUE
        }, error = function(e) {
          cli::cli_warn(c("BDIFF {a} not obtained: {conditionMessage(e)}",
                          "i" = "The BDIFF does not publish the current year; pass an export made by hand with {.arg files}."))
          FALSE
        })
        if (!ok) next
      }
      morceaux[[length(morceaux) + 1L]] <- .bdiff_lire(readBin(f, "raw", file.size(f)))
    }
  }
  vide <- sf::st_sf(annee = integer(), numero = character(), code_insee = character(),
                    commune = character(), date = character(), surface_ha = numeric(),
                    surface_foret_ha = numeric(), cause = character(), source = character(),
                    geometry = sf::st_sfc(crs = 2154))
  if (!length(morceaux)) return(vide)
  t <- do.call(rbind, morceaux)
  t <- t[t$annee %in% years & t$code_insee %in% com$code_insee, ]
  t <- t[!duplicated(t[, c("annee", "numero")]), ]
  if (!nrow(t)) {
    cli::cli_alert_info("BDIFF: no fire declared in {min(years)}-{max(years)} in the {nrow(com)} municipalit{?y/ies} of the area.")
    return(vide)
  }
  geo <- tapply(seq_len(nrow(com)), com$code_insee, function(i) sf::st_union(sf::st_geometry(com)[i]))
  geom <- do.call(c, lapply(t$code_insee, function(c) geo[[c]]))
  noms <- com$nom[match(t$code_insee, com$code_insee)]
  t$commune[is.na(t$commune)] <- noms[is.na(t$commune)]
  t$source <- .BDIFF_SOURCE
  out <- sf::st_sf(t, geometry = sf::st_sfc(geom, crs = 2154))
  out <- out[order(out$date), ]
  rownames(out) <- NULL
  cli::cli_alert_success("BDIFF: {nrow(out)} fire{?s} declared in the municipalities of the area.")
  out
}

# Le portail n'a pas d'API : on rejoue la recherche du formulaire, puis son
# bouton CSV, qui exporte la derniere recherche de la session.
.bdiff_export <- function(url, annee) {
  if (!requireNamespace("httr2", quietly = TRUE)) cli::cli_abort("Package {.pkg httr2} is required.")
  jar <- tempfile()
  on.exit(unlink(jar), add = TRUE)
  base <- httr2::request(url) |>
    httr2::req_user_agent("alphaearthnemeton (R)") |>
    httr2::req_cookie_preserve(jar)
  base |>
    httr2::req_url_path_append("incendies") |>
    httr2::req_url_query(`if[fr]` = 1, `if[periodeAnnees][anneeDeb]` = annee,
                         `if[periodeAnnees][anneeFin]` = annee) |>
    httr2::req_timeout(120) |>
    httr2::req_perform()
  rep <- base |>
    httr2::req_url_path_append("incendies", "zip") |>
    httr2::req_timeout(300) |>
    httr2::req_perform()
  if (!grepl("zip", httr2::resp_content_type(rep) %||% "")) {
    cli::cli_abort("export refused (year not published, or more than 30 000 rows)")
  }
  zf <- tempfile(fileext = ".zip")
  on.exit(unlink(zf), add = TRUE)
  writeBin(httr2::resp_body_raw(rep), zf)
  nom <- grep("\\.csv$", utils::unzip(zf, list = TRUE)$Name, ignore.case = TRUE, value = TRUE)[1]
  if (is.na(nom)) cli::cli_abort("archive without a CSV file")
  con <- unz(zf, nom, "rb")
  on.exit(close(con), add = TRUE, after = FALSE)
  out <- raw()
  repeat {
    b <- readBin(con, "raw", 1e6)
    if (!length(b)) break
    out <- c(out, b)
  }
  out
}

# Tableau des incendies d'un export BDIFF.
.bdiff_lire <- function(brut) {
  if (length(brut) >= 3 && identical(brut[1:3], as.raw(c(0xef, 0xbb, 0xbf)))) brut <- brut[-(1:3)]
  texte <- rawToChar(brut)
  Encoding(texte) <- "UTF-8"
  if (!validUTF8(texte)) texte <- iconv(rawToChar(brut), "latin1", "UTF-8")
  lignes <- strsplit(texte, "\r?\n")[[1]]
  debut <- which(grepl("INSEE", toupper(lignes)) & grepl(";", lignes))[1]
  if (is.na(debut)) cli::cli_abort("BDIFF header not found (a {.val Code INSEE} column and semicolons expected).")
  t <- utils::read.csv(text = lignes[debut:length(lignes)], sep = ";", colClasses = "character",
                       check.names = FALSE, encoding = "UTF-8", row.names = NULL)
  noms <- stats::setNames(names(t), .nom_colonne(names(t)))
  col <- function(...) {
    for (d in c(...)) {
      k <- names(noms)[startsWith(names(noms), d)]
      if (length(k)) return(noms[[k[1]]])
    }
    NULL
  }
  hectares <- function(c) {
    if (is.null(c)) return(rep(NA_real_, nrow(t)))
    v <- suppressWarnings(as.numeric(gsub(" ", "", gsub(",", ".", t[[c]], fixed = TRUE), fixed = TRUE)))
    if (grepl("m2", .nom_colonne(c))) v / 1e4 else v
  }
  c_date <- col("date_de_premiere_alerte", "date")
  dates <- if (is.null(c_date)) rep("", nrow(t)) else t[[c_date]]
  iso <- grepl("^[0-9]{4}-", dates)
  d <- rep(as.POSIXct(NA), length(dates))
  d[iso] <- as.POSIXct(substr(dates[iso], 1, 16), format = "%Y-%m-%d %H:%M", tz = "UTC")
  manque <- iso & is.na(d)
  d[manque] <- as.POSIXct(substr(dates[manque], 1, 10), format = "%Y-%m-%d", tz = "UTC")
  d[!iso] <- as.POSIXct(dates[!iso], tryFormats = c("%d/%m/%Y %H:%M", "%d/%m/%Y"),
                        optional = TRUE, tz = "UTC")
  c_an <- col("annee")
  pick <- function(...) { c <- col(...); if (is.null(c)) rep(NA_character_, nrow(t)) else t[[c]] }
  data.frame(
    annee = if (is.null(c_an)) as.integer(format(d, "%Y")) else suppressWarnings(as.integer(t[[c_an]])),
    numero = pick("numero"),
    code_insee = .zfill5(trimws(pick("code_insee", "insee"))),
    commune = pick("nom_de_la_commune", "commune"),
    date = format(d, "%Y-%m-%d %H:%M", tz = "UTC"),
    surface_ha = hectares(col("surface_parcourue", "surface_totale", "surface")),
    surface_foret_ha = hectares(col("surface_foret")),
    cause = pick("nature"),
    stringsAsFactors = FALSE
  )
}

.zfill5 <- function(x) {
  n <- nchar(x)
  ifelse(!is.na(x) & n < 5, paste0(strrep("0", pmax(5 - n, 0)), x), x)
}
