# BD Foret V2 (IGN) : telechargement par le WFS de la Geoplateforme et
# etiquettes d'apprentissage. Portage des sous-commandes bdforet et etiquettes
# de essences_alphaearth.py.

.WFS_GEOPF <- "https://data.geopf.fr/wfs/ows"
.COUCHE_BDFORET <- "LANDCOVER.FORESTINVENTORY.V2:formation_vegetale"
.OSO_DEFAUT <- "~/.local/share/nemeton/cache/oso/oso.tif"

#' Download BD Foret V2 over an area
#'
#' Queries the WFS of the IGN Geoplateforme by tiles. A tile whose answer is
#' capped by the server is split in four, down to 500 m.
#'
#' @param aoi Area: sf, sfc, SpatVector or bbox, any CRS.
#' @param buffer Metres added around `aoi`. Use a large buffer (tens of
#'   kilometres) to draw training labels from the region.
#' @param tile_km Side of the request tiles, in kilometres.
#' @param limit Features asked per request.
#' @param url,layer WFS service and layer.
#' @return sf polygons in Lambert-93 with the BD Foret attributes (`code_tfv`,
#'   `tfv`, `tfv_g11`, `essence`...) that intersect the buffered area.
#' @export
bdforet_fetch <- function(aoi, buffer = 50, tile_km = 10, limit = 5000,
                          url = .WFS_GEOPF, layer = .COUCHE_BDFORET) {
  emprise <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  if (buffer > 0) emprise <- sf::st_buffer(emprise, buffer)
  bb <- sf::st_bbox(emprise)
  pas <- tile_km * 1000
  xs <- seq(bb[["xmin"]], bb[["xmax"]], by = pas)
  ys <- seq(bb[["ymin"]], bb[["ymax"]], by = pas)
  pile <- list()
  for (x in xs) for (y in ys) {
    b <- c(x, y, min(x + pas, bb[["xmax"]]), min(y + pas, bb[["ymax"]]))
    if (b[3] > b[1] && b[4] > b[2] && lengths(sf::st_intersects(.boite(b), emprise)) > 0) {
      pile[[length(pile) + 1L]] <- b
    }
  }
  cli::cli_alert_info("BD For\u00eat V2: {length(pile)} tile{?s} of {tile_km} km at most")
  objets <- list()
  requetes <- 0L
  while (length(pile)) {
    b <- pile[[length(pile)]]
    pile[[length(pile)]] <- NULL
    rep <- .wfs_get(url, layer, b, limit)
    requetes <- requetes + 1L
    if (rep$capped && max(b[3] - b[1], b[4] - b[2]) > 500) {
      xm <- (b[1] + b[3]) / 2
      ym <- (b[2] + b[4]) / 2
      pile <- c(pile, list(c(b[1], b[2], xm, ym), c(xm, b[2], b[3], ym),
                           c(b[1], ym, xm, b[4]), c(xm, ym, b[3], b[4])))
      next
    }
    if (rep$capped) cli::cli_warn("Tile {round(b)} still capped at {nrow(rep$sf)} features: possibly incomplete.")
    if (nrow(rep$sf)) objets[[length(objets) + 1L]] <- rep$sf
  }
  if (!length(objets)) cli::cli_abort("BD For\u00eat V2 returned nothing over {.arg aoi}.",
                                       class = "aef_bdforet_vide")
  noms <- Reduce(union, lapply(objets, names))
  objets <- lapply(objets, function(d) {
    for (n in setdiff(noms, names(d))) d[[n]] <- NA
    d[, noms]
  })
  out <- do.call(rbind, objets)
  out <- out[!duplicated(out$id_wfs), ]
  out <- out[lengths(sf::st_intersects(out, emprise)) > 0, ]
  names(out) <- tolower(names(out))
  sf::st_geometry(out) <- "geometry"
  cli::cli_alert_success("BD For\u00eat V2: {nrow(out)} polygon{?s}, {requetes} request{?s}")
  out
}

.boite <- function(b) {
  b <- unname(as.numeric(b))
  sf::st_as_sfc(sf::st_bbox(c(xmin = b[1], ymin = b[2], xmax = b[3], ymax = b[4]),
                            crs = sf::st_crs(2154)))
}

# Pannes passageres (400, 429, 5xx, connexion coupee) : quelques essais
# espaces, sans depasser cinq minutes.
.reessayer <- function(req) {
  httr2::req_retry(
    req, max_tries = 4, max_seconds = 300, retry_on_failure = TRUE,
    is_transient = function(r) httr2::resp_status(r) %in% c(400L, 429L) || httr2::resp_status(r) >= 500L,
    backoff = function(i) getOption("alphaearthnemeton.retry_wait", 3) * i)
}

# Une requete GetFeature ; capped = reponse plafonnee par le serveur.
.wfs_get <- function(url, layer, b, limit) {
  if (!requireNamespace("httr2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg httr2} is required to query the WFS.")
  }
  req <- httr2::request(url) |>
    httr2::req_url_query(
      SERVICE = "WFS", VERSION = "2.0.0", REQUEST = "GetFeature",
      TYPENAMES = layer, OUTPUTFORMAT = "application/json", SRSNAME = "EPSG:2154",
      COUNT = limit, BBOX = paste0(paste(sprintf("%.2f", b), collapse = ","), ",EPSG:2154")
    ) |>
    httr2::req_user_agent("alphaearthnemeton (R)") |>
    httr2::req_timeout(120) |>
    .reessayer()
  txt <- httr2::resp_body_string(httr2::req_perform(req))
  doc <- jsonlite::fromJSON(txt, simplifyVector = FALSE)
  if (is.null(doc$features)) cli::cli_abort("WFS answer without features: {substr(txt, 1, 300)}")
  n <- length(doc$features)
  total <- doc$numberMatched %||% doc$totalFeatures
  capped <- (is.numeric(total) && total > n) || n >= limit ||
    (!is.numeric(total) && n > 0 && n %% 1000 == 0)
  if (!n) {
    return(list(sf = sf::st_sf(id_wfs = character(), geometry = sf::st_sfc(crs = 2154)),
                capped = capped))
  }
  ids <- vapply(doc$features, function(f) as.character(f$id %||% NA), "")
  d <- sf::st_read(txt, quiet = TRUE)
  sf::st_crs(d) <- 2154
  d$id_wfs <- ids
  for (n in names(d)) if (is.list(d[[n]]) && n != attr(d, "sf_column")) {
    d[[n]] <- vapply(d[[n]], function(v) as.character(jsonlite::toJSON(v, auto_unbox = TRUE)), "")
  }
  list(sf = d, capped = capped)
}

# Postes mono-essence : FF1-09-09 (hetre), FF1G01-01 (chenes decidus),
# FF2G61-61 (sapin ou epicea)... 1 = feuillus, 2 = coniferes ; les suffixes 00,
# 80 et 90 sont des melanges. FP (peupleraie) est un feuillu.
.classe_bdforet <- function(code, tfv) {
  code <- toupper(trimws(as.character(code)))
  m <- regmatches(code, regexec("^FF([12])[-G]([0-9]{2})-([0-9]{2})$", code))
  pur <- vapply(m, function(z) length(z) == 4 && z[3] == z[4] && !z[3] %in% c("00", "80", "90"), NA)
  conif <- vapply(m, function(z) length(z) == 4 && z[2] == "2", NA)
  pur_fp <- code == "FP"
  nom <- ifelse(is.na(tfv), "", trimws(as.character(tfv)))
  nom <- gsub("[\u0001-\u001f\u007f-\u009f\u2018\u2019\u00b4`]", "'", nom, perl = TRUE)
  nom <- sub("^For[\u00eae]t\\s+ferm[\u00e9e]e\\s+(de\\s+|d'\\s*|\u00e0\\s+)?", "", nom, ignore.case = TRUE, perl = TRUE)
  nom <- gsub("\\bpurs?\\b", "", nom, ignore.case = TRUE, perl = TRUE)
  nom <- .nettoyer_nom(nom)
  nom[!nzchar(nom)] <- code[!nzchar(nom)]
  garde <- pur | pur_fp
  data.frame(code = code, class = ifelse(garde, nom, NA),
             conifer = ifelse(garde, conif & !pur_fp, NA))
}

.nettoyer_nom <- function(x) {
  x <- gsub("[\u0001-\u001f\u007f-\u009f\u2018\u2019\u00b4`]", "'", x, perl = TRUE)
  x <- trimws(x)
  x <- sub("^d'\\s*", "", x, ignore.case = TRUE, perl = TRUE)
  x <- sub("^(un|une)\\s+", "", x, ignore.case = TRUE, perl = TRUE)
  x <- trimws(gsub("\\s+", " ", x))
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

#' Training labels from BD Foret V2
#'
#' Draws points (centres of the 10 m grid) inside the single-species polygons
#' of BD Foret V2. Polygons near the area to map are left out, so the map
#' stays checkable there. With an OSO map, points whose OSO type (broadleaf
#' 16, conifer 17) contradicts BD Foret are dropped (clear-cuts, plantings,
#' errors); larch, which loses its needles, passes with either type. Classes
#' with fewer than `min_polygons` polygons, or found in a single block, are
#' dropped.
#'
#' @param bdforet sf from [bdforet_fetch()] over the region.
#' @param aoi Optional area to map, kept `exclusion` metres away from the
#'   labels.
#' @param exclusion Metres.
#' @param oso Optional OSO map (path or SpatRaster, 23-class nomenclature).
#'   Default: the nemeton cache file when it exists; `FALSE` for none.
#' @param exclude_codes `code_tfv` codes not to use as classes.
#' @param inset Metres removed inside each polygon before drawing.
#' @param points_per_ha,max_per_polygon Points drawn per polygon.
#' @param max_per_class Points kept per class (0: all).
#' @param min_polygons Fewest polygons for a class to be kept.
#' @param block_km Side of the spatial blocks used for validation.
#' @param seed Random seed.
#' @return sf points (Lambert-93) with `code_tfv`, `class` (factor:
#'   broadleaves first), `conifer`, `polygon`, `block` and `forest` (= the
#'   block: pass the result to [aef_rf_benchmark()] for a validation by
#'   spatial blocks). Attribute `classes`: a summary per class.
#' @export
bdforet_labels <- function(bdforet, aoi = NULL, exclusion = 500, oso = NULL,
                           exclude_codes = NULL, inset = 20, points_per_ha = 1,
                           max_per_polygon = 15, max_per_class = 4000,
                           min_polygons = 20, block_km = 5, seed = 1) {
  b <- sf::st_transform(sf::st_as_sf(bdforet), 2154)
  names(b)[tolower(names(b)) == "code_tfv"] <- "code_tfv"
  names(b)[tolower(names(b)) == "tfv"] <- "tfv"
  if (!"code_tfv" %in% names(b)) cli::cli_abort("No {.field code_tfv} column in {.arg bdforet}.")
  cl <- .classe_bdforet(b$code_tfv, if ("tfv" %in% names(b)) b$tfv else NA)
  cl$class[cl$code %in% toupper(exclude_codes)] <- NA
  n_tot <- nrow(b)
  garde <- !is.na(cl$class)
  b <- b[garde, ]
  cl <- cl[garde, ]
  cli::cli_alert_info("BD For\u00eat: {n_tot} polygon{?s}, {nrow(b)} single-species.")
  if (!nrow(b)) cli::cli_abort("No single-species polygon in {.arg bdforet}.")
  # Un nom par code : le libelle le plus frequent.
  nom_code <- tapply(cl$class, cl$code, function(v) names(sort(table(v), decreasing = TRUE))[1])
  b$code <- cl$code
  b$class_name <- unname(nom_code[cl$code])
  b$conifer <- cl$conifer

  if (!is.null(aoi) && exclusion >= 0) {
    z <- sf::st_buffer(sf::st_transform(.aef_aoi_sf(aoi), 2154), exclusion)
    pres <- lengths(sf::st_intersects(b, z)) > 0
    cli::cli_alert_info("{sum(pres)} polygon{?s} left out, within {exclusion} m of {.arg aoi}.")
    b <- b[!pres, ]
  }
  b$polygon <- seq_len(nrow(b))
  ctr <- sf::st_coordinates(suppressWarnings(sf::st_centroid(sf::st_geometry(b))))
  b$block <- paste(floor(ctr[, 1] / (block_km * 1000)), floor(ctr[, 2] / (block_km * 1000)), sep = "_")

  set.seed(seed)
  pts <- .tirer_points(b, inset, points_per_ha, max_per_polygon)
  if (!nrow(pts)) cli::cli_abort("No point: every polygon vanishes with an inset of {inset} m.")
  suivi <- data.frame(
    class = sort(unique(pts$class)),
    stringsAsFactors = FALSE
  )
  suivi$conifer <- tapply(pts$conifer, pts$class, `[`, 1)[suivi$class]
  suivi$polygons <- tapply(pts$polygon, pts$class, function(z) length(unique(z)))[suivi$class]
  suivi$points_drawn <- as.vector(table(pts$class)[suivi$class])

  # Filtre OSO.
  if (is.null(oso) && file.exists(path.expand(.OSO_DEFAUT))) oso <- path.expand(.OSO_DEFAUT)
  if (!isFALSE(oso) && !is.null(oso)) {
    o <- if (inherits(oso, "SpatRaster")) oso[[1]] else terra::rast(oso)[[1]]
    p <- terra::project(terra::vect(sf::st_as_sf(pts, coords = c("x", "y"), crs = 2154)), terra::crs(o))
    vu <- terra::extract(o, p, ID = FALSE)[[1]]
    if (!any(vu %in% c(16L, 17L))) {
      cli::cli_alert_info("OSO does not cover the region or lacks codes 16 and 17: no consistency filter.")
    } else {
      ok <- !is.na(vu) & vu == ifelse(pts$conifer, 17L, 16L)
      ok <- ok | (pts$code_tfv == "FF2-63-63" & vu %in% c(16L, 17L))
      cli::cli_alert_info("OSO filter: {sum(!ok)} point{?s} out of {nrow(pts)} dropped (type differs from BD For\u00eat).")
      pts <- pts[ok, ]
    }
  }
  suivi$points_after_oso <- as.vector(table(factor(pts$class, levels = suivi$class)))

  eff_p <- tapply(pts$polygon, factor(pts$class, levels = suivi$class), function(z) length(unique(z)))
  eff_b <- tapply(pts$block, factor(pts$class, levels = suivi$class), function(z) length(unique(z)))
  eff_p[is.na(eff_p)] <- 0
  eff_b[is.na(eff_b)] <- 0
  bonnes <- suivi$class[eff_p >= min_polygons & eff_b >= 2]
  suivi$polygons_kept <- as.vector(eff_p)
  suivi$blocks <- as.vector(eff_b)
  suivi$kept <- suivi$class %in% bonnes
  pts <- pts[pts$class %in% bonnes, ]
  if (!nrow(pts)) {
    cli::cli_abort("No class reaches {min_polygons} polygons in 2 blocks: widen the region or lower {.arg min_polygons}.")
  }
  if (max_per_class > 0) {
    pts <- pts[sample.int(nrow(pts)), ]
    rang <- stats::ave(seq_len(nrow(pts)), pts$class, FUN = seq_along)
    pts <- pts[rang <= max_per_class, ]
  }
  suivi$points_final <- as.vector(table(factor(pts$class, levels = suivi$class)))
  grp <- tapply(pts$conifer, pts$class, `[`, 1)
  ordre <- names(grp)[order(grp, names(grp))]
  pts$class <- factor(pts$class, levels = ordre)
  pts <- pts[order(pts$class, pts$polygon), ]
  pts$patch_id <- sprintf("BDF%07d", seq_len(nrow(pts)))
  pts$forest <- pts$block
  out <- sf::st_as_sf(pts, coords = c("x", "y"), crs = 2154)
  out <- out[, c("patch_id", "code_tfv", "class", "conifer", "polygon", "block", "forest")]
  rownames(out) <- NULL
  attr(out, "classes") <- suivi
  cli::cli_alert_success("{nrow(out)} point{?s}, {nlevels(out$class)} class{?es}, {length(unique(out$block))} block{?s} of {block_km} km.")
  out
}

# Points aux centres de la grille de 10 m, dans chaque polygone retreci.
.tirer_points <- function(b, inset, par_ha, max_poly) {
  dedans <- sf::st_buffer(sf::st_geometry(b), -inset)
  vide <- sf::st_is_empty(dedans)
  voulu <- pmin(pmax(round(as.numeric(sf::st_area(dedans)) / 1e4 * par_ha), 1), max_poly)
  voulu[vide] <- 0
  pris <- vector("list", length(dedans))
  for (essai in 1:6) {
    manque <- which(voulu > vapply(pris, function(z) if (is.null(z)) 0L else nrow(z), 0L))
    if (!length(manque)) break
    cand <- do.call(rbind, lapply(manque, function(i) {
      bb <- sf::st_bbox(dedans[i])
      n <- 40 * voulu[i]
      data.frame(i = i,
                 x = floor(stats::runif(n, bb[["xmin"]], bb[["xmax"]]) / 10) * 10 + 5,
                 y = floor(stats::runif(n, bb[["ymin"]], bb[["ymax"]]) / 10) * 10 + 5)
    }))
    p <- sf::st_as_sf(cand, coords = c("x", "y"), crs = 2154)
    dans <- sf::st_intersects(p, dedans[manque])
    ok <- vapply(seq_along(dans), function(k) cand$i[k] %in% manque[dans[[k]]], NA)
    cand <- cand[ok, ]
    for (i in unique(cand$i)) {
      c_i <- unique(rbind(pris[[i]], cand[cand$i == i, c("x", "y")]))
      pris[[i]] <- utils::head(c_i, voulu[i])
    }
  }
  lignes <- lapply(seq_along(pris), function(i) {
    if (is.null(pris[[i]]) || !nrow(pris[[i]])) return(NULL)
    data.frame(code_tfv = b$code[i], class = b$class_name[i], conifer = b$conifer[i],
               block = b$block[i], polygon = b$polygon[i], pris[[i]])
  })
  out <- do.call(rbind, lignes)
  if (is.null(out)) {
    out <- data.frame(code_tfv = character(), class = character(), conifer = logical(),
                      block = character(), polygon = integer(), x = numeric(), y = numeric())
  }
  rownames(out) <- NULL
  out
}
