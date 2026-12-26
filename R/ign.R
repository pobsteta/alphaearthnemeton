# Services de l'IGN (Geoplateforme) pour les rapports : orthophotos par WMS
# et dates de prise de vue lues dans le graphe de mosaiquage de la BD ORTHO.

.WMS_GEOPF <- "https://data.geopf.fr/wms-r/wms"
.COUCHE_ORTHO <- "ORTHOIMAGERY.ORTHOPHOTOS"
.COUCHE_IRC <- "ORTHOIMAGERY.ORTHOPHOTOS.IRC"
.GRAPHE <- "ORTHOIMAGERY.ORTHOPHOTOS.GRAPHE-MOSAIQUAGE:graphe_bdortho"

#' IGN orthophoto over a square frame
#'
#' @param frame `c(x0, y0, side)` in Lambert-93 metres.
#' @param layer WMS layer: natural colours (`ORTHOIMAGERY.ORTHOPHOTOS`) or
#'   colour infrared (`ORTHOIMAGERY.ORTHOPHOTOS.IRC`).
#' @param px Side of the image, in pixels.
#' @param cache_dir Where images are kept.
#' @param refresh Ask the service again.
#' @param url WMS service.
#' @return The path of a JPEG, or `NA` with attribute `reason` when the
#'   service did not deliver.
#' @export
ign_orthophoto <- function(frame, layer = .COUCHE_ORTHO, px = 1000,
                           cache_dir = file.path(aef_cache_dir(), "ign"),
                           refresh = FALSE, url = .WMS_GEOPF) {
  if (!requireNamespace("httr2", quietly = TRUE)) cli::cli_abort("Package {.pkg httr2} is required.")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(cache_dir, sprintf("%s_%d_%d_%d_%d.jpg", gsub("[^A-Za-z0-9]+", "_", layer),
                                    frame[1], frame[2], frame[3], px))
  if (file.exists(f) && file.size(f) > 0 && !refresh) return(f)
  req <- httr2::request(url) |>
    httr2::req_url_query(SERVICE = "WMS", VERSION = "1.3.0", REQUEST = "GetMap", LAYERS = layer,
                         STYLES = "", CRS = "EPSG:2154",
                         BBOX = sprintf("%d,%d,%d,%d", frame[1], frame[2], frame[1] + frame[3], frame[2] + frame[3]),
                         WIDTH = px, HEIGHT = px, FORMAT = "image/jpeg") |>
    httr2::req_user_agent("alphaearthnemeton (R)") |>
    httr2::req_timeout(90) |>
    httr2::req_retry(max_tries = 3, backoff = function(i) 2 * i,
                     is_transient = function(r) httr2::resp_status(r) %in% c(429, 500:599)) |>
    httr2::req_error(is_error = function(r) FALSE)
  rep <- tryCatch(httr2::req_perform(req), error = function(e) e)
  rien <- function(r) structure(NA_character_, reason = r)
  if (inherits(rep, "error")) return(rien(paste0("service injoignable (", conditionMessage(rep), ")")))
  if (httr2::resp_status(rep) >= 400) {
    return(rien(sprintf("erreur %d : %s", httr2::resp_status(rep), .message_service(httr2::resp_body_string(rep)))))
  }
  if (!startsWith(tolower(httr2::resp_content_type(rep) %||% ""), "image/")) {
    return(rien(paste("le service a r\u00e9pondu :", .message_service(httr2::resp_body_string(rep)))))
  }
  tmp <- paste0(f, ".part")
  writeBin(httr2::resp_body_raw(rep), tmp)
  file.rename(tmp, f)
  f
}

.message_service <- function(txt) {
  m <- regmatches(txt, regexpr("(?s)<ServiceException[^>]*>.*?</ServiceException>", txt, perl = TRUE))
  t <- if (length(m)) m else txt
  t <- trimws(gsub("\\s+", " ", gsub("<[^>]+>", " ", t)))
  if (nzchar(t)) substr(t, 1, 160) else "r\u00e9ponse vide"
}

#' Shooting dates of the IGN orthophotos
#'
#' Reads the footprints of the BD ORTHO flights (mosaic graph) over an area.
#'
#' @param aoi Area, any CRS.
#' @param cache_dir,refresh Cache of the answer.
#' @return sf in Lambert-93 with `date` (Date), `res` (cm) and `dep`; zero
#'   rows when the service gives no dated footprint. Attribute `reason` when
#'   unavailable.
#' @export
ign_shooting_dates <- function(aoi, cache_dir = file.path(aef_cache_dir(), "ign"), refresh = FALSE) {
  bb <- as.numeric(sf::st_bbox(sf::st_transform(.aef_aoi_sf(aoi), 2154)))
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(cache_dir, sprintf("graphe_mosaiquage_%s.rds", substr(.aef_hash(c(.GRAPHE, round(bb))), 1, 10)))
  if (file.exists(f) && !refresh) {
    g <- readRDS(f)
  } else {
    g <- tryCatch(.wfs_get(.WFS_GEOPF, .GRAPHE, bb, 1000), error = function(e) e)
    if (inherits(g, "error")) {
      return(structure(sf::st_sf(date = as.Date(character()), res = numeric(), dep = character(),
                                 geometry = sf::st_sfc(crs = 2154)), reason = conditionMessage(g)))
    }
    if (g$capped) cli::cli_warn("Mosaic graph truncated by the service: dates may be incomplete.")
    g <- g$sf
    saveRDS(g, f)
  }
  attr(g, "releve") <- as.Date(file.mtime(f))
  if (!nrow(g)) return(structure(g, reason = "le graphe de mosa\u00efquage ne renvoie aucune emprise sur la zone"))
  col <- if ("date_vol" %in% names(g)) "date_vol" else grep("date", names(g), ignore.case = TRUE, value = TRUE)[1]
  d <- if (is.na(col)) rep(as.Date(NA), nrow(g)) else as.Date(substr(as.character(g[[col]]), 1, 10), optional = TRUE)
  out <- sf::st_sf(date = d, res = suppressWarnings(as.numeric(g$res %||% NA)),
                   dep = as.character(g$dep %||% NA), geometry = sf::st_make_valid(sf::st_geometry(g)))
  out <- out[!is.na(out$date) & !sf::st_is_empty(out), ]
  attr(out, "releve") <- as.Date(file.mtime(f))
  if (!nrow(out)) attr(out, "reason") <- "aucune emprise dat\u00e9e du graphe de mosa\u00efquage ne couvre la zone"
  out
}

# Dates de prise de vue d'une geometrie et part de sa surface, la plus etendue d'abord.
.vols_de <- function(geom, graphe) {
  if (is.null(graphe) || !nrow(graphe)) return(NULL)
  a <- as.numeric(sf::st_area(geom))
  if (a <= 0) return(NULL)
  i <- which(lengths(sf::st_intersects(graphe, geom)) > 0)
  if (!length(i)) return(NULL)
  p <- vapply(i, function(k) {
    x <- suppressWarnings(sf::st_intersection(sf::st_geometry(graphe)[k], geom))
    if (length(x)) sum(as.numeric(sf::st_area(x))) / a else 0
  }, 0)
  d <- data.frame(date = graphe$date[i], part = p, res = graphe$res[i])[p >= 0.005, ]
  if (!nrow(d)) return(NULL)
  s <- stats::aggregate(part ~ date, d, sum)
  s$res <- d$res[match(s$date, d$date)]
  s[order(-s$part, s$date), ]
}

.texte_vols <- function(v, court = FALSE) {
  if (is.null(v) || !nrow(v)) return(NULL)
  if (nrow(v) == 1) return(.date_fr(v$date))
  if (nrow(v) == 2 || !court) return(paste(sprintf("%s (%d\u00a0%%)", .date_fr(v$date), round(100 * v$part)), collapse = " ; "))
  ds <- sort(v$date)
  sprintf("du %s au %s (%d vols)", .date_fr(ds[1]), .date_fr(ds[length(ds)]), length(ds))
}

# Cadre carre centre sur la geometrie, en metres entiers : c(x0, y0, cote).
.cadre_carre <- function(geom, marge = 0.08, mini = 120) {
  b <- sf::st_bbox(geom)
  cote <- max(max(b[["xmax"]] - b[["xmin"]], b[["ymax"]] - b[["ymin"]]) * (1 + 2 * marge), mini)
  cote <- ceiling(cote / 10) * 10
  c(floor((b[["xmin"]] + b[["xmax"]]) / 2 - cote / 2), floor((b[["ymin"]] + b[["ymax"]]) / 2 - cote / 2), cote)
}
