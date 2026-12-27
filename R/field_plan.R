#' Field check plan for a species map
#'
#' Draws the plots of a field check of a species map: a sample stratified by
#' predicted species and confidence class, so that every species and the
#' doubtful pixels are visited, with the weight of each plot for unbiased
#' accuracy estimates ([aef_field_accuracy()]). Only pixels inside a
#' homogeneous 3 x 3 window are drawn (same predicted species around, so a
#' GPS error of one pixel does not change the answer), and plots are at
#' least `spacing` metres apart.
#'
#' Allocation: `min_per_stratum` plots per stratum when it has enough
#' pixels, the rest in proportion to the area of each stratum.
#'
#' @param map A map from [aef_predict_species()] or [aef_read_species_map()].
#' @param n Number of plots.
#' @param confidence_breaks Bounds of the confidence classes, in percent.
#'   `NULL` or a map without confidence: strata by species only.
#' @param min_per_stratum Smallest number of plots of a stratum.
#' @param spacing Smallest distance between two plots, in metres.
#' @param parcels Optional sf polygons (the management units): only pixels
#'   inside them are drawn, and the plots get the attributes of their parcel.
#' @param dir Optional output directory: writes `placettes.gpkg`,
#'   `placettes.csv` (coordinates in Lambert-93 and WGS84, empty columns for
#'   the field crew), `strates.csv` and `LISEZMOI.txt`.
#' @param seed Random seed.
#' @return sf points with `id`, `stratum`, `species`, `confidence`,
#'   `confidence_class`, `weight` (pixels represented by the plot), `area_ha`
#'   (area represented), `lon`, `lat` and the empty field columns
#'   `observed_species`, `second_species`, `observed_cover_pct`, `date`,
#'   `observer`, `remark`. The attribute `strata` holds the table of strata.
#' @export
aef_field_plan <- function(map, n = 60, confidence_breaks = c(50, 80),
                           min_per_stratum = 2, spacing = 100, parcels = NULL,
                           dir = NULL, seed = 1) {
  carte <- aef_read_species_map(map)
  if (n < 1) cli::cli_abort("{.arg n} must be at least 1.")
  classes <- terra::cats(carte[["class"]])[[1]]
  noms <- stats::setNames(as.character(classes[[2]]), classes[[1]])
  cls <- carte[["class"]]
  if (!is.null(parcels)) {
    parcels <- sf::st_transform(sf::st_as_sf(parcels), terra::crs(carte))
    cls <- terra::mask(cls, terra::vect(parcels))
  }
  # Fenetre 3 x 3 homogene : min = max (une case vide rend la fenetre vide).
  homogene <- terra::focal(cls, 3, "min", na.policy = "omit", na.rm = FALSE) ==
    terra::focal(cls, 3, "max", na.policy = "omit", na.rm = FALSE)
  v <- terra::values(c(cls, carte[["confidence"]], homogene), mat = TRUE)
  cellules <- which(!is.na(v[, 1]) & !is.na(v[, 3]) & v[, 3] == 1)
  if (!length(cellules)) cli::cli_abort("No pixel inside a homogeneous 3 x 3 window to draw.")
  espece <- unname(noms[as.character(v[cellules, 1])])
  conf <- v[cellules, 2]
  if (length(confidence_breaks) && any(!is.na(conf))) {
    b <- sort(unique(c(0, confidence_breaks, 100)))
    etiq <- sprintf("%d-%d %%", utils::head(b, -1), b[-1])
    classe_conf <- as.character(cut(conf, b, labels = etiq, include.lowest = TRUE, right = FALSE))
    classe_conf[is.na(classe_conf)] <- "unknown"
  } else {
    classe_conf <- rep("all", length(cellules))
  }
  strate <- paste(espece, classe_conf, sep = " | ")
  N <- table(strate)
  # Allocation : minimum par strate, le reste a la surface (plus forts restes).
  nh <- pmin(N, min_per_stratum)
  if (sum(nh) > n) {
    cli::cli_warn("{length(N)} strata x {min_per_stratum} plots exceed {.arg n}: {sum(nh)} plots drawn.")
  } else {
    reste <- n - sum(nh)
    q <- reste * N / sum(N)
    ajout <- pmin(floor(q), N - nh)
    libre <- reste - sum(ajout)
    if (libre > 0) {
      o <- order(q - floor(q), decreasing = TRUE)
      for (i in o) {
        if (libre == 0) break
        if (nh[i] + ajout[i] < N[i]) {
          ajout[i] <- ajout[i] + 1
          libre <- libre - 1
        }
      }
    }
    nh <- nh + ajout
  }
  xy <- terra::xyFromCell(carte, cellules)
  set.seed(seed)
  pris <- integer(0)
  # Petites strates d'abord, pour qu'elles ne perdent pas leurs pixels a l'espacement.
  for (s in names(sort(N))) {
    if (nh[[s]] == 0) next
    cand <- which(strate == s)
    cand <- cand[sample.int(length(cand), min(length(cand), 200L * nh[[s]] + 200L))]
    k <- 0L
    for (i in cand) {
      if (length(pris)) {
        d2 <- (xy[pris, 1] - xy[i, 1])^2 + (xy[pris, 2] - xy[i, 2])^2
        if (min(d2) < spacing^2) next
      }
      pris <- c(pris, i)
      k <- k + 1L
      if (k == nh[[s]]) break
    }
    if (k < nh[[s]]) {
      cli::cli_alert_warning("Stratum {.val {s}}: {k} plot{?s} of {nh[[s]]} with {spacing} m spacing.")
      nh[[s]] <- k
    }
  }
  pris <- pris[order(strate[pris], -xy[pris, 2], xy[pris, 1])]
  px_ha <- prod(terra::res(carte)) / 1e4
  poids <- as.numeric(N[strate[pris]] / nh[strate[pris]])
  pts <- sf::st_as_sf(data.frame(
    id = sprintf("P%03d", seq_along(pris)),
    stratum = strate[pris],
    species = espece[pris],
    confidence = conf[pris],
    confidence_class = classe_conf[pris],
    weight = poids,
    area_ha = round(poids * px_ha, 2),
    x = round(xy[pris, 1], 1),
    y = round(xy[pris, 2], 1)
  ), coords = c("x", "y"), crs = terra::crs(carte), remove = FALSE)
  ll <- sf::st_coordinates(sf::st_transform(pts, 4326))
  pts$lon <- round(ll[, 1], 6)
  pts$lat <- round(ll[, 2], 6)
  if (!is.null(parcels)) {
    attr_p <- sf::st_drop_geometry(parcels)
    j <- sf::st_intersects(pts, parcels)
    j <- vapply(j, function(a) if (length(a)) a[1] else NA_integer_, integer(1))
    if (ncol(attr_p)) pts <- cbind(pts, attr_p[j, , drop = FALSE])
  }
  pts$observed_species <- NA_character_
  pts$second_species <- NA_character_
  pts$observed_cover_pct <- NA_real_
  pts$date <- NA_character_
  pts$observer <- NA_character_
  pts$remark <- NA_character_
  strates <- data.frame(stratum = names(N), pixels = as.integer(N),
                        area_ha = round(as.numeric(N) * px_ha, 2),
                        plots = as.integer(nh[names(N)]))
  attr(pts, "strata") <- strates
  if (!is.null(dir)) .ecrire_plan(pts, strates, dir, n, confidence_breaks, min_per_stratum, spacing, seed)
  pts
}

.ecrire_plan <- function(pts, strates, dir, n, breaks, mini, spacing, seed) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, "placettes.gpkg")
  if (file.exists(f)) unlink(f)
  sf::st_write(pts, f, quiet = TRUE)
  utils::write.csv(sf::st_drop_geometry(pts), file.path(dir, "placettes.csv"), row.names = FALSE,
                   fileEncoding = "UTF-8", na = "")
  utils::write.csv(strates, file.path(dir, "strates.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  writeLines(enc2utf8(c(
    "Plan de controle de terrain de la carte des essences",
    "",
    sprintf("%d placettes, tirees au hasard (graine %d) par strate : essence predite x classe de confiance (bornes %s %%).",
            nrow(pts), seed, if (length(breaks)) paste(breaks, collapse = ", ") else "aucune"),
    sprintf("Au moins %d placettes par strate, le reste a la surface ; %g m au moins entre deux placettes ;", mini, spacing),
    "seuls les pixels entoures de 8 pixels de la meme essence predite sont tires.",
    "",
    "Sur place : rejoindre le point (colonnes lon, lat en WGS84, ou x, y dans la projection de la carte),",
    "noter l'essence dominante du couvert dans un rayon de 10 m (observed_species), la seconde",
    "essence s'il y en a une (second_species), la part de couvert de l'essence dominante",
    "(observed_cover_pct), la date, l'observateur et toute remarque (coupe, chablis, lisiere...).",
    "Ne pas deplacer la placette : un point inaccessible est note comme tel dans remark.",
    "",
    "Colonne weight : nombre de pixels que represente la placette. aef_field_accuracy() s'en sert",
    "pour estimer sans biais la precision de la carte a partir du fichier rempli."
  )), file.path(dir, "LISEZMOI.txt"), useBytes = TRUE)
  invisible(dir)
}

#' Accuracy of a species map from a field check
#'
#' Estimates the accuracy of a map from the plots of [aef_field_plan()] once
#' the field column `observed_species` is filled, weighting each plot by the
#' area it represents (stratified estimator), with standard errors.
#'
#' @param plots The plots of [aef_field_plan()] (sf or data frame) with
#'   `observed_species` filled; plots left empty are ignored.
#' @param merge Optional named list of observed species to merge into a
#'   class of the map, e.g. `list("Sapin/épicéa" = c("Sapin", "Épicéa"))`.
#' @return A list: `overall` (accuracy and standard error), `by_species`
#'   (user's accuracy: share of the pixels mapped as the species that are
#'   that species; producer's accuracy: share of the area of the species
#'   that the map finds) and `plots` (number of plots used). Plots left empty are dropped and the
#'   area of their stratum is shared by its visited plots; a stratum with no
#'   visited plot is left out.
#' @export
aef_field_accuracy <- function(plots, merge = NULL) {
  p <- if (inherits(plots, "sf")) sf::st_drop_geometry(plots) else as.data.frame(plots)
  besoin <- c("stratum", "species", "weight", "observed_species")
  if (!all(besoin %in% names(p))) cli::cli_abort("{.arg plots} needs the columns {.val {besoin}}.")
  # Surface de chaque strate : somme des poids du plan complet (poids = pixels / placettes tirees).
  Nh <- tapply(p$weight, p$stratum, sum)
  p <- p[!is.na(p$observed_species) & nzchar(trimws(p$observed_species)), ]
  if (!nrow(p)) cli::cli_abort("No plot with {.field observed_species} filled.")
  # Placettes non visitees : leur poids est reparti sur celles de la strate qui l'ont ete.
  nh <- table(p$stratum)
  p$weight <- as.numeric(Nh[p$stratum] / nh[p$stratum])
  obs <- trimws(p$observed_species)
  for (k in names(merge)) obs[tolower(obs) %in% tolower(merge[[k]])] <- k
  juste <- tolower(obs) == tolower(p$species)
  # Estimateur stratifie : moyenne par strate ponderee par la surface (pixels) de la strate.
  Nh <- Nh[names(nh)]
  W <- Nh / sum(Nh)
  ph <- tapply(juste, p$stratum, mean)
  var_h <- ifelse(nh > 1, ph * (1 - ph) / (nh - 1), 0)
  oa <- sum(W * ph)
  se <- sqrt(sum(W^2 * var_h))
  especes <- sort(unique(c(p$species, obs)))
  par_esp <- do.call(rbind, lapply(especes, function(e) {
    carte_e <- p$species == e
    terrain_e <- tolower(obs) == tolower(e)
    ua <- if (any(carte_e)) sum(p$weight[carte_e & juste]) / sum(p$weight[carte_e]) else NA_real_
    pa <- if (any(terrain_e)) sum(p$weight[terrain_e & juste]) / sum(p$weight[terrain_e]) else NA_real_
    data.frame(species = e, plots_mapped = sum(carte_e), plots_observed = sum(terrain_e),
               users_accuracy = round(ua, 3), producers_accuracy = round(pa, 3),
               area_share_mapped = round(sum(p$weight[carte_e]) / sum(p$weight), 3),
               area_share_estimated = round(sum(p$weight[terrain_e]) / sum(p$weight), 3))
  }))
  list(overall = c(accuracy = round(oa, 3), se = round(se, 3)), by_species = par_esp,
       plots = nrow(p))
}
