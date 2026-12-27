# LiDAR HD (IGN) : metriques du nuage de points autour d'un point ou d'un
# pixel, et modele empile AlphaEarth + LiDAR.

.LIDAR_WFS <- "https://data.geopf.fr/wfs/ows"
.LIDAR_COUCHE <- "IGNF_LIDAR-HD_METADONNEE:metadata"

#' Metrics computed from the LiDAR HD point cloud
#'
#' Names of the variables returned by [lidar_metrics()] and used as
#' predictors by [aef_lidar_model()]: ground penetration, canopy cover,
#' height percentiles and spread above 2 m, vertical profile, multiple
#' returns, and intensities (relative to the ground).
#'
#' @export
LIDAR_VARIABLES <- c(
  "penetration", "couv2_prem", "couv5_prem",
  "h_p25", "h_p50", "h_p75", "h_p95", "h_et",
  "prof_0_05", "prof_05_2", "prof_2_5", "prof_5_10", "prof_10_20", "prof_20",
  "multi_prem", "n_echos_prem",
  "i_sol", "i_canopee", "i_canopee_rel", "i_canopee_cv", "i_dernier_rel", "i_haut_rel",
  "angle"
)

#' LiDAR HD tiles over an area
#'
#' Queries the IGN metadata service (`IGNF_LIDAR-HD_METADONNEE:metadata`) for
#' the 1 km tiles of the LiDAR HD point cloud (classified COPC files).
#'
#' @param aoi sf object, any CRS.
#' @param buffer Margin around `aoi`, in metres.
#' @return An sf object in Lambert-93: one row per tile, with `url` (COPC
#'   file), `file` (its name), `debut` and `fin` (acquisition dates) and
#'   `capteur`. No row where the area is not yet covered.
#' @export
lidar_tiles <- function(aoi, buffer = 20) {
  z <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  b <- sf::st_bbox(sf::st_buffer(sf::st_union(z), buffer))
  b <- as.numeric(b)
  # Le service plafonne les reponses : decoupe en carres de 10 km.
  xs <- unique(c(seq(b[1], b[3], by = 10000), b[3]))
  ys <- unique(c(seq(b[2], b[4], by = 10000), b[4]))
  if (length(xs) < 2) xs <- c(b[1], b[3])
  if (length(ys) < 2) ys <- c(b[2], b[4])
  morceaux <- list()
  for (i in seq_len(length(xs) - 1)) for (j in seq_len(length(ys) - 1)) {
    r <- .wfs_get(.LIDAR_WFS, .LIDAR_COUCHE, c(xs[i], ys[j], xs[i + 1], ys[j + 1]), 1000)
    if (nrow(r$sf)) morceaux[[length(morceaux) + 1L]] <- r$sf
  }
  vide <- sf::st_sf(url = character(), file = character(), debut = as.Date(character()),
                    fin = as.Date(character()), capteur = character(),
                    geometry = sf::st_sfc(crs = 2154))
  if (!length(morceaux)) return(vide)
  communes <- Reduce(intersect, lapply(morceaux, names))
  d <- do.call(rbind, lapply(morceaux, function(m) m[, communes]))
  if (!"url_npl" %in% names(d)) cli::cli_abort("LiDAR HD metadata without {.field url_npl}.")
  d <- d[!is.na(d$url_npl) & nzchar(d$url_npl) & !duplicated(d$url_npl), ]
  out <- sf::st_sf(
    url = d$url_npl, file = basename(d$url_npl),
    debut = as.Date(substr(d$date_debut_acquisition %||% NA_character_, 1, 10)),
    fin = as.Date(substr(d$date_fin_acquisition %||% NA_character_, 1, 10)),
    capteur = as.character(d$capteur %||% NA_character_),
    geometry = sf::st_geometry(d)
  )
  out[lengths(sf::st_intersects(out, sf::st_buffer(sf::st_union(z), buffer))) > 0, ]
}

#' Download LiDAR HD tiles
#'
#' Downloads the COPC files of `tiles` (about 100 to 250 MB each) into the
#' cache, once. The download service limits the throughput: answers 429 are
#' retried with a growing wait.
#'
#' @param tiles Output of [lidar_tiles()].
#' @param cache_dir Directory of the files.
#' @param tries Attempts per file.
#' @return The paths of the files, in the order of `tiles`.
#' @export
lidar_download <- function(tiles, cache_dir = file.path(aef_cache_dir(), "lidarhd"),
                           tries = 8) {
  if (!requireNamespace("httr2", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg httr2} is required to download LiDAR HD.")
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  chemins <- file.path(cache_dir, tiles$file)
  manque <- which(!file.exists(chemins))
  if (length(manque)) {
    cli::cli_alert_info("LiDAR HD: {length(manque)} tile{?s} to download (100 to 250 MB each)")
  }
  for (k in manque) {
    tmp <- paste0(chemins[k], ".part")
    httr2::request(tiles$url[k]) |>
      httr2::req_user_agent("alphaearthnemeton (R)") |>
      httr2::req_options(http_version = 2L) |>
      httr2::req_timeout(3600) |>
      httr2::req_retry(max_tries = tries, retry_on_failure = TRUE,
                       is_transient = function(r) httr2::resp_status(r) %in% c(429, 500, 502, 503, 504),
                       backoff = function(i) 30 * i) |>
      httr2::req_perform(path = tmp)
    file.rename(tmp, chemins[k])
  }
  chemins
}

#' LiDAR HD metrics around points
#'
#' For each point, reads the classified LiDAR HD points (classes 1 to 5)
#' within a square window of `2 * half` metres centred on it, normalises the
#' heights with a plane fitted on the ground points, and computes the
#' [LIDAR_VARIABLES]. The window may span several tiles.
#'
#' The metrics are those of the national training set: a point of a map is
#' described exactly as a training point.
#'
#' @param points sf points (any CRS), or a data frame with `x`, `y` in
#'   Lambert-93.
#' @param tiles Optional output of [lidar_tiles()]; queried when missing.
#' @param cache_dir See [lidar_download()].
#' @param half Half side of the window, in metres.
#' @param block Side of the blocks read one at a time, in metres: bounds
#'   the memory (a 500 m block holds about 10 million points).
#' @param workers Parallel workers (forks; 1 on Windows). Each fork may copy
#'   the point cloud of a whole tile (several GB): keep 1 unless memory is
#'   ample.
#' @return A data frame in the order of `points`: `n_pts`, `n_sol`, the
#'   [LIDAR_VARIABLES] and `date_vol` (median date of the flight). `NA` rows
#'   where there is no tile or fewer than 50 points.
#' @export
lidar_metrics <- function(points, tiles = NULL, cache_dir = file.path(aef_cache_dir(), "lidarhd"),
                          half = 10, workers = 1, block = 500) {
  if (!requireNamespace("lidR", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg lidR} is required to read the LiDAR HD point cloud.")
  }
  if (inherits(points, "sf")) {
    xy <- sf::st_coordinates(sf::st_transform(points, 2154))[, 1:2, drop = FALSE]
  } else {
    xy <- cbind(points$x, points$y)
  }
  n <- nrow(xy)
  colonnes <- c("n_pts", "n_sol", LIDAR_VARIABLES)
  out <- data.frame(matrix(NA_real_, n, length(colonnes), dimnames = list(NULL, colonnes)))
  out$date_vol <- as.Date(NA)
  if (!n) return(out)
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]), coords = c("x", "y"), crs = 2154)
  if (is.null(tiles)) tiles <- lidar_tiles(pts, buffer = half)
  if (!nrow(tiles)) {
    cli::cli_alert_warning("No LiDAR HD tile over these points.")
    return(out)
  }
  dalle <- lengths(sf::st_intersects(pts, tiles)) > 0
  if (!any(dalle)) return(out)
  # Blocs de `block` metres lus un par un : la memoire reste bornee.
  bloc <- paste(floor(xy[, 1] / block), floor(xy[, 2] / block))
  bloc[!dalle] <- NA
  groupes <- split(seq_len(n), bloc)
  fichiers <- rep(NA_character_, nrow(tiles))
  cli::cli_progress_bar("LiDAR HD metrics", total = length(groupes))
  for (ici in groupes) {
    bb <- c(min(xy[ici, 1]) - half, min(xy[ici, 2]) - half,
            max(xy[ici, 1]) + half, max(xy[ici, 2]) + half)
    voisines <- which(lengths(sf::st_intersects(tiles, .boite(bb))) > 0)
    manque <- voisines[is.na(fichiers[voisines])]
    if (length(manque)) fichiers[manque] <- lidar_download(tiles[manque, ], cache_dir)
    P <- .lire_nuage(fichiers[voisines], bb + c(-1, -1, 1, 1))
    res <- .metriques_points(P, xy[ici, , drop = FALSE], half, workers)
    out[ici, colonnes] <- res$m
    out$date_vol[ici] <- res$date
    rm(P, res)
    gc(verbose = FALSE)
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  out
}

# Points classes 1 a 5 des fichiers, dans la boite bb (xmin, ymin, xmax, ymax).
.lire_nuage <- function(fichiers, bb) {
  op <- options(lidR.progress = FALSE)
  on.exit(options(op))
  filtre <- sprintf("-keep_class 1 2 3 4 5 -inside %.2f %.2f %.2f %.2f", bb[1], bb[2], bb[3], bb[4])
  morceaux <- lapply(fichiers, function(f) {
    las <- suppressWarnings(lidR::readLAS(f, select = "xyzicrnat", filter = filtre))
    d <- las@data
    list(X = d$X, Y = d$Y, Z = d$Z, i = as.integer(d$Intensity), c = as.integer(d$Classification),
         rn = as.integer(d$ReturnNumber), nr = as.integer(d$NumberOfReturns),
         a = as.numeric(d$ScanAngle %||% d$ScanAngleRank), t = d$gpstime)
  })
  stats::setNames(lapply(names(morceaux[[1]]), function(v) unlist(lapply(morceaux, `[[`, v))),
                  names(morceaux[[1]]))
}

# Metriques de chaque point de xy : index des points du nuage par cellules
# de `half` metres, puis fenetre exacte.
.metriques_points <- function(P, xy, half, workers) {
  vide <- list(m = matrix(NA_real_, nrow(xy), 2L + length(LIDAR_VARIABLES)),
               date = rep(as.Date(NA), nrow(xy)))
  if (!length(P$X)) return(vide)
  x0 <- min(P$X); y0 <- min(P$Y)
  cx <- floor((P$X - x0) / half); cy <- floor((P$Y - y0) / half)
  ny <- max(cy) + 1
  cle <- cx * ny + cy
  nx <- max(cx) + 1
  o <- order(cle)
  cle <- cle[o]
  P <- lapply(P, `[`, o)
  # Table d'acces direct : premiere et derniere ligne de chaque cellule.
  r <- rle(cle)
  deb <- fin <- integer(nx * ny)
  fin[r$values + 1] <- cumsum(r$lengths)
  deb[r$values + 1] <- fin[r$values + 1] - r$lengths + 1L
  rm(cle, r)
  un <- function(k) {
    gx <- floor((xy[k, 1] + c(-half, half) - x0) / half)
    gy <- floor((xy[k, 2] + c(-half, half) - y0) / half)
    gx <- pmin(pmax(gx, 0), nx - 1)
    gy <- pmin(pmax(gy, 0), ny - 1)
    cles <- as.vector(outer(seq(gx[1], gx[2]) * ny, seq(gy[1], gy[2]), `+`)) + 1
    a <- deb[cles]; b <- fin[cles]
    plein <- b > 0
    idx <- unlist(mapply(seq.int, a[plein], b[plein], SIMPLIFY = FALSE), use.names = FALSE)
    if (length(idx) < 50) return(NULL)
    .lidar_metriques(lapply(P, `[`, idx), xy[k, 1], xy[k, 2], half)
  }
  k <- seq_len(nrow(xy))
  res <- if (workers > 1 && .Platform$OS.type == "unix") {
    parallel::mclapply(k, un, mc.cores = workers)
  } else {
    lapply(k, un)
  }
  for (j in k) if (!is.null(res[[j]])) {
    vide$m[j, ] <- res[[j]]$m
    vide$date[j] <- res[[j]]$date
  }
  vide
}

.q7 <- function(v, p) unname(stats::quantile(v, p, type = 7, names = FALSE))
.sdp <- function(v) sqrt(mean((v - mean(v))^2))

# Metriques d'une fenetre : meme calcul que le jeu d'apprentissage national
# (percentiles lineaires, ecarts-types de population).
.lidar_metriques <- function(P, x0, y0, half = 10) {
  g <- abs(P$X - x0) <= half & abs(P$Y - y0) <= half
  if (sum(g) < 50) return(NULL)
  x <- P$X[g]; y <- P$Y[g]; z <- P$Z[g]; it <- P$i[g]
  rn <- P$rn[g]; nr <- P$nr[g]; sol <- P$c[g] == 2L
  if (sum(sol) >= 10) {
    co <- qr.solve(cbind(1, x[sol] - x0, y[sol] - y0), z[sol])
    hn <- z - (co[1] + co[2] * (x - x0) + co[3] * (y - y0))
  } else {
    hn <- z - .q7(z, 0.01)
  }
  prem <- rn == 1L
  veg <- !sol & hn > 2
  hv <- hn[veg]
  i_sol <- if (sum(sol) >= 5) stats::median(it[sol]) else NA_real_
  ic <- it[prem & veg]
  i_can <- if (length(ic) >= 5) stats::median(ic) else NA_real_
  dern <- rn == nr & veg
  haut <- if (length(hv) >= 20) veg & hn > .q7(hv, 0.75) else veg
  h <- pmin(pmax(hn, -1), 100)
  prof <- tabulate(findInterval(h, c(0.5, 2, 5, 10, 20)) + 1L, 6) / length(h)
  qq <- if (length(hv) >= 5) .q7(hv, c(0.25, 0.5, 0.75, 0.95)) else rep(NA_real_, 4)
  rel <- function(v) if (!is.na(i_sol) && i_sol > 0) v / i_sol else NA_real_
  m <- c(
    sum(g), sum(sol), mean(sol),
    if (any(prem)) c(mean(hn[prem] > 2), mean(hn[prem] > 5)) else c(NA, NA),
    qq, if (length(hv) >= 5) .sdp(hv) else NA,
    prof,
    if (any(prem)) c(mean(nr[prem] > 1), mean(nr[prem])) else c(NA, NA),
    i_sol, i_can, rel(i_can),
    if (length(ic) >= 5 && mean(ic) > 0) .sdp(ic) / mean(ic) else NA,
    if (sum(dern) >= 5) rel(stats::median(it[dern])) else NA,
    if (sum(haut) >= 5) rel(stats::median(it[haut])) else NA,
    mean(abs(P$a[g]))
  )
  # Temps GPS ajuste : secondes depuis le 6 janvier 1980, moins 1e9.
  date <- if (length(P$t)) as.Date(as.POSIXct(stats::median(P$t[g]) + 1e9, origin = "1980-01-06", tz = "UTC")) else as.Date(NA)
  list(m = m, date = date)
}

#' Species model stacked with LiDAR HD
#'
#' The point cloud only describes part of the training points. A second
#' random forest therefore learns from the out-of-bag probabilities of the
#' AlphaEarth model (trained on all the points) and the [LIDAR_VARIABLES] of
#' the points that have them. Pixels without LiDAR keep the AlphaEarth
#' prediction. The second forest learns from the random forest alone: the
#' neural networks of `model`, if any, have no out-of-bag prediction and only
#' serve for the pixels without LiDAR.
#'
#' @param model An [aef_species_model()] trained on `data` with every row
#'   (`max_per_forest = Inf`), so that each row has an out-of-bag probability.
#' @param data The training data of `model`, with `patch_id`.
#' @param lidar Data frame with `patch_id` and the [LIDAR_VARIABLES].
#' @param trees Number of trees.
#' @param seed Random seed.
#' @return An `aef_lidar_model`: `base` (the AlphaEarth model), `model`
#'   (ranger), `lidar_features`, `classes`, `conifer`, `n` (LiDAR rows per
#'   class) and `dates` (range of flight dates of the training points).
#' @export
aef_lidar_model <- function(model, data, lidar, trees = 500, seed = 1) {
  if (!inherits(model, "aef_species_model")) {
    cli::cli_abort("{.arg model} must come from {.fn aef_species_model}.")
  }
  if (is.null(model$ids)) {
    cli::cli_abort("{.arg model} does not record its rows: train it again with {.arg data} holding {.field patch_id}.")
  }
  if (inherits(data, "sf")) data <- sf::st_drop_geometry(data)
  manque <- setdiff(c("patch_id", LIDAR_VARIABLES), names(lidar))
  if (length(manque)) cli::cli_abort("Missing from {.arg lidar}: {.val {manque}}.")
  lidar <- lidar[stats::complete.cases(lidar[, LIDAR_VARIABLES]), , drop = FALSE]
  k <- match(lidar$patch_id, model$ids)
  lidar <- lidar[!is.na(k), , drop = FALSE]
  k <- k[!is.na(k)]
  if (nrow(lidar) < 100) cli::cli_abort("Too few training points with LiDAR ({nrow(lidar)}).")
  oob <- model$model$predictions[k, , drop = FALSE]
  P <- .colonnes_probas(oob, model$classes)
  ok <- stats::complete.cases(P)
  lignes <- match(lidar$patch_id, data$patch_id)
  y <- factor(as.character(data$class[lignes]), levels = model$classes)
  foret <- if ("forest" %in% names(data)) as.character(data$forest[lignes]) else rep("", length(y))
  x <- cbind(P, lidar[, LIDAR_VARIABLES])[ok, , drop = FALSE]
  y <- y[ok]; foret <- foret[ok]
  m <- ranger::ranger(x = x, y = droplevels(y), num.trees = trees, probability = TRUE,
                      importance = "impurity", case.weights = .poids(y, foret), seed = seed)
  dates <- if ("date_vol" %in% names(lidar)) range(as.Date(lidar$date_vol[ok]), na.rm = TRUE) else NULL
  structure(list(
    base = model, model = m, lidar_features = LIDAR_VARIABLES,
    classes = model$classes, conifer = model$conifer,
    n = as.vector(table(y)), dates = dates
  ), class = "aef_lidar_model")
}

#' @export
print.aef_lidar_model <- function(x, ...) {
  cat("<aef_lidar_model> AlphaEarth model stacked with", length(x$lidar_features),
      "LiDAR HD metrics,", sum(x$n), "training points with LiDAR\n")
  print(x$base)
  invisible(x)
}

# Probabilites AlphaEarth en colonnes nommees p_1, p_2... dans l'ordre des classes.
.colonnes_probas <- function(p, classes) {
  out <- matrix(0, nrow(p), length(classes))
  out[, match(colnames(p), classes)] <- p
  colnames(out) <- paste0("p_", seq_along(classes))
  as.data.frame(out)
}

# Probabilites du modele empile pour des lignes avec embeddings et LiDAR.
.probas_lidar <- function(model, x) {
  p1 <- .colonnes_probas(.probas(model$base, x, networks = FALSE), model$classes)
  p <- stats::predict(model$model, cbind(p1, x[, model$lidar_features, drop = FALSE]))$predictions
  p <- matrix(p, nrow = nrow(x), dimnames = list(NULL, colnames(p)))
  out <- matrix(0, nrow(x), length(model$classes), dimnames = list(NULL, model$classes))
  out[, colnames(p)] <- p
  out
}

#' Cross-validated gain of LiDAR HD
#'
#' Cross-validation by forest (training squares of the national set) on the
#' points that have LiDAR: the AlphaEarth model learns from all the training
#' rows of each fold, the stacked model from its out-of-bag probabilities and
#' the LiDAR metrics, as in [aef_lidar_model()]. Both are scored on the same
#' test points; the gain interval resamples forests.
#'
#' @param data Training data: `patch_id`, `class`, `conifer`, `forest`, the
#'   `A00`... predictors.
#' @param lidar See [aef_lidar_model()].
#' @param folds Number of folds.
#' @param max_per_forest Maximum training rows per forest without LiDAR; all
#'   the rows with LiDAR are kept.
#' @param trees,bootstrap,seed See [aef_rf_benchmark()].
#' @return A list: `summary` (one row per model: `bacc` with its interval and
#'   `oa`), `gain` (balanced accuracy gain with its 95 % interval), `by_class`
#'   and `predictions`.
#' @export
aef_lidar_benchmark <- function(data, lidar, folds = 5, max_per_forest = 200,
                                trees = 500, bootstrap = 500, seed = 1) {
  if (!requireNamespace("ranger", quietly = TRUE)) cli::cli_abort("Package {.pkg ranger} is required.")
  if (inherits(data, "sf")) data <- sf::st_drop_geometry(data)
  A <- .dimensions(names(data))
  data <- data[stats::complete.cases(data[, c("class", "forest", A)]), , drop = FALSE]
  data$class <- droplevels(as.factor(data$class))
  K <- levels(data$class)
  lidar <- lidar[stats::complete.cases(lidar[, LIDAR_VARIABLES]), , drop = FALSE]
  L <- lidar[match(data$patch_id, lidar$patch_id), LIDAR_VARIABLES, drop = FALSE]
  an <- stats::complete.cases(L)
  if (sum(an) < 200) cli::cli_abort("Too few training points with LiDAR ({sum(an)}).")
  set.seed(seed)
  pli <- .plis_par_foret(data$class, data$forest, folds)
  classe <- function(p) factor(colnames(p)[max.col(p, "first")], levels = K)
  sorties <- list()
  for (k in sort(unique(pli))) {
    te <- which(pli == k & an)
    tr <- which(pli != k)
    trn <- tr[an[tr]]
    i1 <- c(trn, .plafonner(tr[!an[tr]], data$forest, max_per_forest))
    y1 <- droplevels(data$class[i1])
    m1 <- ranger::ranger(x = data[i1, A], y = y1, num.trees = trees, probability = TRUE,
                         case.weights = .poids(y1, data$forest[i1]), seed = seed)
    p1 <- .colonnes_probas(stats::predict(m1, data[te, A])$predictions, K)
    oob <- .colonnes_probas(m1$predictions[match(trn, i1), , drop = FALSE], K)
    ok <- stats::complete.cases(oob)
    y2 <- droplevels(data$class[trn][ok])
    m2 <- ranger::ranger(x = cbind(oob, L[trn, ])[ok, ], y = y2, num.trees = trees,
                         probability = TRUE, case.weights = .poids(y2, data$forest[trn][ok]), seed = seed)
    p2 <- stats::predict(m2, cbind(p1, L[te, ]))$predictions
    p1m <- as.matrix(p1); colnames(p1m) <- K
    p2m <- matrix(0, length(te), length(K), dimnames = list(NULL, K)); p2m[, colnames(p2)] <- p2
    for (v in list(list("AlphaEarth", p1m), list("AlphaEarth + LiDAR", p2m))) {
      sorties[[length(sorties) + 1L]] <- data.frame(
        model = v[[1]], patch_id = data$patch_id[te], forest = data$forest[te],
        truth = data$class[te], predicted = classe(v[[2]]))
    }
  }
  pred <- do.call(rbind, sorties)
  parties <- split(pred, factor(pred$model, levels = c("AlphaEarth", "AlphaEarth + LiDAR")))
  resume <- do.call(rbind, lapply(parties, function(d) {
    m <- .scores(d$truth, d$predicted)
    ic <- .ic_bacc(d, bootstrap)
    data.frame(model = d$model[1], n_patches = nrow(d), n_forests = length(unique(d$forest)),
               oa = mean(d$truth == d$predicted), bacc = mean(m$recall),
               bacc_low = ic[1], bacc_high = ic[2])
  }))
  classes <- do.call(rbind, lapply(parties, function(d) cbind(model = d$model[1], .scores(d$truth, d$predicted))))
  # Gain apparie : memes points, tirage des forets avec remise.
  a <- parties[[1]]; b <- parties[[2]]
  ba <- function(t, q) mean(tapply(t == q, t, mean), na.rm = TRUE)
  idx <- split(seq_len(nrow(a)), a$forest)
  g <- if (bootstrap > 0) replicate(bootstrap, {
    s <- unlist(idx[sample.int(length(idx), replace = TRUE)], use.names = FALSE)
    ba(b$truth[s], b$predicted[s]) - ba(a$truth[s], a$predicted[s])
  }) else NA_real_
  gain <- data.frame(gain = resume$bacc[2] - resume$bacc[1],
                     gain_low = unname(stats::quantile(g, 0.025, na.rm = TRUE)),
                     gain_high = unname(stats::quantile(g, 0.975, na.rm = TRUE)))
  rownames(resume) <- rownames(classes) <- NULL
  list(summary = resume, gain = gain, by_class = classes, predictions = pred)
}
