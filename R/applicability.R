#' Area of applicability of a species model
#'
#' Tells where a map asks the model about embeddings unlike those it learnt,
#' with the method of Meyer and Pebesma (2021) and of the CAST package. The
#' predictors are standardised and multiplied by their importance in the
#' random forest. The dissimilarity index (DI) of a point is the distance to
#' its nearest training point divided by the mean distance between training
#' points. The threshold is the upper whisker (third quartile + 1.5
#' interquartile range, at most the maximum) of the DI of the training points
#' themselves, each compared only with the points of the other forests
#' (spatial blocks). Beyond it, the validation scores say nothing about the
#' prediction. The local point density (LPD) counts the training points
#' closer than the threshold.
#'
#' The index sees unusual embeddings, not errors: a pixel inside the area can
#' be wrong, and species the model never learnt may well fall inside. Read it
#' beside the confidence, not instead of it.
#'
#' @param model An [aef_species_model()].
#' @param data Training table of the model: `class`, the predictors and,
#'   if possible, `forest`.
#' @param points Reference points, drawn with the same weights as the
#'   training (each class, then each forest within its class).
#' @param weighted Multiply the predictors by their importance?
#' @param seed Random seed.
#' @return An `aef_applicability` object: `threshold`, `train_di` and what
#'   [aef_applicability_map()] needs.
#' @references Meyer, H. and Pebesma, E. (2021). Predicting into unknown
#'   space? Estimating the area of applicability of spatial prediction models.
#'   *Methods in Ecology and Evolution*, 12, 1620-1633.
#' @export
aef_applicability <- function(model, data, points = 5000, weighted = TRUE, seed = 1) {
  if (inherits(model, "aef_lidar_model")) model <- model$base
  if (!inherits(model, "aef_species_model")) {
    cli::cli_abort("{.arg model} must come from {.fn aef_species_model}.")
  }
  if (inherits(data, "sf")) data <- sf::st_drop_geometry(data)
  manque <- setdiff(c("class", model$features), names(data))
  if (length(manque)) cli::cli_abort("Missing predictors or columns: {.val {manque}}.")
  data <- data[stats::complete.cases(data[, c("class", model$features)]), , drop = FALSE]
  groupe <- if ("forest" %in% names(data)) as.character(data$forest) else as.character(seq_len(nrow(data)))
  if (length(unique(groupe)) < 2) cli::cli_abort("At least two forests are needed.")
  if (nrow(data) > points) {
    set.seed(seed)
    i <- sample.int(nrow(data), points, prob = .poids(data$class, groupe))
    data <- data[i, , drop = FALSE]
    groupe <- groupe[i]
  }
  x <- as.matrix(data[, model$features, drop = FALSE])
  centre <- colMeans(x)
  echelle <- apply(x, 2, stats::sd)
  poids <- if (weighted) pmax(model$model$variable.importance[model$features], 0) else rep(1, ncol(x))
  poids <- unname(poids / mean(poids))
  # Une dimension constante ne separe rien.
  facteur <- ifelse(is.finite(echelle) & echelle > 0, poids / echelle, 0)
  x <- .mettre_a_l_echelle(x, centre, facteur)

  d <- .par_lots(nrow(x), function(j) {
    e <- .distances(x[j, , drop = FALSE], x)
    e[cbind(seq_along(j), j)] <- NA
    somme <- rowSums(e, na.rm = TRUE)
    e[outer(groupe[j], groupe, `==`)] <- Inf
    cbind(somme / (nrow(x) - 1), .minimum(e))
  })
  moyenne <- mean(d[, 1])
  di <- d[, 2] / moyenne
  di <- di[is.finite(di)]
  q <- stats::quantile(di, c(0.25, 0.75), names = FALSE)
  structure(list(reference = x, centre = centre, facteur = facteur, features = model$features,
                 years = model$years, mean_distance = moyenne, train_di = di,
                 threshold = min(q[2] + 1.5 * (q[2] - q[1]), max(di))),
            class = "aef_applicability")
}

#' @export
print.aef_applicability <- function(x, ...) {
  cat(sprintf("<aef_applicability> %d reference points, %d predictors, DI threshold %.3f (%.1f %% of the training beyond)\n",
              nrow(x$reference), length(x$features), x$threshold, 100 * mean(x$train_di > x$threshold)))
  invisible(x)
}

#' Map of the area of applicability
#'
#' @param applicability An [aef_applicability()].
#' @param map A map from [aef_predict_species()]: its classified pixels are
#'   the ones assessed, on its grid.
#' @param aoi,year,cache_dir,index The values given to
#'   [aef_predict_species()]; the embeddings are read again from the cache.
#' @return A SpatRaster with three layers: `di` (dissimilarity index), `lpd`
#'   (training points closer than the threshold) and `aoa` (1 inside the area
#'   of applicability, 0 outside).
#' @export
aef_applicability_map <- function(applicability, map, aoi, year,
                                  cache_dir = aef_cache_dir(), index = NULL) {
  if (!inherits(applicability, "aef_applicability")) {
    cli::cli_abort("{.arg applicability} must come from {.fn aef_applicability}.")
  }
  emb <- .embeddings_modele(applicability, aoi, year, terra::crs(map), cache_dir, index)
  if (!terra::compareGeom(emb, map, stopOnError = FALSE)) {
    cli::cli_abort("{.arg map} is not on the grid of the embeddings of {.arg aoi}.")
  }
  vus <- which(!is.na(terra::values(map[["class"]], mat = FALSE)))
  if (!length(vus)) cli::cli_abort("No classified pixel in {.arg map}.")
  emb <- emb[[applicability$features]]
  # Lecture par blocs de lignes : l'extraction par cellule est tres lente sur
  # les centaines de bandes d'un modele a plusieurs annees.
  nc <- terra::ncol(emb)
  lignes <- max(1L, 100000L %/% nc)
  terra::readStart(emb)
  on.exit(terra::readStop(emb), add = TRUE)
  d <- do.call(rbind, lapply(seq(1L, terra::nrow(emb), by = lignes), function(l) {
    n <- min(lignes, terra::nrow(emb) - l + 1L)
    k <- vus[vus > (l - 1) * nc & vus <= (l - 1 + n) * nc] - (l - 1) * nc
    if (!length(k)) return(NULL)
    x <- terra::readValues(emb, row = l, nrows = n, mat = TRUE)[k, , drop = FALSE]
    .par_lots(nrow(x), function(j) .dissimilarite(applicability, x[j, , drop = FALSE]))
  }))
  out <- terra::rast(map[["class"]], nlyrs = 3, vals = NA)
  v <- matrix(NA_real_, terra::ncell(map), 3)
  v[vus, ] <- cbind(d, d[, 1] <= applicability$threshold)
  terra::values(out) <- v
  names(out) <- c("di", "lpd", "aoa")
  terra::metags(out) <- c(AOA_SEUIL_DI = sprintf("%.4f", applicability$threshold),
                          AOA_POINTS = as.character(nrow(applicability$reference)),
                          ANNEE_EMBEDDINGS = as.character(year), ATTRIBUTION = aef_info()$attribution)
  out
}

# Indice de dissimilarite et densite locale de points de nouvelles lignes.
.dissimilarite <- function(a, x) {
  e <- .distances(.mettre_a_l_echelle(x, a$centre, a$facteur), a$reference) / a$mean_distance
  cbind(di = .minimum(e), lpd = rowSums(e < a$threshold))
}

.mettre_a_l_echelle <- function(x, centre, facteur) {
  unname(sweep(sweep(x, 2, centre), 2, facteur, `*`))
}

.distances <- function(a, b) {
  sqrt(pmax(outer(rowSums(a^2), rowSums(b^2), `+`) - 2 * tcrossprod(a, b), 0))
}

.minimum <- function(e) e[cbind(seq_len(nrow(e)), max.col(-e, "first"))]

# Par lots de lignes : la matrice des distances ne tient pas toujours en memoire.
.par_lots <- function(n, f, taille = 2000L) {
  do.call(rbind, lapply(split(seq_len(n), (seq_len(n) - 1L) %/% taille), f))
}
