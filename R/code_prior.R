#' Prior of the species from the BD Foret V2 code of the pixel
#'
#' Learns, from training points that carry both a species label and the BD
#' Foret V2 code of their location (the BD Foret v3 points of
#' `reference_bdforet_v3.R`, column `code_v2`), how much each V2 code makes
#' each species more or less likely: the ratio P(species | code) / P(species),
#' smoothed towards 1 for rare codes, then softened by the power `alpha`.
#' [aef_predict_species()] multiplies the probabilities of each pixel by the
#' row of its V2 code. It is the only prior for species that BD Foret V2 does
#' not map: birch and willow are mostly in the codes `FF1-49-49` (other pure
#' broadleaves) and `FF1-00-00` (mixed broadleaves).
#'
#' @param data Training table with `class` and the column `column`.
#' @param classes Classes of the model (`model$classes`); classes without
#'   training point get a weight of 1.
#' @param column Column of the BD Foret V2 codes.
#' @param alpha Power of the ratio: 0.5 by default, 0 for none.
#' @param smooth Weight, in points, of the overall share of each species in
#'   the share within a code.
#' @return An object of class `aef_code_prior`: `weights` (matrix, one row per
#'   V2 code, one column per class), `classes`, `alpha` and `points`.
#' @export
aef_code_prior <- function(data, classes = NULL, column = "code_v2", alpha = 0.5, smooth = 20) {
  if (!all(c("class", column) %in% names(data))) {
    cli::cli_abort("{.arg data} needs the columns {.field class} and {.field {column}}.")
  }
  code <- toupper(trimws(as.character(data[[column]])))
  cl <- as.character(data$class)
  if (is.null(classes)) classes <- sort(unique(cl))
  ok <- !is.na(code) & nzchar(code) & cl %in% classes
  if (!any(ok)) cli::cli_abort("No training point with a {.field {column}} code.")
  tab <- table(factor(code[ok]), factor(cl[ok], levels = classes))
  n <- matrix(as.numeric(tab), nrow(tab), dimnames = dimnames(tab))
  pc <- pmax(colSums(n) / sum(n), 1e-3)
  r <- sweep(n + smooth * rep(pc, each = nrow(n)), 1, rowSums(n) + smooth, "/")
  r <- sweep(r, 2, pc, "/")^alpha
  r[, colSums(n) == 0] <- 1
  structure(list(weights = r, classes = classes, alpha = alpha, points = sum(ok)),
            class = "aef_code_prior")
}

#' @export
print.aef_code_prior <- function(x, ...) {
  cat(sprintf("<aef_code_prior> %d BD Foret V2 codes x %d classes, alpha %.2f, %d points\n",
              nrow(x$weights), ncol(x$weights), x$alpha, x$points))
  invisible(x)
}

# Poids par pixel : ligne du code V2 (1 pour un code inconnu ou absent).
.poids_code <- function(code_prior, index, classes) {
  w <- matrix(1, length(index), length(classes), dimnames = list(NULL, classes))
  if (is.null(code_prior)) return(w)
  k <- intersect(classes, colnames(code_prior$weights))
  ok <- !is.na(index) & index > 0
  w[ok, k] <- code_prior$weights[index[ok], k, drop = FALSE]
  w
}

# Raster des codes V2 (numero de ligne de la table, 0 hors table) sur la grille.
.raster_codes <- function(forest, grille, code_prior) {
  forest <- sf::st_as_sf(forest)
  col <- names(forest)[tolower(names(forest)) == "code_tfv"]
  if (!length(col)) cli::cli_abort("{.arg forest} needs a {.field code_tfv} column for {.arg code_prior}.")
  k <- match(toupper(trimws(as.character(forest[[col[1]]]))), rownames(code_prior$weights))
  k[is.na(k)] <- 0L
  v <- terra::vect(sf::st_transform(forest, terra::crs(grille)))
  v$k <- k
  r <- terra::rasterize(v, grille[[1]], field = "k")
  r <- terra::classify(r, cbind(NA, 0))
  names(r) <- "code_v2_pixel"
  r
}
