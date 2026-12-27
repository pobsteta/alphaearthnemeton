# Dimensions AlphaEarth d'un jeu : `A00_2020`... (plusieurs annees) si elles
# existent, sinon `A00`... (une annee).
.dimensions <- function(noms) {
  multi <- grep("^A[0-9]{2}_[0-9]{4}$", noms, value = TRUE)
  if (length(multi)) multi else grep("^A[0-9]{2}$", noms, value = TRUE)
}

# Annees des dimensions `A00_2020`... ; vide pour un modele d'une annee.
.annees_dimensions <- function(features) {
  sort(unique(as.integer(sub("^A[0-9]{2}_", "", grep("_[0-9]{4}$", features, value = TRUE)))))
}

#' Join the embeddings of several years
#'
#' Puts the embeddings of the same samples side by side, one group of columns
#' per year (`A00_2020`... `A63_2024`): the model sees how each pixel changes
#' from year to year, which the mean of the years hides. Samples missing from
#' one of the years are dropped.
#'
#' @param tables List of data frames named by year, each with `patch_id` and
#'   the `A00`... dimensions, such as the `embeddings_<year>.rds` tables of
#'   `reference_bdforet_nationale.R` or `reference_rf_pureforest.R`.
#' @return The other columns of the first table, followed by the dimensions of
#'   every year. [aef_species_model()], [aef_rf_benchmark()] and
#'   [aef_predict_species()] use them as they are.
#' @export
aef_bind_years <- function(tables) {
  ans <- suppressWarnings(as.integer(names(tables)))
  if (length(tables) < 2L || length(ans) != length(tables) || anyNA(ans) || anyDuplicated(ans)) {
    cli::cli_abort("{.arg tables} must be a list of at least two tables, named by year.")
  }
  tables <- tables[order(ans)]
  ans <- sort(ans)
  for (t in tables) {
    if (!"patch_id" %in% names(t) || !any(grepl("^A[0-9]{2}$", names(t)))) {
      cli::cli_abort("Every table needs {.field patch_id} and the {.field A00}... dimensions.")
    }
    if (anyDuplicated(t$patch_id)) cli::cli_abort("Duplicated {.field patch_id}.")
  }
  ids <- Reduce(intersect, lapply(tables, function(t) as.character(t$patch_id)))
  if (!length(ids)) cli::cli_abort("No sample is common to all the years.")
  perdus <- nrow(tables[[1]]) - length(ids)
  if (perdus > 0) cli::cli_alert_info("{perdus} sample{?s} missing from one of the years dropped.")
  lignes <- function(t) t[match(ids, as.character(t$patch_id)), , drop = FALSE]
  base <- lignes(tables[[1]])
  if ("class" %in% names(base)) {
    for (t in tables[-1]) {
      if ("class" %in% names(t) && !identical(as.character(lignes(t)$class), as.character(base$class))) {
        cli::cli_abort("The years do not give the same class to the same samples.")
      }
    }
  }
  dims <- lapply(seq_along(tables), function(i) {
    t <- lignes(tables[[i]])
    a <- grep("^A[0-9]{2}$", names(t), value = TRUE)
    stats::setNames(t[a], paste0(a, "_", ans[i]))
  })
  reste <- base[!grepl("^A[0-9]{2}$", names(base))]
  out <- do.call(cbind, c(list(reste), dims))
  rownames(out) <- NULL
  out
}

# Reseau a une couche cachee (ReLU, softmax), en R pur : descente de gradient
# Adam sur un tirage equilibre par essence et par foret.
.reseau <- function(x, y, poids, seed, hidden = 128L, epochs = 12L, batch = 512L,
                    decay = 1e-2, rate = 1e-3, max_rows = 80000L) {
  y <- droplevels(factor(y))
  set.seed(seed)
  i <- sample.int(nrow(x), min(max_rows, max(nrow(x), 10L * batch)), replace = TRUE, prob = poids)
  x <- as.matrix(x)[i, , drop = FALSE]
  centre <- colMeans(x)
  echelle <- apply(x, 2, stats::sd)
  echelle[!is.finite(echelle) | echelle == 0] <- 1
  x <- sweep(sweep(x, 2, centre), 2, echelle, `/`)
  k <- nlevels(y)
  cible <- matrix(0, nrow(x), k)
  cible[cbind(seq_len(nrow(x)), as.integer(y)[i])] <- 1
  uniforme <- function(a, b) matrix(stats::runif(a * b, -1, 1) * sqrt(6 / (a + b)), a, b)
  p <- list(W1 = uniforme(ncol(x), hidden), b1 = numeric(hidden),
            W2 = uniforme(hidden, k), b2 = numeric(k))
  m <- v <- lapply(p, function(z) z * 0)
  pas <- 0L
  for (e in seq_len(epochs)) {
    ordre <- sample.int(nrow(x))
    for (debut in seq(1L, nrow(x), by = batch)) {
      j <- ordre[debut:min(debut + batch - 1L, nrow(x))]
      n <- length(j)
      xb <- x[j, , drop = FALSE]
      h <- xb %*% p$W1 + rep(p$b1, each = n)
      actif <- h > 0
      h <- h * actif
      d2 <- (.softmax(h %*% p$W2 + rep(p$b2, each = n)) - cible[j, , drop = FALSE]) / n
      d1 <- tcrossprod(d2, p$W2) * actif
      g <- list(W1 = crossprod(xb, d1) + decay / n * p$W1, b1 = colSums(d1),
                W2 = crossprod(h, d2) + decay / n * p$W2, b2 = colSums(d2))
      pas <- pas + 1L
      for (q in names(p)) {
        m[[q]] <- 0.9 * m[[q]] + 0.1 * g[[q]]
        v[[q]] <- 0.999 * v[[q]] + 0.001 * g[[q]]^2
        p[[q]] <- p[[q]] - rate * (m[[q]] / (1 - 0.9^pas)) / (sqrt(v[[q]] / (1 - 0.999^pas)) + 1e-8)
      }
    }
  }
  c(p, list(centre = centre, echelle = echelle, classes = levels(y)))
}

.softmax <- function(z) {
  z <- exp(z - z[cbind(seq_len(nrow(z)), max.col(z, "first"))])
  z / rowSums(z)
}

.predire_reseau <- function(r, x) {
  x <- sweep(sweep(as.matrix(x), 2, r$centre), 2, r$echelle, `/`)
  h <- pmax(x %*% r$W1 + rep(r$b1, each = nrow(x)), 0)
  p <- .softmax(h %*% r$W2 + rep(r$b2, each = nrow(x)))
  dimnames(p) <- list(NULL, r$classes)
  p
}

# `n` reseaux de graines differentes ; liste vide si n = 0.
.reseaux <- function(x, y, foret, n, seed) {
  if (length(n) != 1L || is.na(n) || n < 0) cli::cli_abort("{.arg networks} must be 0 or a positive number.")
  if (n < 1) return(list())
  w <- .poids(y, foret)
  lapply(seq_len(n), function(s) .reseau(x, y, w, seed = seed + s - 1L))
}

# Moyenne des probabilites des reseaux, une colonne par classe.
.probas_reseaux <- function(reseaux, x, classes) {
  out <- matrix(0, nrow(x), length(classes), dimnames = list(NULL, classes))
  for (r in reseaux) {
    p <- .predire_reseau(r, x)
    out[, colnames(p)] <- out[, colnames(p)] + p / length(reseaux)
  }
  out
}
