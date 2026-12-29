# Carte des essences : modele, prediction, produits cartographiques, controle.
# Portage en R de essences_alphaearth.py (entrainer, predire, produits) et de
# verifier_carte.py.

# Une couleur par code de classe, la meme dans les GeoTIFF, les styles QGIS et
# les rapports. Les huit premieres forment une palette categorielle controlee.
.PALETTE <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17",
              "#6a4ce2", "#ec4647", "#0e3d7e", "#8a4a16", "#00695a", "#8a7a00",
              "#a3386f", "#5e5e5e", "#3c288c", "#961e1e")
.RAMPE_CONFIANCE <- c(`0` = "#cce3fd", `25` = "#84b9f3", `50` = "#338ced",
                      `75` = "#1b64be", `100` = "#0e3d7e")
.NODATA_CLASSE <- 255L

.couleur <- function(code) .PALETTE[(as.integer(code) %% length(.PALETTE)) + 1L]

#' Merge or drop classes of a training table
#'
#' @param data Data frame with `class` (factor or character) and `conifer`.
#' @param merge Named list: each element gives the classes merged into the
#'   class named by the element, e.g.
#'   `list(Pines = c("Scotch pine", "Black pine"))`. Class names are matched
#'   without regard to case.
#' @param exclude Character vector of classes to drop.
#' @return `data` with the new `class` factor: broadleaves first, then
#'   conifers, each in alphabetical order. A message lists what was done.
#' @export
aef_merge_classes <- function(data, merge = NULL, exclude = NULL) {
  if (!all(c("class", "conifer") %in% names(data))) {
    cli::cli_abort("{.arg data} needs the columns {.field class} and {.field conifer}.")
  }
  cls <- as.character(data$class)
  trouver <- function(nom) {
    k <- match(tolower(trimws(nom)), tolower(unique(cls)))
    if (anyNA(k)) {
      cli::cli_abort(c("Unknown class{?es}: {.val {nom[is.na(k)]}}.",
                       "i" = "Classes: {.val {sort(unique(cls))}}."))
    }
    unique(cls)[k]
  }
  for (n in trouver(exclude)) {
    cli::cli_alert_info("Class dropped: {n} ({sum(cls == n)} row{?s})")
    garde <- cls != n
    data <- data[garde, , drop = FALSE]
    cls <- cls[garde]
  }
  if (length(merge) && (is.null(names(merge)) || any(!nzchar(names(merge))))) {
    cli::cli_abort("{.arg merge} must be a named list.")
  }
  for (nouveau in names(merge)) {
    membres <- trouver(merge[[nouveau]])
    sel <- cls %in% membres
    if (length(unique(data$conifer[sel])) > 1) {
      cli::cli_warn("{.val {nouveau}} merges broadleaves and conifers: counted as {if (data$conifer[sel][1]) 'conifer' else 'broadleaf'}.")
    }
    data$conifer[sel] <- data$conifer[sel][1]
    cls[sel] <- nouveau
    cli::cli_alert_info("Classes merged: {paste(membres, collapse = ' + ')} -> {nouveau} ({sum(sel)} row{?s})")
  }
  grp <- tapply(data$conifer, cls, function(z) z[1])
  ordre <- names(grp)[order(grp, names(grp))]
  data$class <- factor(cls, levels = ordre)
  data
}

#' Train the species model
#'
#' A probability random forest on the embedding dimensions. Each class weighs
#' the same and, when `data` has a `forest` column (annotated forest,
#' spatial block...), each forest weighs the same within its class: the many
#' near-identical patches of a large forest do not dominate.
#'
#' Evaluate the protocol with [aef_rf_benchmark()] (pass spatial blocks as
#' `forest` for labels drawn from BD Foret), then train the model to map with
#' this function on all the rows.
#'
#' @param data Data frame with `class` (factor), `conifer` (logical) and the
#'   predictors; optionally `forest`.
#' @param features Predictor names. Default: the `A00`... columns, or the
#'   `A00_2020`... columns of [aef_bind_years()] when there are any.
#' @param trees Number of trees.
#' @param max_per_forest Maximum number of rows per forest.
#' @param seed Random seed.
#' @param networks Number of small neural networks (one hidden layer of 128
#'   units, written in R) trained beside the random forest. Above 0, the
#'   probabilities are the mean of the forest and of the networks, half and
#'   half. Three are enough; the default, 0, keeps the random forest alone.
#' @return An `aef_species_model`: `model` (ranger), `networks`, `years` (of a
#'   model on several years), `features`, `classes`
#'   (the class names; the map code of a class is its position minus one),
#'   `conifer` (logical, named by class), `n` (rows per class) and `ids`
#'   (the `patch_id` of the training rows, in the order of the out-of-bag
#'   predictions of `model`, when `data` has that column).
#' @export
aef_species_model <- function(data, features = NULL, trees = 500,
                              max_per_forest = Inf, seed = 1, networks = 0) {
  if (!requireNamespace("ranger", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ranger} is required.")
  }
  if (inherits(data, "sf")) data <- sf::st_drop_geometry(data)
  if (is.null(features)) features <- .dimensions(names(data))
  manque <- setdiff(c("class", "conifer", features), names(data))
  if (length(manque) || !length(features)) {
    cli::cli_abort("Missing predictors or columns: {.val {manque}}.")
  }
  ok <- stats::complete.cases(data[, c("class", "conifer", features)])
  if (any(!ok)) cli::cli_warn("{sum(!ok)} row{?s} without data dropped.")
  data <- data[ok, , drop = FALSE]
  data$class <- droplevels(as.factor(data$class))
  if (nlevels(data$class) < 2) cli::cli_abort("At least two classes are needed.")
  if (nlevels(data$class) > 254) cli::cli_abort("At most 254 classes.")
  if (any(tapply(data$conifer, data$class, function(z) length(unique(z))) > 1)) {
    cli::cli_abort("A class is both broadleaf and conifer.")
  }
  foret <- if ("forest" %in% names(data)) as.character(data$forest) else rep("", nrow(data))

  set.seed(seed)
  if (is.finite(max_per_forest) && "forest" %in% names(data)) {
    i <- .plafonner(seq_len(nrow(data)), foret, max_per_forest)
    data <- data[i, , drop = FALSE]
    foret <- foret[i]
  }
  m <- ranger::ranger(x = data[, features, drop = FALSE], y = data$class,
                      num.trees = trees, probability = TRUE,
                      importance = "impurity",
                      case.weights = .poids(data$class, foret), seed = seed)
  structure(list(
    model = m, networks = .reseaux(data[, features, drop = FALSE], data$class, foret, networks, seed),
    years = .annees_dimensions(features), features = features, classes = levels(data$class),
    conifer = vapply(split(data$conifer, data$class), function(z) z[1], logical(1)),
    n = as.vector(table(data$class)),
    ids = if ("patch_id" %in% names(data)) as.character(data$patch_id)
  ), class = "aef_species_model")
}

#' @export
print.aef_species_model <- function(x, ...) {
  cat("<aef_species_model>", length(x$classes), "classes,",
      x$model$num.trees, "trees,",
      if (length(x$networks)) paste0(length(x$networks), " neural network(s), "),
      length(x$features), "predictors",
      if (length(x$years)) paste0("(", paste(x$years, collapse = ", "), ")"), "\n")
  print(data.frame(code = seq_along(x$classes) - 1L, class = x$classes,
                   group = ifelse(x$conifer[x$classes], "conifer", "broadleaf"),
                   n = x$n), row.names = FALSE)
  invisible(x)
}

# Foret de probabilites, par lots d'arbres : ranger recopie en C++ la foret
# qu'on lui passe, soit plusieurs Go pour le modele national d'un seul coup. La
# moyenne des lots, ponderee par leurs arbres, est celle de la foret entiere.
.predire_foret <- function(rf, x, lot = 25L) {
  predire <- function(m) {
    p <- stats::predict(m, x)$predictions
    matrix(p, nrow = nrow(x), dimnames = list(NULL, colnames(p)))
  }
  compacte <- !is.null(rf$forest$feuilles)
  n <- rf$forest$num.trees
  if (n <= lot && !compacte) return(predire(rf))
  total <- 0
  for (k in split(seq_len(n), ceiling(seq_len(n) / lot))) {
    m <- rf
    for (v in c("child.nodeIDs", "split.varIDs", "split.values")) m$forest[[v]] <- rf$forest[[v]][k]
    m$forest$terminal.class.counts <- if (compacte) {
      lapply(rf$forest$feuilles[k], .developper)
    } else rf$forest$terminal.class.counts[k]
    m$forest$feuilles <- NULL
    m$forest$num.trees <- m$num.trees <- length(k)
    total <- total + predire(m) * length(k)
  }
  total / n
}

# Les effectifs des feuilles d'une foret de probabilites sont surtout des zeros
# (1,9 Go sur 2,4 pour le modele national). Par arbre, on ne garde que les
# valeurs non nulles ; .developper() rend la liste que ranger attend, a
# l'identique.
.compacter_foret <- function(rf) {
  rf$forest$feuilles <- lapply(rf$forest$terminal.class.counts, function(t) {
    noeud <- which(lengths(t) > 0L)
    k <- length(t[[noeud[1]]])
    stopifnot(k <= 255L, all(lengths(t[noeud]) == k))
    m <- matrix(unlist(t[noeud]), nrow = k)
    nz <- which(m != 0) - 1L
    list(n = length(t), k = k, noeud = noeud, nb = as.raw(tabulate(nz %/% k + 1L, length(noeud))),
         classe = as.raw(nz %% k + 1L), valeur = m[nz + 1L])
  })
  rf$forest$terminal.class.counts <- NULL
  rf
}

.developper <- function(f) {
  t <- rep(list(numeric(0)), f$n)
  nb <- as.integer(f$nb)
  classe <- as.integer(f$classe)
  debut <- cumsum(nb) - nb
  # Les feuilles pures partagent le meme vecteur : presque rien en memoire.
  pures <- lapply(seq_len(f$k), function(i) replace(numeric(f$k), i, 1))
  pure <- nb == 1L
  pure[pure] <- f$valeur[debut[pure] + 1L] == 1
  t[f$noeud[pure]] <- pures[classe[debut[pure] + 1L]]
  for (i in which(!pure)) {
    j <- debut[i] + seq_len(nb[i])
    v <- numeric(f$k)
    v[classe[j]] <- f$valeur[j]
    t[[f$noeud[i]]] <- v
  }
  t
}

# Probabilites des seuls pixels utiles, lus par blocs de lignes : ni la zone
# masquee ni les pixels hors de la foret ne sont charges en memoire. `codes` :
# valeurs de la couche des codes V2 (ou NULL), `garde` : pixels a classer.
.classer_pixels <- function(emb, garde, codes, fonction, lignes = 64L, paquet = 200000L) {
  nc <- terra::ncol(emb)
  classe <- confiance <- rep(NA_real_, terra::ncell(emb))
  pile <- list()
  cellules <- integer()
  vider <- function() {
    if (!length(cellules)) return(invisible())
    p <- fonction(as.data.frame(do.call(rbind, pile)))
    classe[cellules] <<- p[, "class"]
    confiance[cellules] <<- p[, "confidence"]
    pile <<- list()
    cellules <<- integer()
  }
  terra::readStart(emb)
  on.exit(terra::readStop(emb))
  for (r0 in seq(1L, terra::nrow(emb), by = lignes)) {
    n <- min(lignes, terra::nrow(emb) - r0 + 1L)
    ici <- (r0 - 1L) * nc + seq_len(n * nc)
    i <- which(!is.na(garde[ici]))
    if (!length(i)) next
    v <- terra::readValues(emb, row = r0, nrows = n, mat = TRUE)[i, , drop = FALSE]
    colnames(v) <- names(emb)
    if (!is.null(codes)) v <- cbind(v, code_v2_pixel = codes[ici[i]])
    ok <- stats::complete.cases(v)
    if (!any(ok)) next
    pile[[length(pile) + 1L]] <- v[ok, , drop = FALSE]
    cellules <- c(cellules, ici[i][ok])
    if (length(cellules) >= paquet) vider()
  }
  vider()
  if (all(is.na(classe))) cli::cli_abort("No valid pixel to classify over {.arg aoi}.")
  out <- terra::rast(emb, nlyrs = 2L)
  terra::values(out) <- cbind(classe, confiance)
  names(out) <- c("class", "confidence")
  out
}

# Probabilites, une colonne par classe du modele, dans l'ordre des classes.
# Avec des reseaux : moyenne a parts egales de la foret aleatoire et des reseaux.
.probas <- function(model, x, networks = TRUE) {
  # Modele relu d'un .rds : la methode predict de ranger n'existe qu'une fois
  # son espace de noms charge.
  if (!requireNamespace("ranger", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ranger} is required.")
  }
  p <- .predire_foret(model$model, x[, model$features, drop = FALSE])
  out <- matrix(0, nrow(x), length(model$classes),
                dimnames = list(NULL, model$classes))
  out[, colnames(p)] <- p
  if (networks && length(model$networks)) {
    out <- (out + .probas_reseaux(model$networks, x[, model$features, drop = FALSE], model$classes)) / 2
  }
  out
}

#' Which embedding dimensions matter
#'
#' Three measures per dimension: the random forest impurity importance
#' (normalised to sum to 1; shared between redundant dimensions), the loss of
#' balanced accuracy when the dimension is shuffled in held-out data (`loss`,
#' and per class `loss_<class>`: low when other dimensions carry the same
#' information), and the standardised gap of each class (`gap_<class>`: mean
#' of the class minus mean of the others, in pooled standard deviations).
#'
#' @param model An [aef_species_model()].
#' @param data Rows the model did not learn: `class` and the predictors.
#' @param repeats Shuffles per dimension.
#' @param seed Random seed.
#' @return A data frame, one row per dimension, sorted by `rf`.
#' @export
aef_dimension_importance <- function(model, data, repeats = 3, seed = 1) {
  if (inherits(data, "sf")) data <- sf::st_drop_geometry(data)
  data <- data[stats::complete.cases(data[, model$features]), , drop = FALSE]
  y <- factor(as.character(data$class), levels = model$classes)
  x <- data[, model$features, drop = FALSE]
  n <- as.vector(table(y))
  juste <- function(pred) as.vector(table(factor(pred, levels = model$classes)[pred == y]))
  pred <- function(xx) model$classes[max.col(.probas(model, xx), "first")]
  sans <- juste(pred(x))
  set.seed(seed)
  perte <- t(vapply(model$features, function(f) {
    avec <- rowMeans(vapply(seq_len(repeats), function(r) {
      xp <- x
      xp[[f]] <- x[[f]][sample.int(nrow(x))]
      juste(pred(xp))
    }, numeric(length(n))))
    (sans - avec) / pmax(n, 1)
  }, numeric(length(n))))
  colnames(perte) <- model$classes

  ecart <- vapply(model$classes, function(k) {
    a <- x[y == k, , drop = FALSE]
    b <- x[y != k, , drop = FALSE]
    if (nrow(a) < 2 || nrow(b) < 2) return(rep(0, ncol(x)))
    commun <- sqrt(((nrow(a) - 1) * apply(a, 2, stats::var) +
                      (nrow(b) - 1) * apply(b, 2, stats::var)) /
                     (nrow(a) + nrow(b) - 2))
    (colMeans(a) - colMeans(b)) / ifelse(commun > 0, commun, Inf)
  }, numeric(ncol(x)))

  imp <- model$model$variable.importance[model$features]
  out <- data.frame(dimension = model$features, rf = unname(imp / sum(imp)),
                    loss = rowMeans(perte[, n > 0, drop = FALSE]))
  noms <- .nom_colonne(model$classes)
  out[paste0("loss_", noms)] <- perte
  out[paste0("gap_", noms)] <- ecart
  out <- out[order(-out$rf), ]
  rownames(out) <- NULL
  out
}

#' Regional frequency of the species
#'
#' The species model is trained with the same weight for every class, so its
#' probabilities assume equally likely species. Multiplying them by the share
#' of each species in the forest around the area, and renormalising, gives
#' back the weight of the dominant species. The share is the area of the
#' single-species polygons of BD Foret V2, smoothed so that a species absent
#' from BD Foret keeps a small chance, and softened by the power `alpha`.
#'
#' @param bdforet sf polygons of BD Foret V2 around the area, from
#'   [bdforet_fetch()].
#' @param classes Classes of the model (`model$classes`).
#' @param merge Optional named list of merged classes, as in
#'   [aef_merge_classes()].
#' @param alpha Power of the share: 1 for the full correction, 0.25 (default)
#'   divides it by four on a log scale, 0 for none.
#' @param smooth Share spread evenly over the classes before the power.
#' @param neutral Classes that BD Foret V2 does not map (for instance
#'   `"Bouleau"` and `"Saule"`, learnt from BD Foret v3): they get the
#'   geometric mean of the weights of the other classes instead of the weight
#'   of an absent species.
#' @return Named vector of weights, one per class, for the `prior` argument of
#'   [aef_predict_species()], with the attribute `area_ha` (area of each class
#'   in BD Foret).
#' @export
aef_species_prior <- function(bdforet, classes, merge = NULL, alpha = 0.25, smooth = 0.01,
                              neutral = NULL) {
  b <- sf::st_as_sf(bdforet)
  names(b)[tolower(names(b)) == "code_tfv"] <- "code_tfv"
  if (!"code_tfv" %in% names(b)) cli::cli_abort("No {.field code_tfv} column in {.arg bdforet}.")
  cl <- .classe_bdforet(b$code_tfv, if ("tfv" %in% names(b)) b$tfv else NA)$class
  for (nouveau in names(merge)) {
    cl[tolower(cl) %in% tolower(trimws(merge[[nouveau]]))] <- nouveau
  }
  k <- match(tolower(cl), tolower(classes))
  a <- as.numeric(sf::st_area(sf::st_make_valid(b))) / 1e4
  surface <- stats::setNames(numeric(length(classes)), classes)
  s <- tapply(a[!is.na(k)], k[!is.na(k)], sum)
  surface[as.integer(names(s))] <- s
  v2 <- !tolower(classes) %in% tolower(neutral)
  if (!any(v2)) cli::cli_abort("{.arg neutral} names every class.")
  part <- if (sum(surface[v2]) > 0) surface[v2] / sum(surface[v2]) else rep(1 / sum(v2), sum(v2))
  part <- (1 - smooth) * part + smooth / sum(v2)
  w <- numeric(length(classes))
  w[v2] <- part^alpha
  w[!v2] <- exp(mean(log(w[v2])))
  out <- stats::setNames(w, classes)
  attr(out, "area_ha") <- surface
  out
}

# Probabilites ponderees par la frequence regionale, renormalisees.
.ponderer <- function(p, prior) {
  if (is.null(prior)) return(p)
  q <- sweep(p, 2, prior, `*`)
  q / pmax(rowSums(q), .Machine$double.eps)
}

#' Map the species over an area
#'
#' Fetches the AlphaEarth embeddings of `year` over `aoi` with [aef_fetch()]
#' (Lambert-93, 10 m), keeps the pixels whose centre lies in `aoi` and, when
#' given, in `forest`, and classifies them.
#'
#' @param model An [aef_species_model()].
#' @param aoi sf polygons of the area to map, any CRS.
#' @param year One year. With a model trained on several years (see
#'   [aef_bind_years()]), the embeddings of all its years are read, and `year`,
#'   one of them, is the year written on the map.
#' @param forest Optional sf polygons of the forest, for instance BD Foret V2
#'   from [bdforet_fetch()].
#' @param exclude_codes Codes of the `code_tfv` column of `forest` that are
#'   not forest. Default: heath (`LA4`) and herbaceous formation (`LA6`).
#' @param crs Target CRS, see [aef_fetch()].
#' @param cache_dir,index See [aef_fetch()].
#' @param lidar_dir Cache of the LiDAR HD tiles, see [lidar_download()]; used
#'   when `model` comes from [aef_lidar_model()].
#' @param workers Parallel workers for the LiDAR metrics.
#' @param prior Optional weights of the classes from [aef_species_prior()]:
#'   the probabilities are multiplied by them and renormalised (`PRIOR` tag).
#' @param code_prior Optional [aef_code_prior()]: the probabilities of each
#'   pixel are also multiplied by the weights of its BD Foret V2 code, read
#'   in `forest` (required), and renormalised (`PRIOR_CODE_V2` tag).
#' @return A SpatRaster with two layers: `class` (categorical, code 0 for the
#'   first class) and `confidence` (highest probability, 0 to 100). The class
#'   names, groups, year and attribution are kept as metadata tags and
#'   written with the file by [aef_species_products()]. With an
#'   [aef_lidar_model()], the pixels covered by LiDAR HD are classified by
#'   the stacked model, the others by its AlphaEarth model; the `LIDAR` tag
#'   gives the share of pixels and the flight dates.
#' @export
aef_predict_species <- function(model, aoi, year, forest = NULL,
                                exclude_codes = c("LA4", "LA6"), crs = 2154,
                                cache_dir = aef_cache_dir(), index = NULL,
                                lidar_dir = file.path(aef_cache_dir(), "lidarhd"),
                                workers = 1, prior = NULL, code_prior = NULL) {
  empile <- inherits(model, "aef_lidar_model")
  if (!inherits(model, "aef_species_model") && !empile) {
    cli::cli_abort("{.arg model} must come from {.fn aef_species_model} or {.fn aef_lidar_model}.")
  }
  modele <- model
  if (empile) model <- model$base
  if (length(year) != 1L) cli::cli_abort("{.arg year} must be a single year.")
  if (!is.null(prior)) {
    if (is.null(names(prior)) || !all(model$classes %in% names(prior))) {
      cli::cli_abort("{.arg prior} must name every class of the model.")
    }
    prior <- prior[model$classes]
  }
  if (!is.null(code_prior)) {
    if (!inherits(code_prior, "aef_code_prior")) cli::cli_abort("{.arg code_prior} must come from {.fn aef_code_prior}.")
    if (is.null(forest)) cli::cli_abort("{.arg code_prior} needs {.arg forest} (BD Foret V2 with {.field code_tfv}).")
  }
  emb <- .embeddings_modele(model, aoi, year, crs, cache_dir, index)
  zone <- terra::vect(sf::st_transform(.aef_aoi_sf(aoi), terra::crs(emb)))
  garde <- terra::rasterize(zone, emb[[1]])
  masque <- "none"
  if (!is.null(forest)) {
    forest <- .foret_seule(forest, exclude_codes)
    if (!nrow(forest)) cli::cli_abort("{.arg forest} is empty once the excluded codes are removed.")
    f <- terra::rasterize(terra::vect(sf::st_transform(forest, terra::crs(emb))), emb[[1]])
    garde <- terra::mask(garde, f)
    masque <- sprintf("BD Foret V2 (IGN), excluded codes: %s",
                      if (length(exclude_codes)) paste(exclude_codes, collapse = ",") else "none")
  }
  emb <- emb[[model$features]]
  codes <- if (!is.null(code_prior)) terra::mask(.raster_codes(forest, emb, code_prior), garde)
  out <- .classer_pixels(emb, terra::values(garde, mat = FALSE),
                         if (!is.null(codes)) terra::values(codes, mat = FALSE), function(d) {
    p <- .probas(model, d)
    if (!is.null(code_prior)) {
      p <- p * .poids_code(code_prior, d[["code_v2_pixel"]], model$classes)
      p <- p / pmax(rowSums(p), .Machine$double.eps)
    }
    p <- .ponderer(p, prior)
    cbind(class = max.col(p, "first") - 1L,
          confidence = round(100 * apply(p, 1, max)))
  })
  if (!is.null(codes)) emb <- c(emb, codes)
  lid <- if (empile) .affiner_lidar(out, emb, modele, aoi, lidar_dir, workers, prior, code_prior)
  if (!is.null(lid)) out <- lid$carte
  out <- .etiqueter(out, model$classes, model$conifer[model$classes], year, masque)
  if (!is.null(lid)) terra::metags(out) <- c(LIDAR = lid$tag)
  if (length(model$years)) terra::metags(out) <- c(ANNEES_MODELE = paste(model$years, collapse = ", "))
  if (length(model$networks)) terra::metags(out) <- c(RESEAUX = as.character(length(model$networks)))
  if (!is.null(prior)) {
    terra::metags(out) <- c(PRIOR = paste(sprintf("%s %.3f", names(prior), prior), collapse = "; "))
  }
  if (!is.null(code_prior)) {
    terra::metags(out) <- c(PRIOR_CODE_V2 = sprintf("%d codes BD Foret V2, alpha %.2f, %d points",
                                                    nrow(code_prior$weights), code_prior$alpha, code_prior$points))
  }
  out
}

# Embeddings de la zone, avec les noms de bandes attendus par le modele.
.embeddings_modele <- function(model, aoi, year, crs, cache_dir, index) {
  if (length(model$years)) {
    if (!year %in% model$years) {
      cli::cli_abort("{.arg year} must be one of the years of the model: {.val {model$years}}.")
    }
    emb <- aef_fetch(aoi, years = model$years, crs = crs, cache_dir = cache_dir, index = index)
    emb <- terra::rast(lapply(model$years, function(a) {
      r <- emb[[as.character(a)]]
      stats::setNames(r, paste0(names(r), "_", a))
    }))
  } else {
    emb <- aef_fetch(aoi, years = year, crs = crs, cache_dir = cache_dir, index = index)
  }
  manque <- setdiff(model$features, names(emb))
  if (length(manque)) cli::cli_abort("Bands missing from the embeddings: {.val {manque}}.")
  emb
}

# Reclasse avec le modele empile les pixels couverts par le LiDAR HD.
.affiner_lidar <- function(out, emb, modele, aoi, lidar_dir, workers, prior = NULL, code_prior = NULL) {
  cellules <- which(!is.na(terra::values(out[["class"]], mat = FALSE)))
  xy <- terra::xyFromCell(out, cellules)
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]), coords = c("x", "y"),
                      crs = terra::crs(out))
  dalles <- tryCatch(lidar_tiles(aoi), error = function(e) {
    cli::cli_alert_warning("LiDAR HD metadata unavailable: {conditionMessage(e)}")
    NULL
  })
  if (is.null(dalles) || !nrow(dalles)) {
    cli::cli_alert_info("No LiDAR HD over the area: AlphaEarth model only.")
    return(list(carte = out, tag = "0 % des pixels (pas de LiDAR HD)"))
  }
  met <- lidar_metrics(pts, tiles = dalles, cache_dir = lidar_dir, workers = workers)
  ok <- stats::complete.cases(met[, modele$lidar_features])
  if (any(ok)) {
    x <- cbind(terra::extract(emb, cellules[ok])[, modele$base$features, drop = FALSE],
               met[ok, modele$lidar_features, drop = FALSE])
    p <- .probas_lidar(modele, x)
    if (!is.null(code_prior)) {
      p <- p * .poids_code(code_prior, terra::extract(emb[["code_v2_pixel"]], cellules[ok])[, 1], colnames(p))
      p <- p / pmax(rowSums(p), .Machine$double.eps)
    }
    p <- .ponderer(p, prior)
    cl <- out[["class"]]; cf <- out[["confidence"]]
    cl[cellules[ok]] <- max.col(p, "first") - 1L
    cf[cellules[ok]] <- round(100 * apply(p, 1, max))
    out <- c(cl, cf)
    names(out) <- c("class", "confidence")
  }
  d <- range(met$date_vol[ok], na.rm = TRUE)
  tag <- sprintf("%.0f %% des pixels%s", 100 * mean(ok),
                 if (any(ok)) sprintf(", vols du %s au %s", format(d[1], "%d/%m/%Y"), format(d[2], "%d/%m/%Y")) else "")
  cli::cli_alert_success("LiDAR HD: {tag}")
  list(carte = out, tag = tag)
}

# Pose les niveaux, la palette et les etiquettes d'une carte des essences.
.etiqueter <- function(carte, classes, conifer, year, masque = "none",
                       date = format(Sys.Date())) {
  codes <- seq_along(classes) - 1L
  levels(carte[["class"]]) <- data.frame(value = codes, class = classes)
  terra::coltab(carte[["class"]]) <- data.frame(value = codes, col = .couleur(codes))
  terra::metags(carte) <- c(
    ATTRIBUTION = aef_info()$attribution,
    CLASSES = .json(stats::setNames(as.list(classes), codes)),
    GROUPES = .json(stats::setNames(as.list(ifelse(conifer, "coniferes", "feuillus")), codes)),
    ANNEE_EMBEDDINGS = as.character(year),
    DATE_PREDICTION = date,
    MASQUE_FORET = masque
  )
  carte
}

# Polygones forestiers : retire les postes non forestiers (colonne code_tfv).
.foret_seule <- function(forest, exclude_codes) {
  forest <- sf::st_as_sf(forest)
  if (is.na(sf::st_crs(forest))) cli::cli_abort("{.arg forest} has no CRS.")
  col <- names(forest)[tolower(names(forest)) == "code_tfv"]
  if (length(col) && length(exclude_codes)) {
    code <- toupper(trimws(as.character(forest[[col[1]]])))
    forest <- forest[!code %in% toupper(exclude_codes), ]
  }
  forest[!sf::st_is_empty(forest), ]
}

#' Read a species map
#'
#' Reads a map written by [aef_species_products()], by
#' [aef_predict_species()] then [terra::writeRaster()], or by the Python
#' chain (`essences_<year>_*.tif`, with the `confiance_` file beside it).
#'
#' @param x Path to the class GeoTIFF, or a SpatRaster.
#' @param confidence Optional path to the confidence GeoTIFF. Default: the
#'   `confiance_` file next to `x`, when it exists.
#' @return A SpatRaster as returned by [aef_predict_species()].
#' @export
aef_read_species_map <- function(x, confidence = NULL) {
  if (inherits(x, "SpatRaster") && all(c("class", "confidence") %in% names(x))) {
    return(x)
  }
  fichier <- if (is.character(x)) x else terra::sources(x)[1]
  r <- if (is.character(x)) terra::rast(x) else x
  tags <- .tags(r)
  if (is.null(tags$CLASSES)) cli::cli_abort("{.file {fichier}} has no CLASSES tag.")
  cl <- jsonlite::fromJSON(tags$CLASSES)
  codes <- as.integer(names(cl))
  classes <- character(max(codes) + 1L)
  classes[codes + 1L] <- unlist(cl)
  gr <- if (!is.null(tags$GROUPES)) unlist(jsonlite::fromJSON(tags$GROUPES)) else NULL
  conifer <- if (is.null(gr)) codes >= 5L else gr[as.character(codes)] == "coniferes"
  carte <- r[[1]]
  if (is.null(confidence) && nzchar(fichier)) {
    voisin <- file.path(dirname(fichier), sub("^essences_", "confiance_", basename(fichier)))
    if (voisin != fichier && file.exists(voisin)) confidence <- voisin
  }
  conf <- if (is.null(confidence)) terra::init(carte, NA) else terra::rast(confidence)
  if (!terra::compareGeom(carte, conf, stopOnError = FALSE)) {
    conf <- terra::resample(conf, carte, method = "near")
  }
  conf <- terra::classify(conf, cbind(0, NA))
  carte <- c(carte, conf)
  names(carte) <- c("class", "confidence")
  carte <- terra::toMemory(carte)
  carte <- .etiqueter(carte, classes, conifer[order(codes)],
                      tags$ANNEE_EMBEDDINGS %||% NA, tags$MASQUE_FORET %||% "none",
                      tags$DATE_PREDICTION %||% format(Sys.Date()))
  for (n in intersect(c("LIDAR", "PRIOR", "PRIOR_CODE_V2"), names(tags))) {
    terra::metags(carte) <- stats::setNames(tags[[n]], n)
  }
  carte
}

#' GIS-ready species products
#'
#' From a map of [aef_predict_species()], writes in `dir`: the raw map and
#' the confidence map (GeoTIFF), a smoothed map (majority filter, then patches
#' smaller than `min_area` merged into their neighbours), the polygons of the
#' smoothed map, your parcels with their dominant species, broadleaf share,
#' mean confidence and area per species (computed on the raw map, so the
#' areas are not biased by the smoothing), a QGIS style (`.qml`) beside each
#' layer, `produits.json` and `LISEZMOI.txt`.
#'
#' @param map A map from [aef_predict_species()] or [aef_read_species_map()].
#' @param parcels sf polygons (the management units), any CRS.
#' @param dir Output directory.
#' @param window Side of the majority filter, in pixels (1: no filter).
#' @param min_area Smallest patch of the smoothed map, in hectares.
#' @return Invisibly, a list: `polygons`, `parcels` (sf) and `summary`.
#' @export
aef_species_products <- function(map, parcels, dir, window = 3, min_area = 0.5) {
  map <- aef_read_species_map(map)
  tags <- .tags(map)
  annee <- tags$ANNEE_EMBEDDINGS %||% "NA"
  lv <- terra::levels(map[["class"]])[[1]]
  classes <- stats::setNames(as.character(lv[[2]]), lv$value)
  groupes <- unlist(jsonlite::fromJSON(tags$GROUPES))
  parcels <- sf::st_transform(sf::st_as_sf(parcels), terra::crs(map))
  parcels <- parcels[!sf::st_is_empty(parcels), ]
  if (!nrow(parcels)) cli::cli_abort("{.arg parcels} is empty.")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  # Carte limitee aux parcelles, sur une grille calee sur celle de la carte.
  bb <- sf::st_bbox(parcels)
  grille <- terra::crop(terra::rast(map), terra::ext(bb[c(1, 3, 2, 4)]), snap = "out")
  grille <- terra::extend(grille, terra::ext(bb[c(1, 3, 2, 4)]), snap = "out")
  map <- terra::resample(map, grille, method = "near")
  zone <- terra::vect(parcels)
  map <- terra::mask(map, zone)
  cl <- terra::values(map[["class"]], mat = FALSE)
  conf <- terra::values(map[["confidence"]], mat = FALSE)
  valides <- !is.na(cl)
  if (!any(valides)) cli::cli_abort("No classified pixel within {.arg parcels}.")
  ha <- prod(terra::res(map)) / 1e4

  brut <- sprintf("essences_%s_l93.tif", annee)
  nom_conf <- sprintf("confiance_%s_l93.tif", annee)
  nom_lisse <- sprintf("essences_%s_lissee_l93.tif", annee)
  nom_poly <- sprintf("essences_%s_polygones.gpkg", annee)
  nom_parc <- sprintf("parcelles_essences_%s.gpkg", annee)

  base <- terra::rast(map[["class"]])
  carte <- terra::setValues(base, cl)
  .ecrire_classes(carte, file.path(dir, brut), classes, tags)
  .ecrire_confiance(terra::setValues(base, conf), file.path(dir, nom_conf))

  lisse <- .majoritaire(cl, terra::nrow(base), terra::ncol(base), window)
  px_min <- ceiling(min_area / ha)
  if (px_min > 1) {
    lisse <- terra::values(terra::sieve(terra::setValues(base, lisse), px_min,
                                        directions = 4), mat = FALSE)
    # Une tache isolee plus petite que px_min disparait au tamisage : on la garde.
    lisse[valides & is.na(lisse)] <- cl[valides & is.na(lisse)]
  }
  lisse[!valides] <- NA
  change <- mean(lisse[valides] != cl[valides])
  r_lisse <- terra::setValues(base, lisse)
  tags_lisse <- c(tags, LISSAGE = sprintf("filtre majoritaire %d x %d pixels, surface minimale %g ha",
                                          as.integer(window), as.integer(window), min_area))
  .ecrire_classes(r_lisse, file.path(dir, nom_lisse), classes, tags_lisse)

  # Polygones de la carte lissee, un par tache connexe.
  pv <- terra::disagg(terra::as.polygons(r_lisse, dissolve = TRUE, values = TRUE))
  poly <- sf::st_as_sf(pv)
  names(poly)[1] <- "class_index"
  poly$class_index <- as.integer(poly$class_index)
  idp <- terra::values(terra::rasterize(pv, base, field = seq_len(nrow(pv)) ), mat = FALSE)
  s <- !is.na(idp) & valides
  moy <- tapply(conf[s], factor(idp[s], levels = seq_len(nrow(pv))), mean)
  poly$essence <- unname(classes[as.character(poly$class_index)])
  poly$groupe <- unname(groupes[as.character(poly$class_index)])
  poly$surface_ha <- round(as.numeric(sf::st_area(poly)) / 1e4, 2)
  poly$confiance_moyenne <- round(as.vector(moy))
  poly <- poly[order(-poly$surface_ha), c("class_index", "essence", "groupe",
                                          "surface_ha", "confiance_moyenne")]
  rownames(poly) <- NULL
  sf::st_write(poly, file.path(dir, nom_poly), layer = "essences",
               delete_dsn = TRUE, quiet = TRUE)
  writeLines(.qml_vecteur(classes, "essence"), .qml(file.path(dir, nom_poly)), useBytes = TRUE)

  # Synthese par parcelle, sur la carte non lissee.
  num <- terra::values(terra::rasterize(zone, base, field = seq_len(nrow(parcels))), mat = FALSE)
  dans <- valides & !is.na(num)
  croise <- unclass(table(factor(num[dans], levels = seq_len(nrow(parcels))),
                          factor(cl[dans], levels = names(classes)))) * ha
  total <- rowSums(croise)
  vide <- total == 0
  dom <- max.col(croise, "first")
  feu <- names(groupes)[groupes == "feuillus"]
  s_conf <- tapply(conf[dans], factor(num[dans], levels = seq_len(nrow(parcels))), mean)
  synth <- data.frame(
    surface_parcelle_ha = round(as.numeric(sf::st_area(parcels)) / 1e4, 2),
    surface_classee_ha = round(total, 2),
    essence_dominante = ifelse(vide, NA, classes[dom]),
    part_dominante_pct = ifelse(vide, NA, round(100 * croise[cbind(seq_along(dom), dom)] / pmax(total, 1e-9))),
    part_feuillus_pct = ifelse(vide, NA, round(100 * rowSums(croise[, intersect(feu, colnames(croise)), drop = FALSE]) / pmax(total, 1e-9))),
    confiance_moyenne = ifelse(vide, NA, round(as.vector(s_conf)))
  )
  pres <- colnames(croise)[colSums(croise) > 0]
  for (k in pres) synth[[paste0("ha_", .nom_colonne(classes[k]))]] <- round(croise[, k], 2)
  parc <- parcels
  for (n in names(synth)) {
    parc[[if (n %in% names(parcels)) paste0(n, "_aef") else n]] <- synth[[n]]
  }
  parc <- sf::st_sf(sf::st_drop_geometry(parc), geometry = sf::st_geometry(parc))
  sf::st_write(parc, file.path(dir, nom_parc), layer = "parcelles",
               delete_dsn = TRUE, quiet = TRUE)
  champ <- if ("essence_dominante" %in% names(parcels)) "essence_dominante_aef" else "essence_dominante"
  writeLines(.qml_vecteur(classes, champ), .qml(file.path(dir, nom_parc)), useBytes = TRUE)

  resume <- list(
    annee = suppressWarnings(as.integer(annee)),
    date_prediction = tags$DATE_PREDICTION %||% NA,
    fenetre = as.integer(window), surface_min_ha = min_area,
    part_pixels_modifies_par_lissage = round(change, 4),
    surface_classee_ha = round(sum(valides) * ha, 2),
    nombre_polygones = nrow(poly), nombre_parcelles = nrow(parcels),
    fichiers = list(essences = brut, confiance = nom_conf, essences_lissee = nom_lisse,
                    polygones = nom_poly, parcelles = nom_parc)
  )
  writeLines(jsonlite::toJSON(resume, auto_unbox = TRUE, pretty = TRUE, na = "null"),
             file.path(dir, "produits.json"), useBytes = TRUE)
  writeLines(enc2utf8(c(
    sprintf("Carte des essences %s - produits cartographiques (Lambert-93, EPSG:2154, pixel de 10 m)", annee),
    "",
    sprintf("%s : essence par pixel, telle que pr\u00e9dite (255 = non class\u00e9).", brut),
    sprintf("%s : confiance du mod\u00e8le, de 0 \u00e0 100 (0 = non class\u00e9).", nom_conf),
    sprintf("%s : carte liss\u00e9e (filtre majoritaire %d x %d, taches de moins de %g ha fusionn\u00e9es).",
            nom_lisse, as.integer(window), as.integer(window), min_area),
    sprintf("%s : polygones de la carte liss\u00e9e (essence, groupe, surface_ha, confiance_moyenne).", nom_poly),
    sprintf("%s : vos parcelles avec l'essence dominante, la part de feuillus, la confiance", nom_parc),
    "  et la surface par essence (colonnes ha_...), calcul\u00e9es sur la carte non liss\u00e9e.",
    "Les fichiers .qml portent le style QGIS de la couche du m\u00eame nom et se chargent avec elle.",
    "", aef_info()$attribution, "\u00c9tiquettes et masque for\u00eat : IGN, Licence Ouverte 2.0."
  )), file.path(dir, "LISEZMOI.txt"), useBytes = TRUE)
  cli::cli_alert_success("Written in {.path {dir}}: {nrow(poly)} polygon{?s}, {nrow(parcels)} parcel{?s}; smoothing changed {round(100 * change, 1)} % of the pixels.")
  invisible(list(polygons = poly, parcels = parc, summary = resume))
}

#' Check a species map against BD Foret V2, OSO and its confidence
#'
#' @param map A map from [aef_predict_species()] or [aef_read_species_map()].
#' @param bdforet Optional sf of BD Foret V2 with a `tfv` column.
#' @param oso Optional OSO land cover map (Theia / CESBIO, 23-class
#'   nomenclature): path or SpatRaster. Resampled to the map grid (nearest).
#' @param threshold Confidence (0-100) below which a pixel is uncertain.
#' @return A list of data frames (areas in hectares): `bdforet` (TFV type x
#'   predicted species), `oso` (OSO class x predicted species), `oso_agreement`
#'   (broadleaf / conifer agreement) and `confidence` (per predicted species).
#'   Missing inputs give `NULL`.
#' @export
aef_check_species_map <- function(map, bdforet = NULL, oso = NULL, threshold = 50) {
  map <- aef_read_species_map(map)
  lv <- terra::levels(map[["class"]])[[1]]
  classes <- stats::setNames(as.character(lv[[2]]), lv$value)
  groupes <- unlist(jsonlite::fromJSON(.tags(map)$GROUPES))
  cl <- terra::values(map[["class"]], mat = FALSE)
  ok <- !is.na(cl)
  ha <- prod(terra::res(map)) / 1e4
  essence <- factor(classes[as.character(cl[ok])], levels = classes)
  croiser <- function(lignes) {
    t <- unclass(table(lignes, essence)) * ha
    t <- t[, colSums(t) > 0, drop = FALSE]
    t <- cbind(t, TOTAL = rowSums(t))
    t <- rbind(t, TOTAL = colSums(t))
    d <- data.frame(row = rownames(t), round(t, 1), check.names = FALSE)
    rownames(d) <- NULL
    d
  }
  out <- list(bdforet = NULL, oso = NULL, oso_agreement = NULL, confidence = NULL)

  if (!is.null(bdforet)) {
    col <- names(bdforet)[tolower(names(bdforet)) == "tfv"]
    if (!length(col)) {
      cli::cli_warn("No {.field tfv} column in {.arg bdforet}: comparison skipped.")
    } else {
      b <- terra::vect(sf::st_transform(sf::st_as_sf(bdforet), terra::crs(map)))
      b$tfv_txt <- as.character(bdforet[[col[1]]])
      tfv <- terra::rasterize(b, map[[1]], field = "tfv_txt")
      v <- as.character(terra::values(tfv, mat = FALSE)[ok])
      if (is.factor(terra::values(tfv, dataframe = TRUE)[[1]])) {
        v <- as.character(terra::values(tfv, dataframe = TRUE)[[1]][ok])
      }
      v[is.na(v)] <- "hors BD For\u00eat"
      out$bdforet <- croiser(v)
      names(out$bdforet)[1] <- "tfv"
    }
  }

  if (!is.null(oso)) {
    o <- if (inherits(oso, "SpatRaster")) oso[[1]] else terra::rast(oso)[[1]]
    o <- terra::project(o, map[[1]], method = "near")
    v <- as.integer(terra::values(o, mat = FALSE)[ok])
    inconnus <- setdiff(stats::na.omit(unique(v)), c(0L, seq_along(.OSO_CLASSES)))
    if (length(inconnus)) {
      cli::cli_warn("OSO codes outside the 23-class nomenclature: {.val {sort(inconnus)}} (older 17-class file?).")
    }
    lib <- ifelse(is.na(v) | v == 0L, "sans donn\u00e9e",
                  ifelse(v %in% seq_along(.OSO_CLASSES), .OSO_CLASSES[pmax(v, 1L)],
                         paste("code", v)))
    out$oso <- croiser(lib)
    names(out$oso)[1] <- "oso"
    feuillu <- groupes[as.character(cl[ok])] == "feuillus"
    f_oso <- !is.na(v) & v == 16L
    c_oso <- !is.na(v) & v == 17L
    s <- c(sum(f_oso & feuillu), sum(f_oso & !feuillu), sum(c_oso & !feuillu),
           sum(c_oso & feuillu), sum(!(f_oso | c_oso)))
    out$oso_agreement <- data.frame(
      case = c("OSO feuillus, carte feuillus", "OSO feuillus, carte r\u00e9sineux",
               "OSO conif\u00e8res, carte r\u00e9sineux", "OSO conif\u00e8res, carte feuillus",
               "OSO hors for\u00eat, carte class\u00e9e"),
      surface_ha = round(s * ha, 1), share = round(s / sum(ok), 3)
    )
    attr(out$oso_agreement, "agreement_in_forest") <-
      if (any(f_oso | c_oso)) (s[1] + s[3]) / sum(f_oso | c_oso) else NA_real_
  }

  conf <- terra::values(map[["confidence"]], mat = FALSE)[ok]
  if (any(!is.na(conf))) {
    d <- data.frame(essence = as.character(essence), confiance = conf)
    r <- do.call(rbind, lapply(split(d$confiance, d$essence), function(s) {
      data.frame(surface_ha = round(length(s) * ha, 1),
                 confiance_moyenne = round(mean(s, na.rm = TRUE)),
                 part_peu_sure = round(mean(s < threshold, na.rm = TRUE), 3))
    }))
    r <- data.frame(essence = rownames(r), r, row.names = NULL)
    out$confidence <- r[order(-r$surface_ha), ]
    rownames(out$confidence) <- NULL
  }
  out
}

.OSO_CLASSES <- c(
  "B\u00e2ti dense", "B\u00e2ti diffus", "Zones industrielles et commerciales", "Routes",
  "Colza", "C\u00e9r\u00e9ales \u00e0 paille", "Prot\u00e9agineux", "Soja", "Tournesol",
  "Ma\u00efs", "Riz", "Tubercules et racines", "Prairies", "Vergers", "Vignes",
  "For\u00eat de feuillus", "For\u00eat de conif\u00e8res", "Pelouses", "Landes ligneuses",
  "Surfaces min\u00e9rales", "Plages et dunes", "Glaciers et neiges", "Eau"
)

# --------------------------------------------------------------- internes ---

`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

.json <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE))

.tags <- function(r) {
  m <- terra::metags(r)
  if (is.data.frame(m)) {
    m <- m[!nzchar(m$domain %||% rep("", nrow(m))) | is.null(m$domain), , drop = FALSE]
    as.list(stats::setNames(m$value, m$name))
  } else {
    as.list(m)
  }
}

# Nom de colonne sans accent ni espace.
.nom_colonne <- function(x) {
  x <- tolower(iconv(enc2utf8(as.character(x)), "UTF-8", "ASCII//TRANSLIT", sub = ""))
  gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", x))
}

# Filtre majoritaire : chaque pixel classe prend la classe la plus frequente de
# son voisinage ; les pixels vides ne comptent pas ; a egalite le pixel garde
# sa classe.
.majoritaire <- function(v, nr, nc, w) {
  if (w < 2 || all(is.na(v))) return(v)
  r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = nc, ymin = 0, ymax = nr)
  meilleur <- rep(-1, length(v))
  gagnant <- v
  du_pixel <- numeric(length(v))
  for (k in sort(unique(v[!is.na(v)]))) {
    ici <- !is.na(v) & v == k
    n <- terra::values(terra::focal(terra::setValues(r, as.numeric(ici)), w,
                                    fun = "sum", na.rm = TRUE, fillvalue = 0),
                       mat = FALSE)
    du_pixel[ici] <- n[ici]
    mieux <- n > meilleur + 1e-3
    gagnant[mieux] <- k
    meilleur[mieux] <- n[mieux]
  }
  out <- ifelse(du_pixel >= meilleur - 1e-3, v, gagnant)
  out[is.na(v)] <- NA
  out
}

.ecrire_classes <- function(r, fichier, classes, tags) {
  codes <- as.integer(names(classes))
  terra::coltab(r) <- data.frame(value = codes, col = .couleur(codes))
  terra::metags(r) <- unlist(tags[intersect(names(tags), c(
    "ATTRIBUTION", "CLASSES", "GROUPES", "MASQUE_FORET", "DATE_PREDICTION",
    "ANNEE_EMBEDDINGS", "LISSAGE", "LIDAR", "PRIOR", "PRIOR_CODE_V2", "ANNEES_MODELE", "RESEAUX"))])
  terra::writeRaster(r, fichier, datatype = "INT1U", NAflag = .NODATA_CLASSE,
                     gdal = c("COMPRESS=DEFLATE", "TILED=YES"), overwrite = TRUE)
  writeLines(.qml_classes(classes), .qml(fichier), useBytes = TRUE)
  invisible(fichier)
}

.ecrire_confiance <- function(r, fichier) {
  terra::writeRaster(terra::classify(r, cbind(NA, 0)), fichier, datatype = "INT1U",
                     NAflag = 0, gdal = c("COMPRESS=DEFLATE", "TILED=YES"),
                     overwrite = TRUE)
  writeLines(.qml_confiance(), .qml(fichier), useBytes = TRUE)
  invisible(fichier)
}

.qml <- function(f) sub("\\.[^.]+$", ".qml", f)

.xml <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  paste0('"', gsub('"', "&quot;", x, fixed = TRUE), '"')
}

.QML_TETE <- c("<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>",
               '<qgis version="3.28.0" styleCategories="Symbology">')

.qml_classes <- function(classes) {
  enc2utf8(c(.QML_TETE, " <pipe>",
    '  <rasterrenderer type="paletted" band="1" opacity="1" alphaBand="-1" nodataColor="">',
    "   <colorPalette>",
    sprintf('    <paletteEntry value="%s" color="%s" alpha="255" label=%s/>',
            names(classes), .couleur(names(classes)), .xml(classes)),
    "   </colorPalette>", "  </rasterrenderer>", " </pipe>", "</qgis>"))
}

.qml_confiance <- function() {
  c(.QML_TETE, " <pipe>",
    paste0('  <rasterrenderer type="singlebandpseudocolor" band="1" opacity="1" alphaBand="-1" ',
           'classificationMin="0" classificationMax="100">'),
    "   <rastershader>",
    paste0('    <colorrampshader colorRampType="INTERPOLATED" classificationMode="1" clip="0" ',
           'minimumValue="0" maximumValue="100">'),
    sprintf('     <item value="%s" color="%s" alpha="255" label="%s"/>',
            names(.RAMPE_CONFIANCE), .RAMPE_CONFIANCE, names(.RAMPE_CONFIANCE)),
    "    </colorrampshader>", "   </rastershader>", "  </rasterrenderer>", " </pipe>", "</qgis>")
}

.qml_vecteur <- function(classes, champ) {
  n <- seq_along(classes) - 1L
  rgb <- grDevices::col2rgb(.couleur(names(classes)))
  cats <- sprintf('   <category value=%s label=%s symbol="%d" render="true"/>',
                  .xml(classes), .xml(classes), n)
  syms <- unlist(lapply(seq_along(classes), function(i) c(
    sprintf('   <symbol name="%d" type="fill" alpha="1" clip_to_extent="1" force_rhr="0">', n[i]),
    '    <layer class="SimpleFill" enabled="1" locked="0" pass="0">',
    sprintf('     <prop k="color" v="%d,%d,%d,255"/>', rgb[1, i], rgb[2, i], rgb[3, i]),
    '     <prop k="style" v="solid"/>',
    '     <prop k="outline_color" v="60,60,60,255"/>',
    '     <prop k="outline_style" v="solid"/>',
    '     <prop k="outline_width" v="0.15"/>',
    '     <prop k="outline_width_unit" v="MM"/>',
    "    </layer>", "   </symbol>")))
  enc2utf8(c(.QML_TETE,
    sprintf(' <renderer-v2 type="categorizedSymbol" attr=%s enableorderby="0" forceraster="0" symbollevels="0">',
            .xml(champ)),
    "  <categories>", cats, "  </categories>", "  <symbols>", syms, "  </symbols>",
    " </renderer-v2>", "</qgis>"))
}
