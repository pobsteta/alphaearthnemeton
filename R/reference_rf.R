# Conifer classes of the PureForest nomenclature (class_index 5 to 12).
.PF_RESINEUX <- c("Maritime pine", "Scotch pine", "Black pine", "Aleppo pine",
                  "Fir", "Spruce", "Larch", "Douglas")

#' Read the PureForest patches
#'
#' Reads `metadata/PureForest-patches.gpkg` of the `IGNF/PureForest` dataset
#' (Hugging Face): 50 m patches of single-species forests, with their class,
#' their forest and the official split.
#'
#' @param gpkg Path to the GeoPackage.
#' @param csv Optional path to `PureForest-patches.csv`, used for the columns
#'   the GeoPackage does not carry.
#' @return An sf object with `patch_id`, `forest` (annotated forest),
#'   `class` (factor), `conifer` (logical), `split` (`train`, `val`, `test`).
#' @export
pureforest_patches <- function(gpkg, csv = NULL) {
  p <- sf::st_read(gpkg, quiet = TRUE)
  voulues <- c("patch_id", "annotation_id", "split", "class_name", "class_index")
  manque <- setdiff(voulues, names(p))
  if (length(manque) && !is.null(csv) && "patch_id" %in% names(p)) {
    d <- utils::read.csv(csv, colClasses = "character")
    k <- match(p$patch_id, d$patch_id)
    for (v in intersect(manque, names(d))) p[[v]] <- d[[v]][k]
    manque <- setdiff(voulues, names(p))
  }
  if (length(manque)) {
    cli::cli_abort(c(
      "Missing from {.file {basename(gpkg)}}: {.val {manque}}.",
      "i" = "Columns found: {.val {names(p)}}.",
      "i" = "Try {.arg csv} = the path to PureForest-patches.csv."
    ))
  }
  if (is.na(sf::st_crs(p))) cli::cli_abort("The PureForest GeoPackage has no CRS.")
  if (anyDuplicated(p$patch_id)) cli::cli_abort("Duplicated {.field patch_id}.")

  num <- as.integer(p$class_index)
  if (anyNA(num)) cli::cli_abort("Some patches have no class.")
  noms <- p$class_name[match(sort(unique(num)), num)]
  resineux <- p$class_name %in% .PF_RESINEUX
  if (!identical(resineux, num >= 5L)) {
    cli::cli_abort("Unexpected PureForest class names: {.val {noms}}.")
  }
  sf::st_sf(
    data.frame(patch_id = p$patch_id, forest = as.character(p$annotation_id),
               class = factor(p$class_name, levels = noms), conifer = resineux,
               split = as.character(p$split)),
    geometry = sf::st_geometry(p)
  )
}

#' Random forest benchmark, direct and hierarchical
#'
#' Compares two classifiers on the same samples: a **direct** random forest
#' over all the classes, and a **hierarchical** one that first separates
#' broadleaves from conifers, then the species within each. The hierarchy is
#' soft: `P(species) = P(group) * P(species | group)`, so a first-step error
#' can still be recovered.
#'
#' Neighbouring patches of a forest are nearly identical. They are therefore
#' never shared between training and test, each forest weighs the same within
#' its class, and confidence intervals resample forests, not patches.
#'
#' @param data Data frame with `class` (factor), `conifer` (logical),
#'   `forest`, the predictors and, for the official protocol, `split`.
#' @param features Names of the predictors. Default: the `A00`... columns, or
#'   the `A00_2020`... columns of [aef_bind_years()] when there are any.
#' @param folds Number of folds of the cross-validation by forest; 0 skips it.
#' @param max_per_forest Maximum number of training patches per forest. All
#'   the test patches are always evaluated.
#' @param trees Number of trees.
#' @param bootstrap Number of bootstrap draws for the confidence interval.
#' @param seed Random seed.
#' @param networks Number of neural networks. Above 0, a third model,
#'   `ensemble`, averages them with the direct random forest, as
#'   [aef_species_model()] does.
#' @return A list: `summary` (one row per protocol and model: overall accuracy
#'   `oa`, balanced accuracy `bacc` with its 95 % interval, `macro_f1`,
#'   `bacc_conifer` for broadleaf / conifer), `by_class` (recall, precision,
#'   F1, number of forests) and `predictions`. Protocols: `official` (trained
#'   on `train`, evaluated on `test`, as MAESTRO) and `forest_cv`.
#' @export
aef_rf_benchmark <- function(data, features = NULL, folds = 5,
                             max_per_forest = 200, trees = 500,
                             bootstrap = 500, seed = 1, networks = 0) {
  if (!requireNamespace("ranger", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ranger} is required.")
  }
  if (inherits(data, "sf")) data <- sf::st_drop_geometry(data)
  if (is.null(features)) features <- .dimensions(names(data))
  manque <- setdiff(c("class", "conifer", "forest", features), names(data))
  if (length(manque) || !length(features)) {
    cli::cli_abort("Missing predictors or columns: {.val {manque}}.")
  }
  ok <- stats::complete.cases(data[, c("class", "conifer", "forest", features)])
  if (any(!ok)) cli::cli_warn("{sum(!ok)} sample{?s} without data dropped.")
  data <- data[ok, , drop = FALSE]
  data$class <- droplevels(as.factor(data$class))
  mixte <- tapply(data$conifer, data$class, function(z) length(unique(z)) > 1)
  if (any(mixte)) cli::cli_abort("A class is both broadleaf and conifer.")

  set.seed(seed)
  essais <- list()
  if ("split" %in% names(data) && all(c("train", "test") %in% data$split)) {
    tr <- data$split == "train"
    te <- data$split == "test"
    commun <- intersect(data$forest[tr], data$forest[te])
    if (length(commun)) {
      cli::cli_warn("{length(commun)} forest{?s} in both train and test: the official score is optimistic.")
    }
    essais$official <- list(list(tr = which(tr), te = which(te)))
  }
  if (folds > 1) {
    pli <- .plis_par_foret(data$class, data$forest, folds)
    essais$forest_cv <- lapply(sort(unique(pli)), function(k) {
      list(tr = which(pli != k), te = which(pli == k))
    })
  }
  if (!length(essais)) cli::cli_abort("Nothing to evaluate: no split and no fold.")

  groupe <- tapply(data$conifer, data$class, function(z) z[1])
  sorties <- list()
  for (nom in names(essais)) {
    for (e in essais[[nom]]) {
      tr <- .plafonner(e$tr, data$forest, max_per_forest)
      p <- .rf_probas(data[tr, ], data[e$te, features, drop = FALSE],
                      features, groupe, trees, seed, networks)
      for (mod in names(p)) {
        sorties[[length(sorties) + 1L]] <- data.frame(
          protocol = nom, model = mod, row = e$te,
          forest = data$forest[e$te], truth = data$class[e$te],
          predicted = factor(colnames(p[[mod]])[max.col(p[[mod]], "first")],
                             levels = levels(data$class)),
          truth_conifer = data$conifer[e$te],
          predicted_conifer = rowSums(p[[mod]][, groupe, drop = FALSE]) > 0.5
        )
      }
    }
  }
  pred <- do.call(rbind, sorties)
  if ("patch_id" %in% names(data)) pred$patch_id <- data$patch_id[pred$row]
  pred$row <- NULL

  parties <- split(pred, list(pred$model, pred$protocol), drop = TRUE)
  resume <- do.call(rbind, lapply(parties, function(d) {
    m <- .scores(d$truth, d$predicted)
    ic <- .ic_bacc(d, bootstrap)
    data.frame(
      protocol = d$protocol[1], model = d$model[1], n_patches = nrow(d),
      n_forests = length(unique(d$forest)), n_classes = nrow(m),
      oa = mean(d$truth == d$predicted), bacc = mean(m$recall),
      bacc_low = ic[1], bacc_high = ic[2], macro_f1 = mean(m$f1),
      bacc_conifer = mean(tapply(d$predicted_conifer == d$truth_conifer,
                                 d$truth_conifer, mean))
    )
  }))
  classes <- do.call(rbind, lapply(parties, function(d) {
    f <- tapply(d$forest, d$truth, function(z) length(unique(z)))
    m <- .scores(d$truth, d$predicted)
    cbind(protocol = d$protocol[1], model = d$model[1], m,
          n_forests = as.vector(f[m$class]))
  }))
  rownames(resume) <- rownames(classes) <- NULL
  list(summary = resume, by_class = classes, predictions = pred)
}

# Repartit les forets entre les plis, classe par classe, pour que chaque
# essence soit presente dans le plus de plis possible.
.plis_par_foret <- function(classe, foret, k) {
  prem <- !duplicated(foret)
  f <- foret[prem]
  c1 <- as.character(classe[prem])
  o <- sample.int(length(f))
  o <- o[order(c1[o])]
  pli <- integer(length(f))
  pli[o] <- rep_len(seq_len(k), length(f))
  pli[match(foret, f)]
}

.plafonner <- function(i, foret, n) {
  unlist(lapply(split(i, foret[i]), function(z) {
    if (length(z) > n) z[sample.int(length(z), n)] else z
  }), use.names = FALSE)
}

# Meme poids total pour chaque modalite de `y`, puis pour chaque foret.
.poids <- function(y, foret) {
  y <- as.character(y)
  cle <- paste(y, foret, sep = "\r")
  n_patchs <- table(cle)
  n_forets <- table(y[!duplicated(cle)])
  1 / (as.vector(n_patchs[cle]) * as.vector(n_forets[y]))
}

.rf <- function(x, y, foret, neuf, trees, seed) {
  y <- droplevels(factor(y))
  if (nlevels(y) == 1L) {
    return(matrix(1, nrow(neuf), 1, dimnames = list(NULL, levels(y))))
  }
  m <- ranger::ranger(x = x, y = y, num.trees = trees, probability = TRUE,
                      case.weights = .poids(y, foret), seed = seed)
  p <- stats::predict(m, neuf)$predictions
  matrix(p, nrow = nrow(neuf), dimnames = list(NULL, colnames(p)))
}

.rf_probas <- function(app, neuf, features, groupe, trees, seed, networks = 0) {
  x <- app[, features, drop = FALSE]
  vide <- matrix(0, nrow(neuf), length(groupe), dimnames = list(NULL, names(groupe)))

  direct <- vide
  p <- .rf(x, app$class, app$forest, neuf, trees, seed)
  direct[, colnames(p)] <- p

  hier <- vide
  pg <- .rf(x, app$conifer, app$forest, neuf, trees, seed)
  for (g in colnames(pg)) {
    s <- app$conifer == as.logical(g)
    pe <- .rf(x[s, , drop = FALSE], app$class[s], app$forest[s], neuf, trees, seed)
    hier[, colnames(pe)] <- pe * pg[, g]
  }
  out <- list(direct = direct, hierarchical = hier)
  if (networks > 0) {
    r <- .reseaux(x, app$class, app$forest, networks, seed)
    out$ensemble <- (direct + .probas_reseaux(r, neuf, names(groupe))) / 2
  }
  out
}

# Scores des classes presentes dans la verite.
.scores <- function(verite, predit) {
  t <- table(verite, factor(predit, levels = levels(verite)))
  n <- rowSums(t)
  tp <- diag(t)
  f1 <- 2 * tp / (n + colSums(t))
  prec <- ifelse(colSums(t) > 0, tp / colSums(t), NA)
  garde <- n > 0
  data.frame(class = levels(verite), n_patches = as.vector(n),
             recall = as.vector(tp / n), precision = as.vector(prec),
             f1 = as.vector(f1))[garde, ]
}

# Intervalle a 95 % de la bacc : tirage de forets avec remise, par classe.
.ic_bacc <- function(d, b) {
  if (b < 1) return(c(NA_real_, NA_real_))
  cle <- paste(d$truth, d$forest, sep = "\r")
  juste <- tapply(d$truth == d$predicted, cle, sum)
  n <- tapply(d$forest, cle, length)
  par_classe <- split(seq_along(n), sub("\r.*", "", names(n)))
  tirages <- replicate(b, mean(vapply(par_classe, function(i) {
    j <- i[sample.int(length(i), replace = TRUE)]
    sum(juste[j]) / sum(n[j])
  }, numeric(1))))
  unname(stats::quantile(tirages, c(0.025, 0.975)))
}
