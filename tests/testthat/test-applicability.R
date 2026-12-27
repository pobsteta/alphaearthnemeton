# Zone d'applicabilite (methode CAST). Donnees simulees, aucun reseau.

.donnees_aoa <- function(n = 300) {
  d <- as.data.frame(.vecteurs_unitaires(n, 4, 2))
  names(d) <- sprintf("A%02d", 0:3)
  d$class <- factor(ifelse(d$A00 < 0, "Beech", "Spruce"))
  d$conifer <- d$class == "Spruce"
  d$forest <- paste0("f", rep_len(1:15, n))
  d
}

test_that("aef_applicability follows the definition of the dissimilarity index", {
  d <- .donnees_aoa()
  m <- aef_species_model(d, trees = 50)
  a <- aef_applicability(m, d)
  # Calcul direct, point par point.
  w <- m$model$variable.importance
  x <- sweep(scale(as.matrix(d[, m$features])), 2, w / mean(w), `*`)
  e <- as.matrix(stats::dist(x))
  moy <- mean(e[upper.tri(e)])
  di <- vapply(seq_len(nrow(d)), function(i) min(e[i, d$forest != d$forest[i]]), 0) / moy
  expect_equal(a$train_di, di, tolerance = 1e-6)
  q <- stats::quantile(di, c(0.25, 0.75), names = FALSE)
  expect_equal(a$threshold, min(q[2] + 1.5 * diff(q), max(di)), tolerance = 1e-6)
  # Un point appris est a distance nulle ; un point lointain est dehors, sans voisin.
  r <- .dissimilarite(a, rbind(as.matrix(d[1, m$features]), rep(10, 4)))
  expect_lt(r[1, "di"], 1e-5)
  expect_gte(r[1, "lpd"], 1)
  expect_gt(r[2, "di"], a$threshold)
  expect_equal(unname(r[2, "lpd"]), 0)
  expect_equal(nrow(aef_applicability(m, d, points = 100)$reference), 100)
  d$forest <- "f1"
  expect_error(aef_applicability(m, d), "two forests")
})

test_that("aef_applicability_map covers the classified pixels", {
  withr::with_tempdir({
    idx <- .index(.tuile(".", "a.tif", 400000, 5400000), 2024L)
    d <- .donnees_aoa()
    m <- aef_species_model(d, trees = 50)
    aoi <- .aoi_dans(400050, 5400050, 200)
    carte <- suppressMessages(aef_predict_species(m, aoi, 2024, index = idx, cache_dir = "c"))
    r <- suppressMessages(aef_applicability_map(aef_applicability(m, d), carte, aoi, 2024,
                                                cache_dir = "c", index = idx))
    expect_equal(names(r), c("di", "lpd", "aoa"))
    v <- terra::values(r)
    expect_equal(is.na(v[, "aoa"]), is.na(terra::values(carte$class, mat = FALSE)))
    v <- v[!is.na(v[, "aoa"]), ]
    expect_equal(v[, "aoa"] == 1, v[, "di"] <= as.numeric(.tags(r)$AOA_SEUIL_DI) + 1e-4)
    # Dehors si et seulement si aucun point d'apprentissage sous le seuil.
    expect_true(all(v[v[, "aoa"] == 0, "lpd"] == 0))
    # Un domaine appris sur la seule moitie des vecteurs laisse des pixels dehors.
    demi <- d[d$A01 > 0.3, ]
    r2 <- suppressMessages(aef_applicability_map(aef_applicability(m, demi), carte, aoi, 2024,
                                                 cache_dir = "c", index = idx))
    expect_lt(terra::global(r2$aoa, "mean", na.rm = TRUE)[1, 1], mean(v[, "aoa"]))
  })
})
