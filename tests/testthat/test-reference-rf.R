# Donnees simulees, aucun reseau. Utilise .tuile(), .index() de helper-aef.R.

.carre <- function(x, y, cote = 50) {
  sf::st_as_sfc(sf::st_bbox(c(xmin = x, ymin = y, xmax = x + cote, ymax = y + cote)))[[1]]
}

test_that("aef_extract averages the pixels of each polygon, in order", {
  withr::with_tempdir({
    idx <- .index(.tuile(".", "a.tif", 400000, 5400000), 2024L)
    centre <- sf::st_coordinates(sf::st_centroid(.aoi_dans(400100, 5400100)))
    u <- sf::st_sf(id = 1:3, geometry = sf::st_sfc(
      .carre(centre[1] + 40, centre[2]), .carre(centre[1] - 60, centre[2]),
      .carre(centre[1] + 50000, centre[2]), crs = 2154))
    expect_warning(
      e <- suppressMessages(aef_extract(u, 2024, index = idx, cache_dir = "c")),
      "could not be read")
    expect_named(e, c(sprintf("A%02d", 0:3), "n_pixels"))
    expect_equal(e$n_pixels[3], 0)
    expect_true(is.na(e$A00[3]))

    r <- suppressMessages(aef_fetch(u[1:2, ], index = idx, cache_dir = "d"))
    for (i in 1:2) {
      v <- terra::extract(r, terra::vect(sf::st_buffer(u[i, ], -10)))
      expect_equal(e$n_pixels[i], nrow(v))
      expect_equal(unlist(e[i, 1:4]), colMeans(v[, 2:5]), ignore_attr = TRUE)
    }
  })
})

.pf <- function(f, avec_classe = TRUE) {
  d <- data.frame(patch_id = c("a", "b", "c"), annotation_id = c("10", "10", "11"),
                  split = c("train", "train", "test"),
                  class_name = c("Larch", "Larch", "Beech"),
                  class_index = c("11", "11", "2"))
  g <- sf::st_sfc(lapply(1:3, function(i) .carre(9e5 + 100 * i, 65e5)), crs = 2154)
  utils::write.csv(d, sub("gpkg$", "csv", f), row.names = FALSE)
  if (!avec_classe) d <- d["patch_id"]
  sf::st_write(sf::st_sf(d, geometry = g), f, quiet = TRUE)
}

test_that("pureforest_patches reads the GeoPackage, completed by the CSV", {
  withr::with_tempdir({
    .pf("p.gpkg")
    p <- pureforest_patches("p.gpkg")
    expect_equal(as.character(p$class), c("Larch", "Larch", "Beech"))
    expect_equal(levels(p$class), c("Beech", "Larch"))
    expect_equal(p$conifer, c(TRUE, TRUE, FALSE))
    .pf("q.gpkg", avec_classe = FALSE)
    expect_error(pureforest_patches("q.gpkg"), "class_name")
    expect_equal(pureforest_patches("q.gpkg", "q.csv")$forest, c("10", "10", "11"))
  })
})

# 4 essences, `nf` forets chacune, 20 patchs par foret ; `signal` ecarte les
# essences, `foret` ajoute une signature propre a chaque foret.
.simuler <- function(signal, foret, nf = 10) {
  set.seed(3)
  d <- expand.grid(patch = 1:20, f = 1:nf, k = 1:4)
  d$forest <- paste(d$k, d$f)
  d$class <- factor(c("Beech", "Oak", "Fir", "Larch")[d$k])
  d$conifer <- d$k > 2
  d$split <- ifelse(d$f <= nf / 2, "train", "test")
  centres <- matrix(stats::rnorm(4 * 8, sd = signal), 4)
  sf <- matrix(stats::rnorm(4 * nf * 8, sd = foret), ncol = 8)
  x <- centres[d$k, ] + sf[match(d$forest, unique(d$forest)), ] +
    matrix(stats::rnorm(nrow(d) * 8, sd = 0.1), ncol = 8)
  colnames(x) <- sprintf("A%02d", 0:7)
  cbind(d[, c("forest", "class", "conifer", "split")], x)
}

test_that("both models recover a clear signal", {
  skip_if_not_installed("ranger")
  r <- aef_rf_benchmark(.simuler(2, 0.1), folds = 3, trees = 50, bootstrap = 20)
  expect_equal(nrow(r$summary), 4L)
  expect_setequal(r$summary$model, c("direct", "hierarchical"))
  expect_true(all(r$summary$bacc > 0.95))
  expect_true(all(r$summary$bacc_conifer > 0.95))
  # chaque patch est predit une fois et une seule en validation croisee
  expect_equal(sum(r$predictions$protocol == "forest_cv"), 2 * 800)
})

test_that("a forest signature alone does not inflate the score", {
  skip_if_not_installed("ranger")
  r <- aef_rf_benchmark(.simuler(0, 1), folds = 5, trees = 100, bootstrap = 20)
  # un tirage aleatoire des patchs donnerait presque 1 ; hasard = 0,25
  expect_true(all(r$summary$bacc < 0.5))
})

test_that("folds never split a forest and spread each class", {
  d <- .simuler(1, 1)
  set.seed(1)
  p <- alphaearthnemeton:::.plis_par_foret(d$class, d$forest, 5)
  expect_true(all(tapply(p, d$forest, function(z) length(unique(z))) == 1))
  expect_true(all(table(d$class, p) > 0))
})

test_that("weights give each class then each forest the same total", {
  y <- c("a", "a", "a", "b")
  f <- c("1", "1", "2", "3")
  w <- alphaearthnemeton:::.poids(y, f)
  expect_equal(as.vector(tapply(w, y, sum)), c(1, 1))
  expect_equal(as.vector(tapply(w, f, sum)), c(0.5, 0.5, 1))
})

test_that("scores match a hand-computed case", {
  v <- factor(c("a", "a", "b", "b"), levels = c("a", "b", "c"))
  s <- alphaearthnemeton:::.scores(v, c("a", "b", "b", "b"))
  expect_equal(s$class, c("a", "b"))
  expect_equal(s$recall, c(0.5, 1))
  expect_equal(s$precision, c(1, 2 / 3))
  expect_equal(s$f1, c(2 / 3, 0.8))
})
