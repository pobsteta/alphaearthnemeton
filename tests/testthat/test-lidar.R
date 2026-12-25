# LiDAR HD : nuages simules, aucun reseau.

# Sol plat a 100 m, couronnes de 15 a 20 m sur la moitie est de la fenetre.
.nuage <- function(x0 = 1000, y0 = 2000, n = 4000, seed = 1) {
  set.seed(seed)
  x <- x0 + stats::runif(n, -12, 12)
  y <- y0 + stats::runif(n, -12, 12)
  arbre <- x > x0 & stats::runif(n) < 0.8
  z <- 100 + ifelse(arbre, stats::runif(n, 15, 20), 0)
  list(X = x, Y = y, Z = z, i = ifelse(arbre, 300, 1000), c = ifelse(arbre, 5L, 2L),
       rn = ifelse(arbre, 1L, 2L), nr = rep(2L, n), a = rep(-7, n),
       t = rep(4e8, n))
}

test_that(".lidar_metriques gives the expected heights, profile and intensities", {
  P <- .nuage()
  r <- .lidar_metriques(P, 1000, 2000)
  m <- stats::setNames(r$m, c("n_pts", "n_sol", LIDAR_VARIABLES))
  g <- abs(P$X - 1000) <= 10 & abs(P$Y - 2000) <= 10
  expect_equal(m[["n_pts"]], sum(g))
  expect_equal(m[["penetration"]], mean(P$c[g] == 2L))
  expect_equal(m[["h_p50"]], stats::median(P$Z[g & P$c == 5L] - 100), tolerance = 1e-9)
  expect_equal(m[["prof_0_05"]] + m[["prof_10_20"]], 1)
  expect_equal(m[["i_canopee_rel"]], 0.3)
  expect_equal(m[["angle"]], 7)
  expect_equal(m[["multi_prem"]], 1)
  expect_s3_class(r$date, "Date")
  expect_null(.lidar_metriques(lapply(P, `[`, 1:20), 1000, 2000))
})

test_that(".metriques_points matches a direct computation, window by window", {
  P <- c(.nuage(1000, 2000), list())
  Q <- .nuage(1020, 2000, seed = 2)
  P <- stats::setNames(lapply(names(P), function(v) c(P[[v]], Q[[v]])), names(P))
  xy <- cbind(c(1000, 1010, 1020, 1500), c(2000, 2004, 2000, 2000))
  r <- .metriques_points(P, xy, 10, workers = 1)
  for (k in 1:3) expect_equal(r$m[k, ], .lidar_metriques(P, xy[k, 1], xy[k, 2])$m)
  expect_true(all(is.na(r$m[4, ])))
})

test_that("lidar_metrics reads cached tiles across their edge", {
  skip_if_not_installed("lidR")
  withr::with_tempdir({
    P <- .nuage(1000, 2000, n = 6000)
    P[c("X", "Y", "Z")] <- lapply(P[c("X", "Y", "Z")], round, 2)
    d <- data.frame(X = P$X, Y = P$Y, Z = P$Z, Intensity = as.integer(P$i),
                    ReturnNumber = P$rn, NumberOfReturns = P$nr, Classification = P$c,
                    ScanAngle = P$a, gpstime = P$t)
    ecrire <- function(i, f) {
      las <- suppressWarnings(suppressMessages(lidR::LAS(d[i, ], lidR::LASheader(d[i, ]))))
      lidR::st_crs(las) <- 2154
      lidR::writeLAS(las, f)
    }
    dir.create("cache")
    ecrire(d$X < 1000, "cache/ouest.laz")
    ecrire(d$X >= 1000, "cache/est.laz")
    dalles <- sf::st_sf(url = c("u1", "u2"), file = c("ouest.laz", "est.laz"),
                        geometry = c(.boite(c(900, 1900, 1000, 2100)), .boite(c(1000, 1900, 1100, 2100))))
    m <- lidar_metrics(data.frame(x = c(1000, 995), y = c(2000, 2000)), tiles = dalles, cache_dir = "cache")
    expect_equal(names(m), c("n_pts", "n_sol", LIDAR_VARIABLES, "date_vol"))
    attendu <- .lidar_metriques(P, 1000, 2000)$m
    # Angle de scan stocke par pas de 0,006 degre.
    expect_equal(unname(unlist(m[1, c("n_pts", "n_sol", LIDAR_VARIABLES)])), attendu, tolerance = 1e-3)
  })
})

.jeu_lidar <- function(n = 600, seed = 2) {
  set.seed(seed)
  d <- data.frame(A00 = stats::rnorm(n), A01 = stats::rnorm(n))
  # A00 separe feuillu / resineux ; seule la hauteur separe les deux resineux.
  h <- stats::runif(n, 5, 30)
  d$class <- factor(ifelse(d$A00 < 0, "Beech", ifelse(h > 17, "Larch", "Spruce")))
  d$conifer <- d$class != "Beech"
  d$forest <- paste0("f", rep_len(1:40, n))
  d$patch_id <- sprintf("p%04d", seq_len(n))
  L <- as.data.frame(matrix(stats::runif(n * length(LIDAR_VARIABLES)), n,
                            dimnames = list(NULL, LIDAR_VARIABLES)))
  L$h_p95 <- h
  L$patch_id <- d$patch_id
  list(d = d, L = L[seq(1, n, 2), ])
}

test_that("the stacked model learns what AlphaEarth cannot see", {
  skip_if_not_installed("ranger")
  j <- .jeu_lidar()
  base <- aef_species_model(j$d, trees = 100)
  expect_equal(base$ids, j$d$patch_id)
  m <- aef_lidar_model(base, j$d, j$L, trees = 100)
  expect_s3_class(m, "aef_lidar_model")
  # Lignes jamais hors du sac (poids eleves) : sans probabilite, ecartees.
  expect_gte(sum(m$n), 0.95 * nrow(j$L))
  neuf <- .jeu_lidar(400, seed = 5)
  x <- cbind(neuf$d[neuf$d$patch_id %in% neuf$L$patch_id, ], neuf$L[, LIDAR_VARIABLES])
  p <- .probas_lidar(m, x)
  expect_equal(colnames(p), m$classes)
  juste_l <- mean(m$classes[max.col(p, "first")] == x$class)
  juste_a <- mean(m$classes[max.col(.probas(base, x), "first")] == x$class)
  expect_gt(juste_l, juste_a + 0.1)
  sans <- base
  sans$ids <- NULL
  expect_error(aef_lidar_model(sans, j$d, j$L), "does not record")

  b <- aef_lidar_benchmark(j$d, j$L, folds = 3, trees = 50, bootstrap = 50)
  expect_equal(b$summary$model, c("AlphaEarth", "AlphaEarth + LiDAR"))
  expect_equal(b$summary$n_patches, rep(nrow(j$L), 2))
  expect_gt(b$gain$gain, 0.1)
  expect_lt(b$gain$gain_low, b$gain$gain)
})

test_that("aef_predict_species reclassifies the pixels covered by LiDAR", {
  skip_if_not_installed("ranger")
  withr::with_tempdir({
    idx <- .index(.tuile(".", "a.tif", 400000, 5400000), 2024L)
    j <- .jeu_lidar()
    j$d$A02 <- 0; j$d$A03 <- 0
    base <- aef_species_model(j$d, features = c("A00", "A01"), trees = 50)
    m <- aef_lidar_model(base, j$d, j$L, trees = 50)
    aoi <- .aoi_dans(400050, 5400050, 300)
    faux <- function(points, tiles = NULL, cache_dir = NULL, half = 10, workers = 1) {
      n <- nrow(points)
      v <- as.data.frame(matrix(0.5, n, length(LIDAR_VARIABLES), dimnames = list(NULL, LIDAR_VARIABLES)))
      v$h_p95 <- 25
      v[seq(1, n, 2), ] <- NA
      cbind(n_pts = 100, n_sol = 10, v, date_vol = as.Date("2023-06-01"))
    }
    local_mocked_bindings(lidar_tiles = function(aoi, buffer = 20) sf::st_sf(url = "u", file = "f", geometry = .boite(c(0, 0, 1, 1))),
                          lidar_metrics = faux)
    carte <- suppressMessages(aef_predict_species(m, aoi, 2024, index = idx, cache_dir = "c"))
    expect_match(terra::metags(carte)[["LIDAR"]] %||% terra::metags(carte)$value[terra::metags(carte)$name == "LIDAR"],
                 "50 % des pixels, vols du 01/06/2023")
    suppressMessages(aef_species_products(carte, aoi, "out", window = 3, min_area = 0.05))
    expect_match(.tags(aef_read_species_map("out/essences_2024_l93.tif"))$LIDAR, "50 % des pixels")
    seule <- suppressMessages(aef_predict_species(base, aoi, 2024, index = idx, cache_dir = "c"))
    a <- terra::values(seule$class, mat = FALSE)
    b <- terra::values(carte$class, mat = FALSE)
    i <- which(!is.na(a))
    expect_equal(b[i[seq(1, length(i), 2)]], a[i[seq(1, length(i), 2)]])
    # Avec h_p95 = 25, les resineux couverts par le LiDAR deviennent des melezes.
    paires <- i[seq(2, length(i), 2)]
    expect_true(all(b[paires][a[paires] != 0] == 1L))
  })
})
