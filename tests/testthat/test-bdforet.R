# Sans reseau : polygones simules ; le WFS est remplace par une fonction locale.

.rect <- function(x, y, l = 400, h = 400) {
  sf::st_as_sfc(sf::st_bbox(c(xmin = x, ymin = y, xmax = x + l, ymax = y + h)))[[1]]
}

test_that(".classe_bdforet keeps single-species codes and cleans their names", {
  cl <- .classe_bdforet(
    c("FF1-09-09", "FF1G01-01", "FF2G61-61", "FF1-00-00", "FF2-80-80", "FP", "LA4", "FF1-49-49"),
    c("For\u00eat ferm\u00e9e de h\u00eatre pur", "For\u00eat ferm\u00e9e de ch\u00eanes d\u00e9cidus purs",
      "For\u00eat ferm\u00e9e de sapin ou \u00e9pic\u00e9a", "M\u00e9lange", "x", "Peupleraie", "Lande",
      "For\u00eat ferm\u00e9e d\u2019un autre feuillu pur"))
  expect_equal(cl$class, c("H\u00eatre", "Ch\u00eanes d\u00e9cidus", "Sapin ou \u00e9pic\u00e9a",
                           NA, NA, "Peupleraie", NA, "Autre feuillu"))
  expect_equal(cl$conifer, c(FALSE, FALSE, TRUE, NA, NA, FALSE, NA, FALSE))
})

.bdf_simulee <- function() {
  # 30 polygones de hetre et 30 de douglas sur 4 blocs de 5 km, plus un melange.
  g <- list(); code <- character(); tfv <- character()
  for (k in 0:59) {
    x <- 9e5 + (k %% 2) * 6000 + (k %/% 30) * 6000 * 2 + (k %% 10) * 450
    y <- 65e5 + ((k %/% 10) %% 3) * 2000
    g[[length(g) + 1]] <- .rect(x, y)
    if (k %% 2) { code <- c(code, "FF2-52-52"); tfv <- c(tfv, "For\u00eat ferm\u00e9e de douglas pur") }
    else { code <- c(code, "FF1-09-09"); tfv <- c(tfv, "For\u00eat ferm\u00e9e de h\u00eatre pur") }
  }
  g[[61]] <- .rect(9e5, 64e5)
  sf::st_sf(CODE_TFV = c(code, "FF1-00-00"), TFV = c(tfv, "M\u00e9lange"),
            geometry = sf::st_sfc(g, crs = 2154))
}

test_that("bdforet_labels draws grid-centred points inside the polygons", {
  b <- .bdf_simulee()
  aoi <- sf::st_sfc(.rect(9e5, 65e5, 100, 100), crs = 2154)
  e <- suppressMessages(bdforet_labels(b, aoi = aoi, exclusion = 10, oso = FALSE,
                                       min_polygons = 5, max_per_class = 0))
  expect_s3_class(e, "sf")
  expect_equal(levels(e$class), c("H\u00eatre", "Douglas"))
  expect_equal(e$conifer, e$class == "Douglas")
  xy <- sf::st_coordinates(e)
  expect_true(all((xy %% 10) == 5))
  # Retrait de 20 m : 1 point par ha sur 13,4 ha -> 13 points, au plus 15.
  expect_true(all(table(e$polygon) == 13))
  # Le polygone qui touche la zone est ecarte.
  expect_false(any(lengths(sf::st_intersects(e, sf::st_buffer(aoi, 10))) > 0))
  expect_equal(e$forest, e$block)
  expect_true(all(c("points_drawn", "kept") %in% names(attr(e, "classes"))))
  expect_error(suppressMessages(bdforet_labels(b, oso = FALSE, min_polygons = 100)), "No class")

  # Filtre OSO : tout en feuillus (16) -> les douglas tombent.
  oso <- terra::rast(terra::ext(899000, 920000, 6499000, 6510000), resolution = 100, crs = "EPSG:2154")
  terra::values(oso) <- 16L
  e2 <- suppressMessages(bdforet_labels(b, oso = oso, min_polygons = 5))
  expect_equal(levels(e2$class), "H\u00eatre")
})

test_that("bdforet_fetch splits capped tiles and drops duplicates", {
  b <- .bdf_simulee()
  b$id_wfs <- paste0("f", seq_len(nrow(b)))
  appels <- 0
  local_mocked_bindings(.wfs_get = function(url, layer, bx, limit) {
    appels <<- appels + 1
    d <- b[lengths(sf::st_intersects(b, .boite(bx))) > 0, ]
    names(d)[1:2] <- c("code_tfv", "tfv")
    list(sf = utils::head(d, limit), capped = nrow(d) > limit)
  })
  aoi <- sf::st_sfc(.rect(9e5, 65e5, 18000, 6000), crs = 2154)
  out <- suppressMessages(bdforet_fetch(aoi, buffer = 0, tile_km = 20, limit = 25))
  expect_gt(appels, 1)
  expect_equal(sort(out$id_wfs), sort(b$id_wfs[lengths(sf::st_intersects(b, aoi)) > 0]))
})

test_that("bdforet_fetch queries the Geoplateforme (network, opt-in)", {
  skip_if_not(identical(Sys.getenv("AEF_TEST_NETWORK"), "true"),
              "set AEF_TEST_NETWORK=true to query the WFS")
  aoi <- sf::st_sfc(.rect(846530, 6687140, 1000, 1000), crs = 2154)
  b <- suppressMessages(bdforet_fetch(aoi))
  expect_gt(nrow(b), 0)
  expect_true(all(c("code_tfv", "tfv") %in% names(b)))
})
