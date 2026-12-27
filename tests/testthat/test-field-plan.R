# Carte simulee : trois essences en bandes, confiance croissante vers l'est. Aucun reseau.
.carte_simulee <- function() {
  r <- terra::rast(xmin = 800000, xmax = 802000, ymin = 6500000, ymax = 6502000,
                   resolution = 10, nlyrs = 2, crs = "EPSG:2154")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  cl <- ifelse(xy[, 2] < 6500600, 0L, ifelse(xy[, 2] < 6501700, 1L, 2L))
  conf <- round(30 + 69 * (xy[, 1] - 800000) / 2000)
  cl[xy[, 1] < 800100 & xy[, 2] < 6500100] <- NA
  terra::values(r) <- cbind(cl, conf)
  names(r) <- c("class", "confidence")
  .etiqueter(r, c("Hetre", "Chenes decidus", "Douglas"), c(FALSE, FALSE, TRUE), 2024)
}

test_that("aef_field_plan stratifies, spaces the plots and writes the files", {
  carte <- .carte_simulee()
  withr::with_tempdir({
    p <- aef_field_plan(carte, n = 40, min_per_stratum = 3, spacing = 80, dir = "plan", seed = 3)
    expect_s3_class(p, "sf")
    expect_equal(nrow(p), 40)
    st <- attr(p, "strata")
    expect_equal(nrow(st), 9)
    expect_true(all(st$plots >= 3))
    expect_equal(sum(st$plots), 40)
    d <- sf::st_distance(p)
    diag(d) <- Inf
    expect_gte(min(as.numeric(d)), 80)
    # Placettes au coeur de bandes homogenes : jamais a 10 m d'une limite d'essence.
    expect_true(all(abs(p$y - 6500600) > 10 & abs(p$y - 6501700) > 10))
    # Poids : somme des poids = pixels tires de chaque strate.
    w <- tapply(p$weight, p$stratum, sum)
    expect_equal(as.numeric(w[st$stratum]), st$pixels)
    expect_true(all(c("lon", "lat", "observed_species") %in% names(p)))
    expect_true(all(file.exists(file.path("plan", c("placettes.gpkg", "placettes.csv",
                                                    "strates.csv", "LISEZMOI.txt")))))
    p2 <- aef_field_plan(carte, n = 40, min_per_stratum = 3, spacing = 80, seed = 3)
    expect_equal(p2$id, p$id)
    expect_equal(sf::st_coordinates(p2), sf::st_coordinates(p))
  })
})

test_that("aef_field_plan restricts to parcels and copies their attributes", {
  carte <- .carte_simulee()
  ugf <- sf::st_sf(ugf = c("A", "B"), geometry = sf::st_sfc(
    sf::st_polygon(list(rbind(c(800000, 6500000), c(801000, 6500000), c(801000, 6502000),
                              c(800000, 6502000), c(800000, 6500000)))),
    sf::st_polygon(list(rbind(c(801500, 6501000), c(802000, 6501000), c(802000, 6502000),
                              c(801500, 6502000), c(801500, 6501000)))), crs = 2154))
  p <- suppressWarnings(aef_field_plan(carte, n = 20, min_per_stratum = 1, spacing = 50, parcels = ugf))
  expect_true(all(p$ugf %in% c("A", "B")))
  expect_true(all(p$x < 801000 | p$x > 801500))
})

test_that("aef_field_accuracy weights the plots by the area of their stratum", {
  p <- data.frame(stratum = c("H | a", "H | a", "D | a", "D | a"), species = c("H", "H", "D", "D"),
                  weight = c(90, 90, 10, 10), observed_species = c("H", "D", "D", NA))
  a <- aef_field_accuracy(p)
  expect_equal(a$plots, 3)
  # Strate H : 180 pixels, 1 sur 2 juste ; strate D : 20 pixels, 1 sur 1 juste.
  expect_equal(unname(a$overall["accuracy"]), round((180 * 0.5 + 20 * 1) / 200, 3))
  h <- a$by_species[a$by_species$species == "H", ]
  expect_equal(h$users_accuracy, 0.5)
  d <- a$by_species[a$by_species$species == "D", ]
  # Placette D non visitee : son poids passe a la placette D visitee (20 pixels).
  expect_equal(d$producers_accuracy, round(20 / (90 + 20), 3))
  expect_error(aef_field_accuracy(transform(p, observed_species = NA)), "No plot")
})
