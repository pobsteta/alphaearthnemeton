# A priori par code BD Foret V2 du pixel. Donnees simulees, aucun reseau.

test_that("aef_code_prior learns the ratio P(class | code) / P(class)", {
  d <- data.frame(class = c(rep("Bouleau", 30), rep("Chene", 70)),
                  code_v2 = c(rep("FF1-49-49", 25), rep("FF1-00-00", 5), rep("FF1G01-01", 60), rep("FF1-00-00", 10)))
  p <- aef_code_prior(d, c("Bouleau", "Chene", "Hetre"), alpha = 1, smooth = 0)
  expect_s3_class(p, "aef_code_prior")
  expect_equal(p$points, 100)
  w <- p$weights
  # FF1-49-49 : que du bouleau ; P(bouleau) = 0.3 -> rapport 1 / 0.3.
  expect_equal(w["FF1-49-49", "Bouleau"], 1 / 0.3)
  expect_equal(w["FF1-49-49", "Chene"], 0)
  expect_equal(w["FF1-00-00", "Chene"], (10 / 15) / 0.7)
  # Classe sans point : poids 1.
  expect_true(all(w[, "Hetre"] == 1))
  # Lissage : un code vers 1 ; alpha 0 : tout a 1.
  expect_lt(aef_code_prior(d, alpha = 1, smooth = 50)$weights["FF1-49-49", "Bouleau"], 1 / 0.3)
  expect_true(all(aef_code_prior(d, alpha = 0)$weights == 1))
  expect_error(aef_code_prior(d[, "class", drop = FALSE]), "columns")
  # Poids par pixel : 1 pour un code inconnu (0) ou absent.
  pp <- .poids_code(p, c(match("FF1-49-49", rownames(w)), 0L, NA), c("Chene", "Bouleau", "Hetre"))
  expect_equal(pp[1, ], c(Chene = 0, Bouleau = 1 / 0.3, Hetre = 1))
  expect_true(all(pp[2:3, ] == 1))
})

test_that("aef_species_prior gives the neutral classes the geometric mean", {
  b <- sf::st_sf(code_tfv = c("FF1-09-09", "FF1G01-01"), tfv = c("Hetre pur", "Chenes decidus purs"),
                 geometry = sf::st_sfc(sf::st_buffer(sf::st_point(c(0, 0)), 100),
                                       sf::st_buffer(sf::st_point(c(1000, 0)), 50), crs = 2154))
  cl <- c("Hetre", "Chenes decidus", "Bouleau")
  a <- aef_species_prior(b, cl[1:2])
  n <- aef_species_prior(b, cl, neutral = "Bouleau")
  expect_equal(n[1:2], a, ignore_attr = TRUE)
  expect_equal(unname(n["Bouleau"]), exp(mean(log(a))))
  expect_lt(aef_species_prior(b, cl)["Bouleau"], n["Bouleau"])
  expect_error(aef_species_prior(b, cl, neutral = cl), "every class")
})

test_that("aef_predict_species applies the code prior of the BD Foret V2 polygons", {
  withr::with_tempdir({
    idx <- .index(.tuile(".", "a.tif", 400000, 5400000), 2024L)
    v <- .vecteurs_unitaires(600, 4, 2)
    d <- as.data.frame(v)
    names(d) <- sprintf("A%02d", 0:3)
    d$class <- factor(ifelse(d$A00 < 0, "Beech", ifelse(d$A01 < 0, "Larch", "Spruce")))
    d$conifer <- d$class != "Beech"
    d$forest <- paste0("f", rep_len(1:30, 600))
    m <- aef_species_model(d, trees = 50)
    aoi <- .aoi_dans(400050, 5400050, 300)
    foret <- sf::st_sf(code_tfv = "FF2-63-63", geometry = sf::st_buffer(sf::st_centroid(aoi), 120))
    # Le code FF2-63-63 n'a que du meleze (Larch) dans les points d'apprentissage.
    d$code_v2 <- ifelse(d$class == "Larch", "FF2-63-63", "FF1-00-00")
    cp <- aef_code_prior(d, m$classes, alpha = 3)
    sans <- suppressMessages(aef_predict_species(m, aoi, 2024, forest = foret, index = idx, cache_dir = "c"))
    avec <- suppressMessages(aef_predict_species(m, aoi, 2024, forest = foret, index = idx, cache_dir = "c",
                                                 code_prior = cp))
    a <- terra::values(sans$class, mat = FALSE)
    b <- terra::values(avec$class, mat = FALSE)
    expect_equal(is.na(a), is.na(b))
    larch <- match("Larch", m$classes) - 1L
    expect_gt(mean(b == larch, na.rm = TRUE), mean(a == larch, na.rm = TRUE))
    # Une classe a probabilite nulle reste nulle : seuls les pixels ou le meleze est possible basculent.
    cf <- terra::values(avec$confidence, mat = FALSE)
    expect_true(all(cf[!is.na(cf)] <= 100))
    expect_match(.tags(avec)$PRIOR_CODE_V2, "codes BD Foret V2")
    expect_error(aef_predict_species(m, aoi, 2024, index = idx, cache_dir = "c", code_prior = cp), "needs")
  })
})
