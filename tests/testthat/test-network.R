# Donnees simulees, aucun reseau. Utilise .tuile(), .index(), .aoi_dans() de helper-aef.R.

# Deux annees : la classe depend du signe de A00 en 2023 et en 2024.
.jeu2 <- function(n = 600, seed = 2) {
  un <- function(s) {
    d <- as.data.frame(.vecteurs_unitaires(n, 4, s))
    stats::setNames(d, sprintf("A%02d", 0:3))
  }
  a <- un(seed)
  b <- un(seed + 100)
  cl <- factor(ifelse(a$A00 < 0, "Beech", ifelse(b$A00 < 0, "Larch", "Spruce")),
               levels = c("Beech", "Larch", "Spruce"))
  t <- data.frame(patch_id = sprintf("p%04d", seq_len(n)), class = cl, conifer = cl != "Beech",
                  forest = paste0("f", rep_len(1:30, n)))
  list(`2024` = cbind(t, b), `2023` = cbind(t, a))
}

test_that("aef_bind_years puts the years side by side, sample by sample", {
  l <- .jeu2(50)
  l[["2024"]] <- l[["2024"]][c(50:2), ]
  expect_message(d <- aef_bind_years(l), "1 sample")
  expect_equal(nrow(d), 49)
  expect_equal(grep("^A", names(d), value = TRUE),
               c(sprintf("A%02d_2023", 0:3), sprintf("A%02d_2024", 0:3)))
  k <- match(d$patch_id, l[["2023"]]$patch_id)
  expect_equal(d$A01_2023, l[["2023"]]$A01[k])
  expect_equal(d$A01_2024, l[["2024"]]$A01[match(d$patch_id, l[["2024"]]$patch_id)])
  expect_equal(as.character(d$class), as.character(l[["2023"]]$class[k]))
  expect_equal(.annees_dimensions(.dimensions(names(d))), 2023:2024)

  expect_error(aef_bind_years(l[1]), "at least two")
  expect_error(aef_bind_years(unname(l)), "named by year")
  l[["2024"]]$class <- rev(l[["2024"]]$class)
  expect_error(suppressMessages(aef_bind_years(l)), "same class")
})

test_that("a network learns, its probabilities sum to 1 and it is reproducible", {
  d <- aef_bind_years(.jeu2())
  neuf <- aef_bind_years(.jeu2(400, seed = 7))
  x <- .dimensions(names(d))
  r <- .reseau(d[x], d$class, rep(1, nrow(d)), seed = 1)
  p <- .predire_reseau(r, neuf[x])
  expect_equal(rowSums(p), rep(1, nrow(neuf)))
  expect_gt(mean(colnames(p)[max.col(p)] == neuf$class), 0.9)
  expect_equal(.reseau(d[x], d$class, rep(1, nrow(d)), seed = 1), r)
  # Une dimension constante ne casse pas la normalisation.
  d$A03_2024 <- 0
  expect_false(anyNA(.predire_reseau(.reseau(d[x], d$class, rep(1, nrow(d)), seed = 1), neuf[x])))
})

test_that("the ensemble is the mean of the forest and of the networks", {
  d <- aef_bind_years(.jeu2())
  m <- aef_species_model(d, trees = 50, networks = 2)
  expect_equal(m$years, 2023:2024)
  expect_output(print(m), "2 neural network")
  p <- .probas(m, d)
  expect_equal(p, (.probas(m, d, networks = FALSE) + .probas_reseaux(m$networks, d[m$features], m$classes)) / 2)
  expect_equal(rowSums(p), rep(1, nrow(d)))
  expect_length(aef_species_model(d, trees = 10)$networks, 0)
  expect_error(aef_species_model(d, trees = 10, networks = -1), "networks")

  b <- aef_rf_benchmark(d, folds = 3, trees = 50, bootstrap = 10, networks = 1)
  expect_setequal(b$summary$model, c("direct", "hierarchical", "ensemble"))
  expect_gt(b$summary$oa[b$summary$model == "ensemble"], 0.85)
})

test_that("extraction and map read every year of the model", {
  withr::with_tempdir({
    idx <- .index(c(.tuile(".", "a.tif", 400000, 5400000, seed = 1),
                    .tuile(".", "b.tif", 400000, 5400000, seed = 2)), 2023:2024)
    aoi <- .aoi_dans(400050, 5400050, 200)
    u <- sf::st_sf(id = 1, geometry = sf::st_buffer(sf::st_centroid(aoi), 60))
    e <- suppressMessages(aef_extract(u, 2024:2023, index = idx, cache_dir = "c"))
    expect_named(e, c(sprintf("A%02d_2023", 0:3), sprintf("A%02d_2024", 0:3), "n_pixels"))
    seul <- suppressMessages(aef_extract(u, 2024, index = idx, cache_dir = "c"))
    expect_equal(e$A02_2024, seul$A02)

    m <- aef_species_model(aef_bind_years(.jeu2()), trees = 50, networks = 1)
    carte <- suppressMessages(aef_predict_species(m, aoi, 2024, index = idx, cache_dir = "c"))
    r <- suppressMessages(aef_fetch(aoi, 2023:2024, index = idx, cache_dir = "c"))
    v <- do.call(cbind, lapply(c("2023", "2024"), function(a) {
      stats::setNames(as.data.frame(terra::values(r[[a]])), paste0(names(r[[a]]), "_", a))
    }))
    cl <- terra::values(carte$class, mat = FALSE)
    i <- which(!is.na(cl))
    expect_gt(length(i), 100)
    expect_equal(cl[i], max.col(.probas(m, v[i, ]), "first") - 1L)
    expect_equal(.tags(carte)$ANNEES_MODELE, "2023, 2024")
    expect_equal(.tags(carte)$ANNEE_EMBEDDINGS, "2024")
    expect_error(aef_predict_species(m, aoi, 2022, index = idx), "years of the model")
  })
})
