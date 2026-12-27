# Donnees simulees, aucun reseau. Utilise .tuile(), .index(), .aoi_dans() de helper-aef.R.

# Trois classes lisibles sur A00 et A01 : feuillu si A00 < 0, sinon deux resineux.
.jeu <- function(n = 300, seed = 2) {
  v <- .vecteurs_unitaires(n, 4, seed)
  d <- as.data.frame(v)
  names(d) <- sprintf("A%02d", 0:3)
  cl <- ifelse(d$A00 < 0, "Beech", ifelse(d$A01 < 0, "Larch", "Spruce"))
  d$class <- factor(cl, levels = c("Beech", "Larch", "Spruce"))
  d$conifer <- d$class != "Beech"
  d$forest <- paste0("f", rep_len(1:30, n))
  d
}

test_that("aef_merge_classes merges, drops and reorders", {
  d <- .jeu()
  expect_message(m <- aef_merge_classes(d, merge = list(Conifers = c("larch", "Spruce"))),
                 "merged")
  expect_equal(levels(m$class), c("Beech", "Conifers"))
  expect_message(m <- aef_merge_classes(d, exclude = "Larch"), "dropped")
  expect_false("Larch" %in% m$class)
  expect_error(aef_merge_classes(d, exclude = "Oak"), "Unknown")
  expect_warning(suppressMessages(aef_merge_classes(d, merge = list(Mix = c("Beech", "Larch")))),
                 "broadleaves and conifers")
})

test_that("aef_species_model learns, and the importance points at A00 and A01", {
  d <- .jeu(600)
  m <- aef_species_model(d, trees = 100)
  expect_s3_class(m, "aef_species_model")
  expect_equal(m$classes, c("Beech", "Larch", "Spruce"))
  expect_equal(unname(m$conifer), c(FALSE, TRUE, TRUE))
  neuf <- .jeu(300, seed = 3)
  p <- m$classes[max.col(.probas(m, neuf), "first")]
  expect_gt(mean(p == neuf$class), 0.85)
  imp <- aef_dimension_importance(m, neuf, repeats = 2)
  expect_setequal(imp$dimension[1:2], c("A00", "A01"))
  expect_equal(sum(imp$rf), 1)
  expect_true(all(c("loss_beech", "gap_spruce") %in% names(imp)))
  expect_lt(imp$gap_beech[imp$dimension == "A00"], 0)
})

test_that("map, products and checks run end to end on simulated tiles", {
  withr::with_tempdir({
    idx <- .index(.tuile(".", "a.tif", 400000, 5400000), 2024L)
    m <- aef_species_model(.jeu(600), trees = 50)
    aoi <- .aoi_dans(400050, 5400050, 300)
    foret <- sf::st_sf(code_tfv = c("FF1-00", "LA4"),
                       geometry = c(sf::st_buffer(sf::st_centroid(aoi), 120),
                                    sf::st_buffer(sf::st_centroid(aoi), 400)))
    carte <- suppressMessages(aef_predict_species(m, aoi, 2024, forest = foret,
                                                  index = idx, cache_dir = "c"))
    expect_equal(names(carte), c("class", "confidence"))
    cl <- terra::values(carte$class, mat = FALSE)
    expect_true(any(!is.na(cl)))
    expect_true(all(cl %in% c(0:2, NA)))
    # Seul le disque de 120 m est de la foret (LA4 exclu).
    expect_lt(sum(!is.na(cl)) * 100, pi * 130^2)
    expect_gt(sum(!is.na(cl)) * 100, pi * 110^2)
    conf <- terra::values(carte$confidence, mat = FALSE)
    expect_true(all(conf[!is.na(cl)] >= 33 & conf[!is.na(cl)] <= 100))

    # Les pixels predits sont bien ceux du modele.
    emb <- suppressMessages(aef_fetch(aoi, 2024, index = idx, cache_dir = "c"))
    i <- which(!is.na(cl))[1:20]
    v <- as.data.frame(terra::values(emb)[i, , drop = FALSE])
    expect_equal(cl[i], max.col(.probas(m, v), "first") - 1L)

    parc <- sf::st_sf(id = 1:2, geometry = sf::st_make_grid(aoi, n = c(2, 1)))
    res <- suppressMessages(aef_species_products(carte, parc, "out", window = 3, min_area = 0.05))
    f <- list.files("out")
    expect_true(all(c("essences_2024_l93.tif", "confiance_2024_l93.tif",
                      "essences_2024_lissee_l93.tif", "essences_2024_polygones.gpkg",
                      "parcelles_essences_2024.gpkg", "produits.json", "LISEZMOI.txt",
                      "essences_2024_l93.qml") %in% f))
    relue <- aef_read_species_map("out/essences_2024_l93.tif")
    expect_equal(terra::levels(relue$class)[[1]]$class, m$classes)
    expect_equal(sum(!is.na(terra::values(relue$class))), sum(!is.na(cl)))
    p <- sf::st_read("out/parcelles_essences_2024.gpkg", quiet = TRUE)
    expect_equal(sum(p$surface_classee_ha), sum(!is.na(cl)) * 0.01, tolerance = 1e-6)
    ha <- p[, grep("^ha_", names(p))]
    expect_equal(unname(rowSums(sf::st_drop_geometry(ha))), p$surface_classee_ha, tolerance = 1e-6)
    expect_equal(sum(res$polygons$surface_ha), sum(!is.na(cl)) * 0.01, tolerance = 0.01)

    oso <- terra::rast(carte)
    terra::values(oso) <- 16L
    ch <- aef_check_species_map(relue, bdforet = sf::st_sf(tfv = "For\u00eat ferm\u00e9e", geometry = sf::st_geometry(foret[1, ])),
                                oso = oso)
    expect_equal(ch$bdforet$TOTAL[ch$bdforet$tfv == "TOTAL"], sum(!is.na(cl)) * 0.01, tolerance = 0.05)
    expect_equal(sum(ch$oso_agreement$surface_ha), sum(!is.na(cl)) * 0.01, tolerance = 0.05)
    expect_equal(sum(ch$confidence$surface_ha), sum(!is.na(cl)) * 0.01, tolerance = 0.05)

    skip_if(!nzchar(Sys.which("typst")) && !nzchar(Sys.which("quarto")), "no Typst for the report")
    suppressMessages(aef_species_report("out", "rapport.pdf", zone_name = "test", model = m,
                                        check = ch, training = .jeu(600)))
    expect_gt(file.size("rapport.pdf"), 10000)
    tr <- .jeu(600)
    tr$carre <- sprintf("C%02d", seq_len(nrow(tr)) %% 7)
    suppressMessages(aef_species_report("out", "rapport_nat.pdf", zone_name = "test", source = "national",
                                        model = m, check = ch, training = tr,
                                        lidar = list(
                                          summary = data.frame(model = c("AlphaEarth", "AlphaEarth + LiDAR"), n_patches = 300,
                                                               n_forests = 30, oa = c(0.6, 0.65), bacc = c(0.6, 0.63),
                                                               bacc_low = c(0.55, 0.58), bacc_high = c(0.65, 0.68)),
                                          gain = data.frame(gain = 0.03, gain_low = 0.01, gain_high = 0.05),
                                          by_class = data.frame(model = rep(c("AlphaEarth", "AlphaEarth + LiDAR"), each = 3),
                                                                class = rep(m$classes, 2), n_patches = 100,
                                                                recall = c(0.6, 0.5, 0.7, 0.65, 0.6, 0.66))),
                                        settings = list(squares = 7, exclusion_m = 500, v3_points = 50, v3_squares = 3)))
    expect_gt(file.size("rapport_nat.pdf"), 10000)

    parc$ug_id <- c("a", "b")
    u <- suppressMessages(aef_ugf_sheets("out", "fiches.pdf", parc, ign = FALSE, zone_name = "test"))
    expect_equal(sort(u$ugf), c("a", "b"))
    expect_equal(sum(u$surface_classee_ha), sum(res$parcels$surface_classee_ha), tolerance = 1e-6)
    expect_true(file.exists("out/ugf_essences_2024.gpkg"))
    expect_gt(file.size("fiches.pdf"), 10000)
  })
})

test_that("the majority filter keeps ties and ignores empty pixels", {
  v <- c(1, 1, 1,
         1, 2, 1,
         NA, 1, 2)
  out <- .majoritaire(v, 3, 3, 3)
  expect_equal(out[5], 1)
  expect_true(is.na(out[7]))
  expect_equal(.majoritaire(v, 3, 3, 1), v)
})

test_that("aef_species_prior weighs the classes by their BD Foret area", {
  carre <- function(x, cote) sf::st_polygon(list(rbind(c(x, 0), c(x + cote, 0), c(x + cote, cote), c(x, cote), c(x, 0))))
  b <- sf::st_sf(code_tfv = c("FF1-09-09", "FF2G61-61", "FF1-00-00"),
                 tfv = c("For\u00eat ferm\u00e9e de h\u00eatre pur", "For\u00eat ferm\u00e9e de sapin ou \u00e9pic\u00e9a", "M\u00e9lange"),
                 geometry = sf::st_sfc(carre(0, 300), carre(1000, 100), carre(2000, 500), crs = 2154))
  cl <- c("H\u00eatre", "Sapin ou \u00e9pic\u00e9a", "M\u00e9l\u00e8ze")
  p <- aef_species_prior(b, cl, alpha = 1, smooth = 0)
  expect_equal(as.numeric(attr(p, "area_ha")), c(9, 1, 0))
  expect_equal(as.numeric(p), c(0.9, 0.1, 0))
  p <- aef_species_prior(b, cl, alpha = 0.5, smooth = 0.03)
  expect_equal(as.numeric(p), sqrt(0.97 * c(0.9, 0.1, 0) + 0.01))
  p <- aef_species_prior(b, c("R\u00e9sineux", "H\u00eatre"), merge = list("R\u00e9sineux" = "Sapin ou \u00e9pic\u00e9a"),
                         alpha = 1, smooth = 0)
  expect_equal(as.numeric(p), c(0.1, 0.9))

  q <- .ponderer(matrix(c(0.5, 0.5, 0.2, 0.8), 2, byrow = TRUE), c(3, 1))
  expect_equal(q, matrix(c(0.75, 0.25, 0.6 / 1.4, 0.8 / 1.4), 2, byrow = TRUE))

  withr::with_tempdir({
    idx <- .index(.tuile(".", "a.tif", 400000, 5400000), 2024L)
    m <- aef_species_model(.jeu(600), trees = 50)
    aoi <- .aoi_dans(400050, 5400050, 300)
    pr <- c(Beech = 1, Larch = 1e-6, Spruce = 1e-6)
    carte <- suppressMessages(aef_predict_species(m, aoi, 2024, index = idx, cache_dir = "c", prior = pr))
    cl <- terra::values(carte$class, mat = FALSE)
    sans <- suppressMessages(aef_predict_species(m, aoi, 2024, index = idx, cache_dir = "c"))
    cl0 <- terra::values(sans$class, mat = FALSE)
    expect_gt(mean(cl == 0L, na.rm = TRUE), mean(cl0 == 0L, na.rm = TRUE))
    emb <- suppressMessages(aef_fetch(aoi, 2024, index = idx, cache_dir = "c"))
    i <- which(!is.na(cl))
    v <- as.data.frame(terra::values(emb)[i, , drop = FALSE])
    expect_equal(cl[i], max.col(.ponderer(.probas(m, v), pr), "first") - 1L)
    expect_match(.tags(carte)$PRIOR, "^Beech 1.000; Larch 0.000")
    expect_error(aef_predict_species(m, aoi, 2024, prior = c(Beech = 1)), "every class")
  })
})
