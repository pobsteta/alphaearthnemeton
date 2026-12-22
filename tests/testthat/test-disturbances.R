# Sans reseau : deux annees de tuiles simulees, un carre change entre les deux.

.tuile_annee <- function(dossier, nom, change = NULL, d = 4, seed = 1) {
  r <- terra::rast(xmin = 400000, xmax = 401000, ymin = 5400000, ymax = 5401000,
                   resolution = 10, nlyrs = d, crs = "EPSG:32632")
  set.seed(seed)
  # Foret stable : un vecteur commun plus un petit bruit.
  base <- c(1, 0.2, 0.1, 0)
  v <- matrix(base, terra::ncell(r), d, byrow = TRUE) +
    matrix(stats::rnorm(terra::ncell(r) * d, sd = 0.02), terra::ncell(r), d)
  if (!is.null(change)) v[change, ] <- matrix(c(0, 1, 0, 0.3), length(change), d, byrow = TRUE)
  v <- v / sqrt(rowSums(v^2))
  terra::values(r) <- .quantifier(v)
  names(r) <- sprintf("A%02d", seq_len(d) - 1L)
  f <- file.path(dossier, nom)
  terra::writeRaster(r, f, datatype = "INT1S", NAflag = -128, overwrite = TRUE)
  f
}

test_that("aef_disturbances finds the changed square and names it a fire", {
  withr::with_tempdir({
    gab <- terra::rast(xmin = 400000, xmax = 401000, ymin = 5400000, ymax = 5401000,
                       resolution = 10, crs = "EPSG:32632")
    carre <- as.vector(terra::cells(gab, terra::ext(400400, 400600, 5400400, 5400600)))
    f1 <- .tuile_annee(".", "a.tif", seed = 1)
    f2 <- .tuile_annee(".", "b.tif", change = carre, seed = 2)
    idx <- .index(c(f1, f2), c(2020L, 2021L))
    aoi <- .aoi_dans(400100, 5400100, 800)
    feu <- sf::st_sf(id_feu = "F1", annee = 2021L, geometry = sf::st_transform(
      sf::st_as_sfc(sf::st_bbox(c(xmin = 400380, ymin = 5400380, xmax = 400620, ymax = 5400620),
                                crs = sf::st_crs(32632))), 2154))
    res <- suppressMessages(aef_disturbances(aoi, c(2020, 2021), fires = feu, index = idx,
                                             cache_dir = "c", dir = "out", min_area = 0.5))
    p <- res$pairs[["2020_2021"]]$patches
    expect_s3_class(p, "sf")
    expect_equal(nrow(p), 1)
    expect_equal(p$nature, "Feu")
    expect_equal(p$id_feu, "F1")
    expect_equal(p$numero, "2021-001")
    # 4 ha changes ; la reprojection UTM -> Lambert-93 deplace un peu les bords.
    expect_equal(p$surface_ha, 4, tolerance = 0.1)
    s <- res$summary$paires[[1]]
    expect_equal(s$taches, 1)
    expect_equal(s$feux[[1]]$detecte_dans_contour_ha, p$surface_ha)
    expect_true(all(file.exists(file.path("out", c("changement_2020_2021_l93.tif",
      "perturbations_2020_2021.gpkg", "perturbations.json", "feux_reference.gpkg")))))
    j <- jsonlite::fromJSON("out/perturbations.json", simplifyVector = FALSE)
    expect_equal(j$paires[[1]]$par_type$Feu$nombre, 1)

    skip_if(!nzchar(Sys.which("typst")) && !nzchar(Sys.which("quarto")), "no Typst for the report")
    foret <- sf::st_sf(code_tfv = "FF1-09-09", tfv_g11 = "For\u00eat ferm\u00e9e feuillus",
                       geometry = sf::st_geometry(sf::st_transform(aoi, 2154)))
    suppressMessages(aef_disturbance_report("out", "rapport.pdf", aoi, forest = foret, ign = FALSE))
    expect_gt(file.size("rapport.pdf"), 10000)

    # Sans feu de reference et sans masque : autre changement.
    res2 <- suppressMessages(aef_disturbances(aoi, c(2020, 2021), index = idx, cache_dir = "c"))
    expect_equal(res2$pairs[[1]]$patches$nature, "Autre changement")
    expect_error(aef_disturbances(aoi, 2020, index = idx), "two years")
  })
})

test_that("BDIFF fires are tied to the patch whose area matches", {
  sq <- function(x, l) sf::st_as_sfc(sf::st_bbox(c(xmin = x, ymin = 0, xmax = x + l, ymax = l)))[[1]]
  poly <- sf::st_sf(numero = c("a", "b", "c"),
                    nature = c("Autre changement", "Coupe rase probable", "Feu"),
                    surface_ha = c(1, 4, 6), id_feu = NA_character_, date_feu = NA_character_,
                    commune_feu = NA_character_, source_feu = NA_character_,
                    bdiff_commune = NA_character_,
                    geometry = sf::st_sfc(sq(0, 100), sq(200, 200), sq(500, 245), crs = 2154))
  com <- sf::st_sf(annee = 2020L, numero = "12", date = "2020-07-01 12:00", commune = "X",
                   surface_ha = 5, surface_foret_ha = 4,
                   geometry = sf::st_sfc(sq(-10, 1000), crs = 2154))
  out <- .rattacher_bdiff(poly, com, 0.5)
  # b (4 ha) le plus proche de 5 ha ; a (1 ha) voisin rapproche le total de 5 ; c est un feu.
  expect_equal(out$nature, c("Feu possible (BDIFF)", "Feu possible (BDIFF)", "Feu"))
  expect_equal(out$id_feu[1:2], c("2020-12", "2020-12"))
  expect_true(all(grepl("fiche 2020-12", out$bdiff_commune)))
})

test_that("BDIFF exports and EFFIS answers are read", {
  csv <- paste0("\ufeffAnn\u00e9e;Num\u00e9ro;D\u00e9partement;Code INSEE;Nom de la commune;",
                "Date de premi\u00e8re alerte;Surface parcourue (m2);Surface for\u00eat (m2);Nature\n",
                "2020;1150;21;21661;Velars-sur-Ouche;2020-07-31 14:35:00;360000;183705;Inconnue\n",
                "2019;7;01;1004;Amb\u00e9rieu;19/04/2019 16:50;1000;;Inconnue\n")
  t <- .bdiff_lire(charToRaw(enc2utf8(csv)))
  expect_equal(t$code_insee, c("21661", "01004"))
  expect_equal(t$surface_ha, c(36, 0.1))
  expect_equal(t$surface_foret_ha, c(18.3705, NA))
  expect_equal(t$date, c("2020-07-31 14:35", "2019-04-19 16:50"))
  expect_equal(t$annee, c(2020L, 2019L))

  g <- sf::st_sf(id = "42140", FIREDATE = "2020-07-31 12:30:00", COMMUNE = "Velars",
                 AREA_HA = "26", geometry = sf::st_sfc(sf::st_polygon(list(rbind(
                   c(4.90, 47.32), c(4.91, 47.32), c(4.91, 47.33), c(4.90, 47.33), c(4.90, 47.32))))))
  z <- sf::st_transform(sf::st_as_sfc(sf::st_bbox(c(xmin = 4.8, ymin = 47.2, xmax = 5, ymax = 47.4),
                                                  crs = 4326)), 2154)
  f <- .effis_normaliser(g, z)
  expect_equal(f$annee, 2020L)
  expect_equal(f$surface_source_ha, 26)
  expect_equal(f$id_feu, "42140")
  expect_equal(sf::st_crs(f)$epsg, 2154L)
  expect_equal(nrow(.effis_normaliser(g[0, ], z)), 0)
})

test_that("aef_zone builds a square in Lambert-93", {
  z <- aef_zone(4.9095, 47.3256, 2, "velars")
  expect_equal(as.numeric(sf::st_area(z)), 16e6)
  expect_equal(z$nom, "velars")
  expect_warning(aef_zone(-60, 47), "outside mainland")
})
