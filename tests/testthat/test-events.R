# Sans reseau : scenes Sentinel-2 simulees, 60 x 60 pixels de 20 m.

.g20 <- function() terra::rast(xmin = 846000, xmax = 847200, ymin = 6686000, ymax = 6687200,
                               resolution = 20, crs = "EPSG:2154")
.carre <- function(x0, y0, c) sf::st_sfc(sf::st_polygon(list(rbind(
  c(x0, y0), c(x0 + c, y0), c(x0 + c, y0 + c), c(x0, y0 + c), c(x0, y0)))), crs = 2154)
.dans <- function(p, g = .g20()) !is.na(terra::values(terra::rasterize(terra::vect(p), g), mat = FALSE))

# NBR voulu -> B8A = 3000 et B12 = 3000 (1 - n) / (1 + n).
.scene <- function(dossier, nom, nbr, nuage = NULL, offset = 0) {
  g <- .g20()
  d <- file.path(dossier, nom)
  dir.create(d, recursive = TRUE)
  scl <- rep(4, terra::ncell(g))
  if (!is.null(nuage)) scl[nuage] <- 9
  ecrit <- function(v, f) terra::writeRaster(terra::setValues(g, v), file.path(d, f), overwrite = TRUE)
  ecrit(rep(3000, terra::ncell(g)) + offset, "B8A.tif")
  ecrit(3000 * (1 - nbr) / (1 + nbr) + offset, "B12.tif")
  ecrit(scl, "SCL.tif")
  d
}

.carte_ess <- function() {
  g <- terra::disagg(.g20(), 2)
  r <- c(terra::setValues(g, rep(c(0, 1), each = terra::ncell(g) / 2)), terra::init(g, 90))
  names(r) <- c("class", "confidence")
  .etiqueter(r, c("Ch\u00eanes", "H\u00eatre"), c(FALSE, FALSE), 2024, "none", "2026-01-01")
}

feu_p <- .carre(846100, 6686100, 300)
coupe_p <- .carre(846800, 6686800, 100)
faux_p <- .carre(846100, 6686800, 100)
group_p <- .carre(846400, 6686800, 100)

.scenes_test <- function(dossier) {
  n <- terra::ncell(.g20())
  for (an in 2022:2026) for (j in c("0615", "0720", "0825")) {
    nbr <- rep(0.6, n)
    if (an >= 2025 || (an == 2024 && j == "0825")) nbr[.dans(coupe_p)] <- 0.1
    if (an == 2026 && j == "0825") nbr[.dans(feu_p)] <- 0.0
    if (an == 2026 && j == "0825") nbr[.dans(.carre(846400, 6686100, 100))] <- 0.42
    .scene(dossier, sprintf("SENTINEL2A_%d%s-104808-490_L2A_T31TFN_C", an, j), nbr)
  }
  # Nuageuse, juste apres le feu : ne doit pas servir.
  .scene(dossier, "SENTINEL2B_20260812-104808-490_L2A_T31TFN_C", rep(0.6, n), nuage = seq_len(n))
}

.radar_test <- function() {
  g <- terra::rast(.carte_ess(), nlyrs = 1L)
  o <- d <- rep(NA_real_, terra::ncell(g))
  pose <- function(p, id, date) {
    k <- which(.dans(p, g))
    o[k] <<- id
    d[k] <<- rep_len(date, length(k))
  }
  pose(feu_p, 1, c(19058, 26213, 22100, 24050))
  pose(coupe_p, 2, c(19058, 24230, 22100, 21050))
  pose(faux_p, 3, c(19058, 23100, 21100, 25050))
  pose(group_p, 4, 23100)
  r <- c(terra::setValues(g, o), terra::setValues(g, d))
  r
}

test_that("aef_nbr masks clouds and removes the ESA offset only when due", {
  withr::with_tempdir({
    n <- terra::ncell(.g20())
    v <- function(d) terra::values(aef_nbr(d), mat = FALSE)
    a <- v(.scene(".", "SENTINEL2A_20260720-104808-490_L2A_T31TFN_C", rep(0.5, n), nuage = 1:10))
    expect_true(all(is.na(a[1:10])))
    expect_equal(a[11:n], rep(0.5, n - 10), tolerance = 1e-5)
    # Traite apres le 25 janvier 2022, sans numero de version : +1000 retire.
    b <- v(.scene(".", "S2B_MSIL2A_20250814T103629_R008_T31TFN_20250814T114103", rep(0.5, n), offset = 1000))
    expect_equal(b, rep(0.5, n), tolerance = 1e-5)
    b <- v(.scene(".", "S2B_MSIL2A_20210814T103629_N0301_R008_T31TFN_20210814T114103", rep(0.5, n)))
    expect_equal(b, rep(0.5, n), tolerance = 1e-5)
    expect_error(aef_nbr("absent"), "must hold")
  })
})

test_that(".coupe_nbr counts the pixels that fall, near the radar year", {
  j <- as.Date(as.vector(outer(c("06-15", "07-20", "08-25"), 2019:2024, function(m, a) paste(a, m, sep = "-"))))
  j <- sort(j)
  coupe <- ifelse(j >= as.Date("2022-07-01"), 0.2, 0.65)
  vert <- rep(0.65, length(j))
  serie <- function(n) rbind(matrix(coupe, n, length(j), byrow = TRUE),
                             matrix(vert, 10 - n, length(j), byrow = TRUE))
  # 3 pixels sur 10 suffisent, 2 non ; les dates viennent de ces 3 pixels.
  r <- .coupe_nbr(j, serie(3), 2022)
  expect_true(r$confirmee)
  expect_equal(r$part, 0.3)
  expect_equal(which(r$tombe), 1:3)
  expect_equal(r$debut, as.Date("2022-06-15"))
  expect_equal(r$fin, as.Date("2022-07-20"))
  expect_false(.coupe_nbr(j, serie(2), 2022)$confirmee)
  # A un an pres de la date du radar ; toutes les annees si elle manque.
  expect_true(.coupe_nbr(j, serie(3), 2023)$confirmee)
  expect_false(.coupe_nbr(j, serie(3), 2019)$confirmee)
  expect_true(.coupe_nbr(j, serie(3), NA)$confirmee)
  # Ni les feuilles tombees d'octobre, ni la repousse, ne donnent la date.
  k <- as.Date(c("2021-07-15", "2021-10-20", "2022-06-15", "2022-08-01", "2022-10-20",
                 "2023-07-15", "2024-07-15", "2024-10-20"))
  x <- .coupe_nbr(k, rbind(c(0.65, 0.2, 0.65, 0.2, 0.1, 0.6, 0.65, 0.2)), 2022)
  expect_equal(x$debut, as.Date("2022-06-15"))
  expect_equal(x$fin, as.Date("2022-08-01"))
  # Reboisement rapide : un seul ete bas suffit.
  bref <- ifelse(format(j, "%Y") == "2022", 0.3, 0.65)
  expect_true(.coupe_nbr(j, rbind(bref, bref), 2022)$confirmee)
  # Le creux d'hiver ne compte pas ; une serie vide n'est pas couverte.
  expect_null(.coupe_nbr(as.Date("2022-01-10"), matrix(0.1)))
  expect_null(.coupe_nbr(j, matrix(NA_real_, 2, length(j))))
  expect_null(.coupe_nbr(j, serie(3), 2030))
})

test_that("a dry summer of the whole forest is not a cut", {
  j <- as.Date(sprintf("%d-07-15", 2019:2024))
  sec <- c(0.65, 0.65, 0.65, 0.45, 0.65, 0.65)
  zone <- matrix(sec, 5, 6, byrow = TRUE)
  recul <- .recul_foret(.etes(j, matrix(sec, 300, 6, byrow = TRUE)))
  expect_equal(unname(recul), c(0, 0.2, 0.2, 0, 0), tolerance = 1e-9)
  expect_true(.coupe_nbr(j, zone, 2022)$confirmee)
  expect_false(.coupe_nbr(j, zone, 2022, recul = recul)$confirmee)
  # Trop peu de foret autour : pas de correction.
  expect_true(all(.recul_foret(.etes(j, matrix(sec, 50, 6, byrow = TRUE))) == 0))
})

test_that("aef_events names, dates and measures each event", {
  withr::with_tempdir({
    .scenes_test("s2")
    feux <- sf::st_sf(debut = "2026-07-29 13:42:00", geometry = .carre(846080, 6686080, 440))
    icd <- c(terra::init(.g20(), 0), terra::init(.g20(), NA))
    names(icd) <- c("niveau", "mois_alerte")
    k <- which(.dans(.carre(846800, 6686100, 200)) | .dans(feu_p))
    icd[["niveau"]][k] <- 3
    icd[["mois_alerte"]][k] <- 6
    e <- aef_events(.carte_ess(), "s2", fires = feux, radar = .radar_test(), icd = icd,
                    icd_year = 2026, min_fire = 1, dir = "sortie")
    expect_equal(e$fires$image_avant, as.Date("2026-07-20"))
    expect_equal(e$fires$image_apres, as.Date("2026-08-25"))
    expect_equal(e$zones$decision[1:3], c("feu", "coupe rase", "\u00e9cart\u00e9e"))
    expect_match(e$zones$decision[4], "sans baisse")
    s <- tapply(e$areas$surface_ha, e$areas$evenement, sum)
    expect_equal(s[["Feu"]], 9)
    expect_equal(s[["Feu l\u00e9ger probable"]], 1)
    expect_equal(s[["Coupe rase"]], 1)
    expect_equal(s[["D\u00e9p\u00e9rissement possible (ICD)"]], 4)
    expect_equal(s[["\u00c0 v\u00e9rifier (radar seul)"]], 1)
    expect_equal(sum(e$areas$surface_ha), 144)
    p <- e$polygons
    expect_equal(sum(p$surface_ha), 144, tolerance = 1e-6)
    d <- function(x) unique(sf::st_drop_geometry(p[p$evenement == x, c("date_debut", "date_fin")]))
    expect_equal(d("Feu")$date_debut, as.Date("2026-07-29"))
    expect_equal(d("Coupe rase")$date_debut, as.Date("2024-07-20"))
    expect_equal(d("Coupe rase")$date_fin, as.Date("2024-08-25"))
    expect_equal(d("D\u00e9p\u00e9rissement possible (ICD)")$date_fin, as.Date("2026-06-30"))
    expect_true(all(file.exists(file.path("sortie", c("evenements.tif", "evenements.gpkg",
                                                      "surfaces_ha.csv", "zones_radar.csv")))))
    expect_true(file.exists(aef_events_plot(e, "e.png", fires = feux, title = "Essai")))
    # Zone coupee de la carte.
    e2 <- aef_events(.carte_ess(), "s2", aoi = .carre(846000, 6686000, 600))
    expect_equal(sum(e2$areas$surface_ha), 36)
    expect_equal(unique(e2$areas$evenement), "Rien signal\u00e9")
    expect_null(e2$zones)
  })
})

test_that("a radar patch outside Sentinel-2 stays to be checked, bad input is refused", {
  withr::with_tempdir({
    n <- terra::ncell(.g20())
    for (a in 2022:2024) .scene("s2", sprintf("SENTINEL2A_%d0715-104808-490_L2A_T31TFN_C", a),
                               rep(0.6, n), nuage = which(.dans(faux_p)))
    e <- aef_events(.carte_ess(), "s2", radar = .radar_test())
    expect_match(e$zones$decision[3], "hors Sentinel-2")
    expect_true(is.na(e$zones$date_debut[3]))
    expect_error(aef_events(.carte_ess(), "rien"), "existing directory")
    expect_error(aef_events(.carte_ess(), "s2", dnbr = c(0.3, 0.1)), "increasing")
    expect_error(aef_events(.carte_ess(), "s2", fires = sf::st_sf(geometry = feu_p)), "debut")
    expect_error(aef_events(.carte_ess(), "s2", radar = "."), "objets.tif")
    expect_error(aef_events(.carte_ess(), "s2", icd = .g20(), icd_year = 2026), "niveau")
  })
})

# Dates SUFOSAT sur la grille de 10 m ; INT4U et 0 hors coupe, comme le fichier publie.
.sufosat_test <- function(..., fichier = "sufosat.tif") {
  g <- terra::disagg(.g20(), 2)
  v <- rep(0, terra::ncell(g))
  for (x in list(...)) v[.dans(x[[1]], g)] <- x[[2]]
  terra::writeRaster(terra::setValues(g, v), fichier, datatype = "INT4U", NAflag = 0, overwrite = TRUE)
  fichier
}

test_that("the published SUFOSAT map confirms cuts, only where it sees them", {
  withr::with_tempdir({
    .scenes_test("s2")
    # Moitie de la zone ecartee, coin de la zone a verifier, deux taches seules.
    moitie <- sf::st_sfc(sf::st_polygon(list(rbind(c(846100, 6686800), c(846200, 6686800),
      c(846200, 6686850), c(846100, 6686850), c(846100, 6686800)))), crs = 2154)
    s <- .sufosat_test(list(moitie, 23150), list(.carre(846400, 6686800, 40), 23100),
                       list(.carre(846900, 6686100, 60), 22200))
    e0 <- aef_events(.carte_ess(), "s2", radar = .radar_test())
    e <- aef_events(.carte_ess(), "s2", radar = .radar_test(), sufosat = s)
    expect_equal(e0$zones$part_sufosat, rep(NA_real_, 4))
    expect_equal(e$zones$part_sufosat[1:4], c(0, 0, 0.5, 0.16))
    expect_equal(e$zones$decision[3], "coupe rase (SUFOSAT)")
    expect_equal(e$zones$date_debut[3], as.Date("2023-05-30"))
    expect_equal(e$zones$decision[4], e0$zones$decision[4])
    # Tache seule sans baisse du NBR : ecartee, gardee dans la table.
    k <- which(e$zones$source == "SUFOSAT" & e$zones$surface_ha > 0.3)
    expect_equal(e$zones$decision[k], "\u00e9cart\u00e9e")
    # Seule la moitie vue par SUFOSAT est marquee : 0,5 ha de plus.
    ha <- function(x) sum(x$areas$surface_ha[x$areas$evenement == "Coupe rase"])
    expect_equal(ha(e) - ha(e0), 0.5)
    expect_equal(sum(e$areas$surface_ha), 144)
    # Sans radar : la tache seule que Sentinel-2 confirme est une coupe datee.
    e <- aef_events(.carte_ess(), "s2", sufosat = .sufosat_test(list(coupe_p, 24230)))
    expect_equal(e$zones$decision, "coupe rase")
    expect_equal(e$zones$source, "SUFOSAT")
    expect_equal(e$zones$date_debut, as.Date("2024-07-20"))
    expect_equal(ha(e), 1)
  })
})

test_that("a wrong SUFOSAT input is refused", {
  withr::with_tempdir({
    n <- terra::ncell(.g20())
    for (a in 2022:2023) .scene("s2", sprintf("SENTINEL2A_%d0715-104808-490_L2A_T31TFN_C", a), rep(0.6, n))
    f <- function(...) aef_events(.carte_ess(), "s2", ...)
    expect_error(f(sufosat = "absent.tif"), "does not exist")
    expect_error(f(sufosat = .sufosat_test(list(coupe_p, 95))), "YYDDD")
    expect_error(f(sufosat = terra::shift(terra::rast(.sufosat_test(list(coupe_p, 24230))), 1e5)), "cover")
    expect_error(f(sufosat_min = 0), "sufosat_min")
    expect_error(f(drop = -1), "drop")
    expect_error(f(drop_share = 0.25), "drop_share")
    expect_null(f(sufosat = .sufosat_test())$zones)
  })
})

test_that("a cut that fills a third of a radar patch marks only its own pixels", {
  withr::with_tempdir({
    n <- terra::ncell(.g20())
    tiers <- .carre(846800, 6686800, 60)
    for (a in 2021:2025) {
      nbr <- rep(0.6, n)
      if (a >= 2023) nbr[.dans(tiers)] <- 0.1
      .scene("s2", sprintf("SENTINEL2A_%d0715-104808-490_L2A_T31TFN_C", a), nbr)
    }
    g <- terra::rast(.carte_ess(), nlyrs = 1L)
    d <- .dans(coupe_p, g)
    r <- c(terra::setValues(g, ifelse(d, 1, NA)), terra::setValues(g, ifelse(d, 23100, NA)))
    e <- aef_events(.carte_ess(), "s2", radar = r)
    expect_equal(e$zones$decision, "coupe rase")
    expect_equal(e$zones$part_baisse, 0.36)
    s <- tapply(e$areas$surface_ha, e$areas$evenement, sum)
    expect_equal(s[["Coupe rase"]], 0.36)
    expect_equal(sum(e$areas$surface_ha), 144)
  })
})

test_that("a cut that the radar misses is found with Sentinel-2 alone", {
  withr::with_tempdir({
    n <- terra::ncell(.g20())
    coupe <- .dans(coupe_p)
    pre <- .dans(faux_p)
    bande <- .dans(sf::st_sfc(sf::st_polygon(list(rbind(c(846100, 6686400), c(846500, 6686400),
      c(846500, 6686440), c(846100, 6686440), c(846100, 6686400)))), crs = 2154))
    for (a in 2020:2025) for (j in c("0615", "0820")) {
      nbr <- rep(0.7, n)
      # Une prairie seche, une bande etroite et un creux d'un seul ete ne comptent pas.
      nbr[pre] <- if (a >= 2022) 0.2 else 0.5
      if (a >= 2022) nbr[bande] <- 0.2
      if (a == 2022) nbr[.dans(group_p)] <- 0.3
      if (a > 2022 || (a == 2022 && j == "0820")) nbr[coupe] <- 0.2
      .scene("s2", sprintf("SENTINEL2A_%d%s-104808-490_L2A_T31TFN_C", a, j), nbr)
    }
    e <- aef_events(.carte_ess(), "s2", dir = "sortie")
    expect_equal(e$zones$decision, "coupe probable")
    expect_equal(e$zones$source, "Sentinel-2")
    expect_equal(e$zones$surface_ha, 1)
    expect_equal(e$zones$date_debut, as.Date("2022-06-15"))
    expect_equal(e$zones$date_fin, as.Date("2022-08-20"))
    s <- tapply(e$areas$surface_ha, e$areas$evenement, sum)
    expect_equal(s[["Coupe probable (Sentinel-2 seul)"]], 1)
    expect_equal(sum(s), 144)
    expect_true(file.exists(aef_events_plot(e, "e.png")))
    expect_null(aef_events(.carte_ess(), "s2", s2_only = FALSE)$zones)
    # Une coupe que le radar confirme n'est pas comptee deux fois.
    e <- aef_events(.carte_ess(), "s2", sufosat = .sufosat_test(list(coupe_p, 22220)))
    expect_equal(e$zones$decision, "coupe rase")
    expect_error(aef_events(.carte_ess(), "s2", s2_only = NA), "s2_only")
  })
})
