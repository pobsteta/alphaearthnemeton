# Sans reseau : petit modele, tuiles AlphaEarth et scenes Sentinel-2 fabriquees,
# BD Foret et EFFIS remplaces.

.zone_t <- function() sf::st_as_sfc(sf::st_bbox(
  c(xmin = 846000, ymin = 6686000, xmax = 846600, ymax = 6686600), crs = sf::st_crs(2154)))

.decor <- function(env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  s2 <- file.path(d, "s2")
  g <- terra::rast(xmin = 846000, xmax = 846600, ymin = 6686000, ymax = 6686600,
                   resolution = 20, crs = "EPSG:2154")
  for (an in 2022:2026) for (j in c("0615", "0720", "0825")) {
    f <- file.path(s2, sprintf("SENTINEL2A_%d%s-104808-490_L2A_T31TFN_C", an, j))
    dir.create(f, recursive = TRUE)
    nbr <- rep(0.6, terra::ncell(g))
    if (an == 2026 && j == "0825") nbr[1:150] <- 0
    ecrit <- function(v, n) terra::writeRaster(terra::setValues(g, v), file.path(f, n))
    ecrit(rep(3000, terra::ncell(g)), "B8A.tif")
    ecrit(3000 * (1 - nbr) / (1 + nbr), "B12.tif")
    ecrit(rep(4, terra::ncell(g)), "SCL.tif")
  }
  # Une tuile UTM 32N par annee, plus grande que la zone.
  b <- sf::st_bbox(sf::st_transform(.zone_t(), 32632))
  tuiles <- vapply(2023:2024, function(an) {
    r <- terra::rast(xmin = floor(b[["xmin"]] / 10) * 10 - 100, ymin = floor(b[["ymin"]] / 10) * 10 - 100,
                     xmax = ceiling(b[["xmax"]] / 10) * 10 + 100, ymax = ceiling(b[["ymax"]] / 10) * 10 + 100,
                     resolution = 10, nlyrs = 4, crs = "EPSG:32632")
    terra::values(r) <- .quantifier(.vecteurs_unitaires(terra::ncell(r), 4, an))
    names(r) <- sprintf("A%02d", 0:3)
    f <- file.path(d, sprintf("tuile_%d.tif", an))
    terra::writeRaster(r, f, datatype = "INT1S", NAflag = -128)
    f
  }, "")
  x <- as.data.frame(matrix(stats::rnorm(80 * 8), 80, dimnames = list(
    NULL, as.vector(outer(sprintf("A%02d", 0:3), 2023:2024, paste, sep = "_")))))
  x$class <- rep(c("Ch\u00eanes", "H\u00eatre"), 40)
  x$conifer <- FALSE
  x$code_v2 <- "FF1-00-00"
  m <- aef_species_model(x, trees = 10)
  modele <- file.path(d, "modele.rds")
  saveRDS(list(format = 2L, date = "2026-01-01", annee = 2024L, model = m,
               code_prior = aef_code_prior(x, m$classes), neutral = character(),
               sources = data.frame(nom = "essai", licence = "aucune")), modele)
  list(d = d, s2 = s2, modele = modele, index = .index(tuiles, 2023:2024),
       dir = file.path(d, "sortie"), cache = file.path(d, "cache"))
}

.bd_t <- function() sf::st_sf(code_tfv = "FF1-00-00", essence = "Feuillus",
                              geometry = sf::st_buffer(.zone_t(), 100))
.feux_t <- function() sf::st_sf(debut = "2026-08-01", geometry = .zone_t())

# Remplace les deux services ; `appels` compte, `panne` les coupe.
.services <- function(env = parent.frame()) {
  s <- new.env()
  s$bd <- s$effis <- 0L
  s$panne <- character()
  testthat::local_mocked_bindings(
    bdforet_fetch = function(aoi, ...) {
      s$bd <- s$bd + 1L
      if ("bd" %in% s$panne) stop("BD Foret en panne")
      .bd_t()
    },
    effis_fires = function(aoi, ...) {
      s$effis <- s$effis + 1L
      if ("effis" %in% s$panne) stop("HTTP 502")
      .feux_t()
    }, .package = "alphaearthnemeton", .env = env)
  s
}

.lancer <- function(x, ...) {
  suppressMessages(aef_event_map(.zone_t(), x$s2, x$dir, model = x$modele,
                                 cache_dir = x$cache, index = x$index, ...))
}
.statut <- function(r) stats::setNames(r$sources$statut, r$sources$source)

test_that("one call gives the map, and a second one redoes nothing", {
  skip_if_not_installed("ranger")
  x <- .decor()
  s <- .services()
  vus <- character()
  r <- .lancer(x, progress = function(step, i, n, state) vus <<- c(vus, paste(step, i, n, state)))
  expect_s4_class(r$events, "SpatRaster")
  expect_gt(sum(r$areas[, ncol(r$areas)]), 0)
  expect_equal(.statut(r), c(signatures = "lue", sentinel2 = "lue", bdforet = "lue",
                             voisinage = "lue", feux = "lue", radar = "absente", icd = "absente"))
  expect_true(all(nzchar(r$sources$consequence[r$sources$statut == "absente"])))
  expect_true(file.exists(file.path(x$dir, "sources.csv")))
  expect_false(any(r$steps$reprise))
  expect_equal(vus[1:2], c("modele 1 7 debut", "modele 1 7 fait"))
  expect_length(vus, 14)
  appels <- c(s$bd, s$effis)
  r2 <- .lancer(x)
  expect_true(all(r2$steps$reprise))
  expect_equal(c(s$bd, s$effis), appels)
  expect_equal(r2$areas, r$areas, ignore_attr = TRUE)

  # Une image de plus : les essences sont gardees, le croisement est refait.
  f <- list.files(x$s2, full.names = TRUE)[1]
  g <- file.path(x$s2, "SENTINEL2A_20260901-104808-490_L2A_T31TFN_C")
  dir.create(g)
  file.copy(list.files(f, full.names = TRUE), g)
  r3 <- .lancer(x)
  pas <- stats::setNames(r3$steps$reprise, r3$steps$etape)
  expect_true(pas[["essences"]])
  expect_false(pas[["evenements"]])
})

test_that("a source that fails does not stop the map, and is tried again", {
  skip_if_not_installed("ranger")
  x <- .decor()
  s <- .services()
  s$panne <- c("bd", "effis")
  radar <- file.path(x$d, "radar")
  dir.create(radar)
  writeLines("pas un raster", file.path(radar, "objets.tif"))
  writeLines("pas un raster", file.path(radar, "dates.tif"))
  icd <- file.path(x$d, "2026.tif")
  writeLines("pas un raster", icd)
  r <- suppressWarnings(.lancer(x, radar = radar, icd = icd))
  expect_equal(.statut(r)[c("bdforet", "feux", "radar", "icd")],
               c(bdforet = "en \u00e9chec", feux = "en \u00e9chec", radar = "en \u00e9chec",
                 icd = "en \u00e9chec"))
  expect_true(all(nzchar(r$sources$consequence[r$sources$statut == "en \u00e9chec"])))
  expect_s4_class(r$events, "SpatRaster")
  s$panne <- character()
  r2 <- .lancer(x)
  expect_equal(unname(.statut(r2)[c("bdforet", "feux")]), c("lue", "lue"))
  pas <- stats::setNames(r2$steps$reprise, r2$steps$etape)
  expect_false(pas[["essences"]])
  expect_false(pas[["evenements"]])
})

test_that("a radar that only fails inside the crossing is left out", {
  skip_if_not_installed("ranger")
  x <- .decor()
  .services()
  vrai <- aef_events
  testthat::local_mocked_bindings(
    .zones_radar = function(radar) NULL,
    aef_events = function(..., radar = NULL) {
      if (!is.null(radar)) stop("radar illisible")
      vrai(..., radar = NULL)
    }, .package = "alphaearthnemeton")
  radar <- file.path(x$d, "radar")
  dir.create(radar)
  r0 <- terra::rast(terra::vect(.zone_t()), resolution = 20, vals = 1)
  terra::crs(r0) <- "EPSG:2154"
  for (n in c("objets.tif", "dates.tif")) terra::writeRaster(r0, file.path(radar, n))
  r <- .lancer(x, radar = radar)
  expect_equal(.statut(r)[["radar"]], "en \u00e9chec")
  expect_match(r$sources$message[r$sources$source == "radar"], "illisible")
})

test_that("signatures, Sentinel-2 and the progress function do stop the chain", {
  skip_if_not_installed("ranger")
  x <- .decor()
  .services()
  vide <- withr::local_tempdir()
  expect_error(aef_event_map(.zone_t(), vide, x$dir, model = x$modele), "No scene")
  y <- x
  y$index <- x$index[0, ]
  y$cache <- file.path(x$d, "autre")
  y$dir <- file.path(x$d, "autre_sortie")
  expect_error(.lancer(y), "No AlphaEarth tile")
  expect_error(.lancer(x, progress = function(step, i, n, state) {
    if (step == "bdforet") stop("arret demande")
  }), "arret demande")
})

test_that("the model is downloaded once, and a wrong fingerprint is refused", {
  d <- withr::local_tempdir()
  source_ <- file.path(d, "source.rds")
  saveRDS(1:3, source_)
  url <- paste0("file://", normalizePath(source_))
  md5 <- unname(tools::md5sum(source_))
  expect_error(aef_model_download(file.path(d, "a"), url, md5 = "0"), "fingerprint")
  expect_length(list.files(file.path(d, "a")), 0)
  f <- aef_model_download(file.path(d, "b"), url, md5 = md5)
  expect_equal(readRDS(f), 1:3)
  expect_equal(aef_model_download(file.path(d, "b"), "file:///nulle/part", md5 = md5), f)
  expect_error(aef_model_download(file.path(d, "c"), "file:///nulle/part", md5 = md5), "offline")
  expect_match(.modele_urls(package_version("2026.12.0.9000"))[1], "download/v2026.12.0/essences_fr.rds")
})

test_that("predicting by lots of trees gives the same probabilities", {
  skip_if_not_installed("ranger")
  set.seed(2)
  x <- as.data.frame(matrix(stats::rnorm(200 * 3), 200))
  y <- factor(sample(c("a", "b", "c"), 200, replace = TRUE))
  rf <- ranger::ranger(x = x, y = y, num.trees = 11, probability = TRUE, seed = 1)
  expect_equal(.predire_foret(rf, x, lot = 4L), .predire_foret(rf, x, lot = 100L), tolerance = 1e-12)
  expect_equal(.predire_foret(rf, x, lot = 4L), stats::predict(rf, x)$predictions,
               tolerance = 1e-12, ignore_attr = TRUE)
})

.code <- function(r) stats::setNames(r$sources$code, r$sources$source)

test_that("the model file holds no local path, and the compact forest is exact", {
  skip_if_not_installed("ranger")
  set.seed(3)
  x <- as.data.frame(matrix(stats::rnorm(300 * 3), 300))
  y <- factor(sample(c("a", "b", "c"), 300, replace = TRUE))
  rf <- ranger::ranger(x = x, y = y, num.trees = 7, probability = TRUE, seed = 1, min.node.size = 30)
  petite <- .compacter_foret(rf)
  expect_null(petite$forest$terminal.class.counts)
  expect_identical(lapply(petite$forest$feuilles, .developper), rf$forest$terminal.class.counts)
  expect_identical(.predire_foret(petite, x, lot = 3L), .predire_foret(rf, x, lot = 3L))
  expect_error(.controler_modele(list(chemin = "/home/x/y")), "local paths")
  rf$call <- "/home/x/script.R"
  f <- withr::local_tempfile()
  suppressMessages(.finaliser_modele(list(model = list(model = rf)), f))
  expect_null(readRDS(f)$model$model$call)
  expect_true(any(grepl("OSO", readRDS(f)$sources$nom)))
})

test_that("EFFIS down keeps the fires last read, with their date", {
  skip_if_not_installed("ranger")
  x <- .decor()
  s <- .services()
  r <- .lancer(x)
  s$panne <- "effis"
  dir.create(file.path(x$s2, "SENTINEL2A_20260901-104808-490_L2A_T31TFN_C"))
  file.copy(list.files(list.files(x$s2, full.names = TRUE)[1], full.names = TRUE),
            file.path(x$s2, "SENTINEL2A_20260901-104808-490_L2A_T31TFN_C"))
  r2 <- .lancer(x)
  expect_equal(.code(r2)[["feux"]], "anciens")
  expect_match(r2$sources$message[r2$sources$source == "feux"], format(Sys.Date(), "%d/%m/%Y"), fixed = TRUE)
  expect_equal(r2$areas, r$areas, ignore_attr = TRUE)
})

test_that("losing the neighbourhood keeps the forest mask; no forest is not an error", {
  skip_if_not_installed("ranger")
  x <- .decor()
  .services()
  testthat::local_mocked_bindings(bdforet_fetch = function(aoi, buffer = 50, ...) {
    if (buffer > 1000) stop("HTTP 400")
    .bd_t()
  }, .package = "alphaearthnemeton")
  vrai <- aef_predict_species
  masque <- NULL
  testthat::local_mocked_bindings(aef_predict_species = function(..., forest = NULL) {
    masque <<- forest
    vrai(..., forest = forest)
  }, .package = "alphaearthnemeton")
  r <- .lancer(x)
  expect_s3_class(masque, "sf")
  expect_equal(.code(r)[c("bdforet", "voisinage")], c(bdforet = "ok", voisinage = "panne"))
  testthat::local_mocked_bindings(bdforet_fetch = function(aoi, ...) {
    cli::cli_abort("vide", class = "aef_bdforet_vide")
  }, .package = "alphaearthnemeton")
  x$dir <- file.path(x$d, "lande")
  r <- .lancer(x)
  expect_null(r$events)
  expect_equal(.code(r)[["bdforet"]], "sans_foret")
  lande <- .bd_t()
  lande$code_tfv <- "LA4"
  testthat::local_mocked_bindings(bdforet_fetch = function(aoi, ...) lande, .package = "alphaearthnemeton")
  x$dir <- file.path(x$d, "lande2")
  expect_equal(.code(.lancer(x))[["bdforet"]], "sans_foret")
})

test_that("an interrupted step is never taken as done", {
  skip_if_not_installed("ranger")
  x <- .decor()
  .services()
  .lancer(x)
  nouvelle <- file.path(x$s2, "SENTINEL2A_20260901-104808-490_L2A_T31TFN_C")
  dir.create(nouvelle)
  file.copy(list.files(list.files(x$s2, full.names = TRUE)[1], full.names = TRUE), nouvelle)
  testthat::with_mocked_bindings(
    expect_error(.lancer(x, progress = NULL), "coupure"),
    aef_events = function(..., dir) {
      writeLines("a moitie", file.path(dir, "evenements.tif"))
      stop("coupure")
    }, .package = "alphaearthnemeton")
  expect_false(file.exists(file.path(x$dir, "evenements.part")))
  unlink(nouvelle, recursive = TRUE)
  r <- .lancer(x)
  expect_false(r$steps$reprise[r$steps$etape == "evenements"])
})

test_that("unreadable fires, a failed drawing and a dropped radar do not stop the map", {
  skip_if_not_installed("ranger")
  x <- .decor()
  .services()
  vrai <- aef_events
  testthat::local_mocked_bindings(
    aef_events = function(..., fires = NULL) {
      if (!is.null(fires)) stop("feux illisibles")
      vrai(..., fires = NULL)
    },
    aef_events_plot = function(...) stop("pas de dessin"), .package = "alphaearthnemeton")
  r <- suppressWarnings(.lancer(x))
  expect_equal(.code(r)[["feux"]], "ecartee")
  expect_false(file.exists(file.path(x$dir, "evenements", "evenements.png")))
  # Ecartee : le croisement est refait au passage suivant.
  r2 <- suppressWarnings(.lancer(x))
  expect_false(r2$steps$reprise[r2$steps$etape == "evenements"])
})

test_that("ranger is asked for first", {
  testthat::local_mocked_bindings(.exiger = function(paquet) stop("manque ", paquet),
                                  .package = "alphaearthnemeton")
  expect_error(aef_event_map(.zone_t(), "nulle", "part"), "manque ranger")
})

# Un vrai serveur local : une connexion coupee, puis 400, 429, 503, enfin 200.
test_that("a passing failure of a service is tried again", {
  skip_if_not_installed("httr2")
  skip_on_os("windows")
  withr::local_options(alphaearthnemeton.retry_wait = 0.2)
  port <- 20000L + Sys.getpid() %% 20000L
  ecoute <- serverSocket(port)
  serveur <- parallel::mcparallel({
    for (code in c(0L, 400L, 200L, 429L, 503L, 200L)) {
      con <- socketAccept(ecoute, blocking = TRUE, open = "r+b", timeout = 30)
      while (length(l <- readLines(con, 1L)) && nzchar(l)) NULL
      if (code) writeLines(sprintf("HTTP/1.1 %d X\r\nContent-Length: 0\r\nConnection: close\r\n\r", code), con)
      close(con)
    }
  })
  on.exit({
    tools::pskill(serveur$pid)
    close(ecoute)
  })
  req <- .reessayer(httr2::request(sprintf("http://127.0.0.1:%d", port)))
  for (i in 1:2) expect_equal(httr2::resp_status(httr2::req_perform(req)), 200L)
})

test_that("an empty BD Foret answer has its own error class", {
  testthat::local_mocked_bindings(.wfs_get = function(...) list(
    sf = sf::st_sf(id_wfs = character(), geometry = sf::st_sfc(crs = 2154)), capped = FALSE),
    .package = "alphaearthnemeton")
  expect_error(suppressMessages(bdforet_fetch(.zone_t())), class = "aef_bdforet_vide")
})

test_that("files the new computation no longer writes are removed, others are kept", {
  d <- file.path(withr::local_tempdir(), "s")
  .a_cote(d, function(x) file.create(file.path(x, c("carte", "zones_radar.csv"))))
  file.create(file.path(d, "a_moi"))
  .a_cote(d, function(x) file.create(file.path(x, "carte")))
  expect_setequal(list.files(d), c("carte", "a_moi"))
  .a_cote(d, function(x) NULL)
  expect_equal(list.files(d), "a_moi")
})
