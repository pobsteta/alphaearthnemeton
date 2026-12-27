#!/usr/bin/env Rscript
# Jeu d'apprentissage BD Foret v3 : points des peuplements purs des cinq
# departements pilotes de la BD Foret v3 (IGN, Dordogne, Herault, Isere,
# Loiret, Haut-Rhin ; IA corrigee par photo-interpretation, millesimes 2023 et
# 2024), avec leur code BD Foret V2 et leurs embeddings AlphaEarth 2020 a
# 2024. S'ajoute au jeu national (v3=oui du lanceur essences_alphaearth.R) :
# essences que la V2 ne distingue pas (bouleau, saule, frene, aulne, charme,
# cedre, arbousier) et a priori par code V2 du pixel (aef_code_prior()).
#
#   Rscript reference_bdforet_v3.R sortie=data/v3 processus=6
#
# Etapes, toutes reprenables (relancer la meme commande apres une coupure) :
#   1. telechargement  archives GeoPackage des departements (cartes.gouv.fr)
#   2. polygones       peuplements purs de 0,5 ha et plus
#   3. carres          blocs AlphaEarth de 10 km : par_cellule= blocs par
#                      departement x essence, essences rares d'abord, en
#                      reprenant les blocs deja choisis
#   4. points          grille de pas_m= (30 m) a plus de 15 m des bords, au plus
#                      par_polygone= points par polygone et par_carre=
#                      polygones par carre et par essence
#   5. bdforet_v2      code BD Foret V2 de chaque point (WFS, par carre)
#   6. aef             embeddings de 2020 a 2024 (un bloc par carre et par annee)
# Resultat : <sortie>/embeddings_v3_<annee>.rds, au format du jeu national,
#   plus code_v3, code_v2, departement, millesime_v3 et polygone. Les archives
#   7z sont decompressees par 7z, 7za, bsdtar ou le paquet R archive.
#
# Les 67 zones du jeu de test beta de juin 2026 (WMS, IA brute) restent un
# controle independant : reference_bdforet_v3_zones_test.R.

suppressPackageStartupMessages({
  library(alphaearthnemeton)
  library(sf)
})

args <- list(sortie = "data/v3", processus = "6", par_cellule = "6", par_carre = "40",
             par_polygone = "8", pas_m = "30", graine = "1", annees = "2020,2021,2022,2023,2024",
             departements = "024,034,038,045,068")
for (a in strsplit(commandArgs(trailingOnly = TRUE), "=", fixed = TRUE)) {
  if (length(a) != 2 || !a[1] %in% names(args)) {
    stop("Argument inconnu : ", paste(a, collapse = "="), ". Attendus : ",
         paste0(names(args), "=", collapse = " "))
  }
  args[[a[1]]] <- a[2]
}
D <- args$sortie
W <- as.integer(args$processus)
graine <- as.integer(args$graine)
ANS <- as.integer(strsplit(args$annees, ",")[[1]])
DEPS <- strsplit(args$departements, ",")[[1]]
dir.create(D, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(1800, getOption("timeout")))
log_ <- function(...) message(format(Sys.time(), "%H:%M:%S "), sprintf(...))
f_ <- function(...) file.path(D, ...)
BLOC <- 10240

# Codes v3 des peuplements purs -> classes (noms du jeu national quand la V2 a l'essence).
CLASSES <- c("01" = "Ch\u00eanes d\u00e9cidus", "06" = "Ch\u00eanes sempervirents", "09" = "H\u00eatre",
             "10" = "Ch\u00e2taignier", "11" = "Charme", "12" = "Bouleau", "13" = "Aulne",
             "14" = "Robinier", "17" = "Fr\u00eane", "19" = "Peupleraie", "25" = "Saule",
             "40" = "Arbousier", "51" = "Pin maritime", "52" = "Pin sylvestre",
             "53" = "Pin laricio ou pin noir", "57" = "Pin d'Alep",
             "58" = "Pin \u00e0 crochets ou pin cembro", "61" = "Sapin ou \u00e9pic\u00e9a",
             "62" = "Sapin ou \u00e9pic\u00e9a", "61-62" = "Sapin ou \u00e9pic\u00e9a",
             "63" = "M\u00e9l\u00e8ze", "64" = "Douglas", "65" = "C\u00e8dre")
CONIF <- c("51", "52", "53", "57", "58", "61", "62", "61-62", "63", "64", "65")

# 1. Telechargement ----------------------------------------------------------
URL <- paste0("https://data.geopf.fr/private/telechargement/download/BDFORETV3-TEST/",
              "BDFORET_3-0_TEST_GPKG_LAMB93_D%s_2026-01-01/BDFORET_3-0_TEST_GPKG_LAMB93_D%s_2026-01-01.7z",
              "?apikey=seIh1izVWlMzqFujUdNQ4eCtNVYH4KfU")
dir_dep <- f_("departements")
dir.create(dir_dep, showWarnings = FALSE)
gpkg <- function(d) Sys.glob(file.path(dir_dep, sprintf("*D%s*", d), "data", sprintf("bdfv3_D%s.gpkg", d)))
for (d in DEPS) {
  if (length(gpkg(d))) next
  z <- file.path(dir_dep, sprintf("D%s.7z", d))
  if (!file.exists(z)) {
    log_("telechargement D%s", d)
    utils::download.file(sprintf(URL, d, d), paste0(z, ".part"), mode = "wb", quiet = TRUE)
    file.rename(paste0(z, ".part"), z)
  }
  outil <- Sys.which(c("7z", "7za", "bsdtar"))
  outil <- outil[nzchar(outil)]
  if (!length(outil) && requireNamespace("archive", quietly = TRUE)) {
    archive::archive_extract(z, dir_dep)
  } else if (!length(outil)) {
    stop("Il faut 7z, 7za, bsdtar ou le paquet R archive pour decompresser ", z, ".")
  } else if (basename(outil[1]) == "bsdtar") {
    system2(outil[1], c("-xf", shQuote(z), "-C", shQuote(dir_dep)))
  } else {
    system2(outil[1], c("x", "-y", paste0("-o", shQuote(dir_dep)), shQuote(z)), stdout = FALSE)
  }
  if (!length(gpkg(d))) stop("D", d, " : GeoPackage introuvable apres decompression.")
}

# 2. Polygones purs ----------------------------------------------------------
if (!file.exists(f_("polygones.gpkg"))) {
  pol <- do.call(rbind, lapply(DEPS, function(d) {
    g <- sf::st_read(gpkg(d), quiet = TRUE)
    g <- g[g$code_essence %in% names(CLASSES), ]
    g$ha <- as.numeric(sf::st_area(g)) / 1e4
    g <- g[g$ha >= 0.5, ]
    g$departement <- d
    g$id <- sprintf("D%s_%06d", d, seq_len(nrow(g)))
    sf::st_geometry(g) <- "geometry"
    g[, c("id", "departement", "code_essence", "code_tff", "millesime", "ha")]
  }))
  sf::st_write(pol, f_("polygones.gpkg"), delete_dsn = TRUE, quiet = TRUE)
  log_("polygones purs : %d", nrow(pol))
}
pol <- sf::st_read(f_("polygones.gpkg"), quiet = TRUE)

# 3. Carres (blocs AlphaEarth) -----------------------------------------------
if (!file.exists(f_("carres.rds"))) {
  pos <- suppressWarnings(sf::st_point_on_surface(sf::st_geometry(pol)))
  ix <- aef_index(sf::st_bbox(sf::st_transform(pos, 4326)), years = max(ANS))
  pol$tuile <- vapply(sf::st_intersects(sf::st_transform(pos, 4326), sf::st_transform(ix, 4326)),
                      function(z) if (length(z)) z[1] else NA_integer_, 0L)
  garde <- !is.na(pol$tuile)
  pos <- pos[garde]
  pol <- pol[garde, ]
  pol$bloc <- NA_character_
  for (t in unique(pol$tuile)) {
    k <- which(pol$tuile == t)
    xy <- sf::st_coordinates(sf::st_transform(pos[k], ix$crs[t]))
    pol$bloc[k] <- paste(t, floor((xy[, 1] - ix$utm_west[t]) / BLOC),
                         floor((ix$utm_north[t] - xy[, 2]) / BLOC), sep = "_")
  }
  pol$cellule <- paste(pol$departement, CLASSES[pol$code_essence])
  P <- as.integer(args$par_cellule)
  choisis <- character()
  # Essences rares d'abord : elles fixent les blocs que les autres reprennent ;
  # sinon les blocs ou la cellule a le plus de polygones.
  for (cel in names(sort(table(pol$cellule)))) {
    b <- unique(pol$bloc[pol$cellule == cel])
    pris <- utils::head(intersect(b, choisis), P)
    reste <- setdiff(b, pris)
    if (length(pris) < P && length(reste)) {
      n_b <- table(pol$bloc[pol$cellule == cel])[reste]
      pris <- c(pris, names(sort(n_b, decreasing = TRUE))[seq_len(min(length(reste), P - length(pris)))])
    }
    choisis <- union(choisis, pris)
  }
  parts <- do.call(rbind, strsplit(choisis, "_"))
  carres <- data.frame(bloc = choisis, tuile = as.integer(parts[, 1]), i = as.integer(parts[, 2]),
                       j = as.integer(parts[, 3]))
  t <- carres$tuile
  carres$crs <- ix$crs[t]
  carres$xmin <- ix$utm_west[t] + carres$i * BLOC
  carres$ymax <- ix$utm_north[t] - carres$j * BLOC
  carres$xmax <- pmin(carres$xmin + BLOC, ix$utm_east[t])
  carres$ymin <- pmax(carres$ymax - BLOC, ix$utm_south[t])
  geo <- lapply(seq_len(nrow(carres)), function(k) {
    g <- sf::st_as_sfc(sf::st_bbox(c(xmin = carres$xmin[k], ymin = carres$ymin[k],
                                     xmax = carres$xmax[k], ymax = carres$ymax[k]),
                                   crs = sf::st_crs(carres$crs[k])))
    sf::st_transform(g, 2154)[[1]]
  })
  carres <- sf::st_sf(carres, geometry = sf::st_sfc(geo, crs = 2154))
  dep <- vapply(split(pol$departement, pol$bloc)[carres$bloc],
                function(x) names(sort(table(x), decreasing = TRUE))[1], "")
  carres$carre <- sprintf("V3D%s_%02d", dep, stats::ave(seq_along(dep), dep, FUN = seq_along))
  saveRDS(carres, f_("carres.rds"))
  sf::st_write(carres[, c("carre", "bloc")], f_("carres.gpkg"), delete_dsn = TRUE, quiet = TRUE)
  saveRDS(sf::st_drop_geometry(pol[, c("id", "bloc")]), f_("polygones_blocs.rds"))
  log_("carres : %d", nrow(carres))
}
carres <- readRDS(f_("carres.rds"))

# 4. Points ------------------------------------------------------------------
if (!file.exists(f_("points.rds"))) {
  pb <- readRDS(f_("polygones_blocs.rds"))
  pol$bloc <- pb$bloc[match(pol$id, pb$id)]
  pol <- pol[pol$bloc %in% carres$bloc, ]
  pol$carre <- carres$carre[match(pol$bloc, carres$bloc)]
  pol$class <- CLASSES[pol$code_essence]
  set.seed(graine)
  N <- as.integer(args$par_carre)
  pol <- do.call(rbind, lapply(split(pol, paste(pol$carre, pol$class)), function(q) {
    q[sample.int(nrow(q), min(nrow(q), N)), ]
  }))
  pas <- as.numeric(args$pas_m)
  K <- as.integer(args$par_polygone)
  int <- sf::st_buffer(sf::st_geometry(pol), -15)
  pts <- lapply(seq_len(nrow(pol)), function(k) {
    g <- int[k]
    if (sf::st_is_empty(g)) return(NULL)
    b <- sf::st_bbox(g)
    x0 <- floor(b[["xmin"]] / pas) * pas + 5
    y0 <- floor(b[["ymin"]] / pas) * pas + 5
    if (x0 > b[["xmax"]] || y0 > b[["ymax"]]) return(NULL)
    xy <- expand.grid(x = seq(x0, b[["xmax"]], by = pas), y = seq(y0, b[["ymax"]], by = pas))
    dans <- lengths(sf::st_intersects(sf::st_as_sf(xy, coords = c("x", "y"), crs = 2154), g)) > 0
    xy <- xy[dans, , drop = FALSE]
    if (!nrow(xy)) return(NULL)
    xy <- xy[sample.int(nrow(xy), min(nrow(xy), K)), , drop = FALSE]
    data.frame(polygone = pol$id[k], x = xy$x, y = xy$y)
  })
  pts <- do.call(rbind, pts)
  m <- match(pts$polygone, pol$id)
  pts$code_v3 <- pol$code_essence[m]
  pts$class <- unname(pol$class[m])
  pts$conifer <- pol$code_essence[m] %in% CONIF
  pts$carre <- pol$carre[m]
  pts$departement <- pol$departement[m]
  pts$millesime_v3 <- pol$millesime[m]
  pts$patch_id <- sprintf("V3P%07d", seq_len(nrow(pts)))
  saveRDS(pts, f_("points.rds"))
  log_("points : %d dans %d polygones, %d carres", nrow(pts), length(unique(pts$polygone)), length(unique(pts$carre)))
  print(table(pts$class))
}
pts <- readRDS(f_("points.rds"))

# 5. Code BD Foret V2 des points ---------------------------------------------
dir_v2 <- f_("bdforet_v2")
dir.create(dir_v2, showWarnings = FALSE)
a_faire <- which(!file.exists(file.path(dir_v2, paste0(carres$carre, ".rds"))) & carres$carre %in% pts$carre)
if (length(a_faire)) {
  log_("BD Foret V2 : %d carres", length(a_faire))
  parallel::mclapply(a_faire, function(k) {
    x <- tryCatch(suppressMessages(bdforet_fetch(sf::st_geometry(carres)[k], buffer = 0)), error = function(e) e)
    if (inherits(x, "error")) {
      log_("bdforet_v2 %s ERREUR %s", carres$carre[k], conditionMessage(x))
      return(NULL)
    }
    p <- pts[pts$carre == carres$carre[k], ]
    s <- sf::st_as_sf(p[, c("patch_id", "x", "y")], coords = c("x", "y"), crs = 2154)
    x <- sf::st_transform(x, 2154)
    j <- sf::st_intersects(s, x)
    code <- vapply(j, function(z) if (length(z)) as.character(x$code_tfv[z[1]]) else NA_character_, "")
    saveRDS(data.frame(patch_id = p$patch_id, code_v2 = code), file.path(dir_v2, paste0(carres$carre[k], ".rds")))
    NULL
  }, mc.cores = 4, mc.preschedule = FALSE)
  if (any(!file.exists(file.path(dir_v2, paste0(unique(pts$carre), ".rds"))))) {
    stop("BD Foret V2 incomplete : relancez la meme commande.")
  }
}
v2 <- do.call(rbind, lapply(file.path(dir_v2, paste0(unique(pts$carre), ".rds")), readRDS))
pts$code_v2 <- v2$code_v2[match(pts$patch_id, v2$patch_id)]

# 6. AlphaEarth --------------------------------------------------------------
# Une bande a la fois, en ne gardant que les points : un carre entier de 64
# bandes en memoire prend plus de 3 Go par processus.
terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "4")
terra::setGDALconfig("GDAL_HTTP_RETRY_DELAY", "2")
lire_carre <- function(carre, xy) {
  src <- terra::rast(carre$url)
  e <- terra::ext(carre$xmin, carre$xmax, carre$ymin, carre$ymax)
  v <- lapply(seq_len(terra::nlyr(src)), function(b) {
    r <- terra::crop(src[[b]], e)
    aef_dequantize(terra::values(r, mat = FALSE)[terra::cellFromXY(r, xy)])
  })
  names(v) <- sprintf("A%02d", seq_along(v) - 1L)
  as.data.frame(v)
}
for (AN in ANS) {
  f_emb <- f_(sprintf("embeddings_v3_%d.rds", AN))
  if (file.exists(f_emb)) next
  dir_aef <- f_(sprintf("aef_%d", AN))
  dir.create(dir_aef, showWarnings = FALSE)
  ix <- aef_index(sf::st_bbox(sf::st_transform(carres, 4326)), years = AN)
  carres$url <- NA_character_
  for (k in seq_len(nrow(carres))) {
    m <- which(ix$crs == carres$crs[k] & ix$utm_west <= carres$xmin[k] & ix$utm_east >= carres$xmax[k] &
                 ix$utm_south <= carres$ymin[k] & ix$utm_north >= carres$ymax[k])
    if (length(m)) carres$url[k] <- ix$url[m[1]]
  }
  if (anyNA(carres$url)) log_("aef : %d carres sans tuile %d", sum(is.na(carres$url)), AN)
  for (essai in 1:3) {
    a_faire <- which(!is.na(carres$url) & carres$carre %in% pts$carre &
                       !file.exists(file.path(dir_aef, paste0(carres$carre, ".rds"))))
    if (!length(a_faire)) break
    log_("aef %d : %d carres a lire, %d processus (passe %d)", AN, length(a_faire), W, essai)
    parallel::mclapply(a_faire, function(k) {
      p <- pts[pts$carre == carres$carre[k], ]
      x <- tryCatch({
        s <- sf::st_transform(sf::st_as_sf(p[, c("x", "y")], coords = c("x", "y"), crs = 2154), carres$crs[k])
        cbind(patch_id = p$patch_id, lire_carre(carres[k, ], sf::st_coordinates(s)))
      }, error = function(e) e)
      if (inherits(x, "error")) {
        log_("aef %s ERREUR %s", carres$carre[k], conditionMessage(x))
        return(NULL)
      }
      # Ecriture puis renommage : une coupure ne laisse pas de fichier tronque.
      f <- file.path(dir_aef, paste0(carres$carre[k], ".rds"))
      saveRDS(x, paste0(f, ".part"))
      file.rename(paste0(f, ".part"), f)
      NULL
    }, mc.cores = W, mc.preschedule = FALSE)
  }
  emb <- do.call(rbind, lapply(list.files(dir_aef, "\\.rds$", full.names = TRUE), readRDS))
  d <- data.frame(patch_id = pts$patch_id, code_tfv = NA_character_, class = pts$class,
                  conifer = pts$conifer, carre = pts$carre, forest = pts$carre, greco = NA_character_,
                  ser = NA_character_, x = pts$x, y = pts$y, code_v3 = pts$code_v3, code_v2 = pts$code_v2,
                  departement = pts$departement, millesime_v3 = pts$millesime_v3, polygone = pts$polygone,
                  stringsAsFactors = FALSE)
  d <- merge(d, emb, by = "patch_id")
  A <- grep("^A[0-9]{2}$", names(d), value = TRUE)
  d <- d[stats::complete.cases(d[, A]), ]
  d$class <- factor(d$class)
  attr(d, "year") <- AN
  saveRDS(d, f_emb)
  manque <- length(unique(pts$carre)) - length(unique(d$carre))
  log_("embeddings v3 %d : %d points, %d carres%s", AN, nrow(d), length(unique(d$carre)),
       if (manque) sprintf(" (%d carres non lus : relancez)", manque) else "")
}
