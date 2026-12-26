#!/usr/bin/env Rscript
# Jeu d'apprentissage national : points BD Foret V2 mono-essence dans des
# carres de 10 km tires dans les 11 grandes regions ecologiques (GRECO),
# avec leurs embeddings AlphaEarth. Sert de source source=national au lanceur
# essences_alphaearth.R.
#
#   Rscript reference_bdforet_nationale.R sortie=data/national annee=2024
#   Rscript reference_bdforet_nationale.R sortie=data/national annee=2023 processus=8
#
# Etapes, toutes reprenables (relancer la meme commande apres une coupure) :
#   1. greco       sylvoecoregions IGN, regroupees en GRECO
#   2. comptes     nombre de polygones par GRECO et par code mono-essence
#   3. tirage      jusqu'a tirage= polygones au hasard par GRECO x code
#   4. carres      par_cellule= blocs AlphaEarth de 10 km par GRECO x code
#   5. bdforet     tous les polygones BD Foret de chaque carre
#   6. etiquettes  points dans les polygones mono-essence, filtre OSO
#   7. aef         embeddings de l'annee= (environ 1 h avec 8 processus)
# Les etapes 1 a 6 ne dependent pas de l'annee : pour une autre annee, seule
# l'etape 7 est refaite. Resultat : <sortie>/embeddings_<annee>.rds.

suppressPackageStartupMessages({
  library(alphaearthnemeton)
  library(sf)
})

args <- list(sortie = "data/national", annee = "2024", processus = "8",
             tirage = "30", par_cellule = "3", graine = "1", oso = "")
for (a in strsplit(commandArgs(trailingOnly = TRUE), "=", fixed = TRUE)) {
  if (length(a) != 2 || !a[1] %in% names(args)) {
    stop("Argument inconnu : ", paste(a, collapse = "="), ". Attendus : ",
         paste0(names(args), "=", collapse = " "))
  }
  args[[a[1]]] <- a[2]
}
D <- args$sortie
AN <- as.integer(args$annee)
W <- as.integer(args$processus)
graine <- as.integer(args$graine)
dir.create(D, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(600, getOption("timeout")))
log_ <- function(...) message(format(Sys.time(), "%H:%M:%S "), sprintf(...))
f_ <- function(...) file.path(D, ...)

WFS <- "https://data.geopf.fr/wfs/ows"
COUCHE <- "LANDCOVER.FORESTINVENTORY.V2:formation_vegetale"
# Codes TFV mono-essence presents dans la BD Foret V2.
CODES <- c("FF1G01-01", "FF1G06-06", "FF1-09-09", "FF1-10-10", "FF1-14-14", "FF1-49-49",
           "FP", "FF2-51-51", "FF2-52-52", "FF2G53-53", "FF2-57-57", "FF2G58-58",
           "FF2G61-61", "FF2-63-63", "FF2-64-64")
NOMS_GRECO <- c(A = "Grand Ouest cristallin et oc\u00e9anique", B = "Centre Nord semi-oc\u00e9anique",
                C = "Grand Est semi-continental", D = "Vosges", E = "Jura",
                F = "Sud-Ouest oc\u00e9anique", G = "Massif central", H = "Alpes",
                I = "Pyr\u00e9n\u00e9es", J = "M\u00e9diterran\u00e9e", K = "Corse")
BLOC <- 10240  # bloc interne des COG AlphaEarth : 1024 pixels de 10 m

requete <- function(...) {
  httr2::request(WFS) |>
    httr2::req_url_query(SERVICE = "WFS", VERSION = "2.0.0", REQUEST = "GetFeature",
                         TYPENAMES = COUCHE, ...) |>
    httr2::req_timeout(180) |>
    httr2::req_retry(max_tries = 4, backoff = function(i) 3 * i)
}

# 1. GRECO -------------------------------------------------------------------
if (!file.exists(f_("ser.gpkg"))) {
  z <- f_("ser_l93.zip")
  if (!file.exists(z)) {
    utils::download.file("https://inventaire-forestier.ign.fr/IMG/zip/ser_l93.zip",
                         paste0(z, ".part"), mode = "wb")
    file.rename(paste0(z, ".part"), z)
  }
  tmp <- tempfile()
  utils::unzip(z, exdir = tmp)
  ser <- sf::st_read(list.files(tmp, "\\.shp$", recursive = TRUE, full.names = TRUE)[1], quiet = TRUE)
  ser <- sf::st_transform(sf::st_make_valid(ser), 2154)
  ser$greco <- substr(ser$codeser, 1, 1)
  ser <- ser[ser$greco %in% names(NOMS_GRECO), c("codeser", "greco")]
  sf::st_write(ser, f_("ser.gpkg"), delete_dsn = TRUE, quiet = TRUE)
}
ser <- sf::st_read(f_("ser.gpkg"), quiet = TRUE)
if (!file.exists(f_("greco.gpkg"))) {
  greco <- do.call(rbind, lapply(split(ser, ser$greco), function(x) {
    sf::st_sf(greco = x$greco[1], geometry = sf::st_union(x))
  }))
  greco$nom <- NOMS_GRECO[greco$greco]
  sf::st_write(greco, f_("greco.gpkg"), delete_dsn = TRUE, quiet = TRUE)
}
greco <- sf::st_read(f_("greco.gpkg"), quiet = TRUE)
# Contours simplifies pour les filtres CQL (le serveur refuse les gros WKT).
wkts <- lapply(split(greco, greco$greco), function(x) {
  p <- sf::st_cast(sf::st_geometry(x), "POLYGON")
  p <- p[as.numeric(sf::st_area(p)) > 5e7]
  sf::st_as_text(sf::st_union(sf::st_simplify(p, dTolerance = 4000))[[1]], digits = 7)
})

# 2. Comptes -----------------------------------------------------------------
if (!file.exists(f_("comptes_greco_code.csv"))) {
  res <- expand.grid(greco = greco$greco, code = CODES, stringsAsFactors = FALSE)
  reqs <- lapply(seq_len(nrow(res)), function(i) {
    requete(RESULTTYPE = "hits",
            CQL_FILTER = sprintf("code_tfv='%s' AND INTERSECTS(geom, %s)", res$code[i], wkts[[res$greco[i]]]))
  })
  reps <- httr2::req_perform_parallel(reqs, max_active = 6, progress = FALSE)
  res$n <- vapply(reps, function(r) {
    as.integer(sub('.*numberMatched="([0-9]+)".*', "\\1", httr2::resp_body_string(r)))
  }, 0L)
  write.csv(res, f_("comptes_greco_code.csv"), row.names = FALSE)
  log_("comptes : %d polygones mono-essence", sum(res$n))
}

# 3. Tirage ------------------------------------------------------------------
if (!file.exists(f_("tirage_polygones.gpkg"))) {
  N <- as.integer(args$tirage)
  cpt <- read.csv(f_("comptes_greco_code.csv"))
  cpt <- cpt[cpt$n > 0, ]
  f_rds <- f_("tirage_polygones.rds")
  fait <- if (file.exists(f_rds)) readRDS(f_rds) else list()
  set.seed(graine)
  for (i in seq_len(nrow(cpt))) {
    cle <- paste(cpt$greco[i], cpt$code[i])
    k <- sort(sample.int(cpt$n[i], min(N, cpt$n[i]))) - 1L
    if (!is.null(fait[[cle]])) next
    cql <- sprintf("code_tfv='%s' AND INTERSECTS(geom, %s)", cpt$code[i], wkts[[cpt$greco[i]]])
    reqs <- lapply(k, function(s) requete(OUTPUTFORMAT = "application/json", SRSNAME = "EPSG:2154",
                                          SORTBY = "id", COUNT = 1, STARTINDEX = s, CQL_FILTER = cql))
    reps <- httr2::req_perform_parallel(reqs, on_error = "continue", max_active = 10, progress = FALSE)
    morceaux <- lapply(reps, function(r) {
      if (!inherits(r, "httr2_response") || httr2::resp_status(r) != 200) return(NULL)
      x <- tryCatch(sf::st_read(httr2::resp_body_string(r), quiet = TRUE), error = function(e) NULL)
      if (is.null(x) || !nrow(x)) return(NULL)
      sf::st_crs(x) <- 2154
      x[, intersect(c("id", "code_tfv"), names(x))]
    })
    m <- do.call(rbind, Filter(Negate(is.null), morceaux))
    if (!is.null(m)) m$greco <- cpt$greco[i]
    fait[[cle]] <- if (is.null(m)) data.frame() else m
    saveRDS(fait, f_rds)
    log_("tirage %s (%d/%d) : %d polygones", cle, i, nrow(cpt), if (is.null(m)) 0L else nrow(m))
  }
  tout <- do.call(rbind, Filter(function(x) inherits(x, "sf"), fait))
  tout <- tout[!duplicated(tout$id), ]
  sf::st_write(tout, f_("tirage_polygones.gpkg"), delete_dsn = TRUE, quiet = TRUE)
}

# 4. Carres ------------------------------------------------------------------
# Un carre = un bloc interne d'une tuile AlphaEarth : le lire ne coute qu'un
# bloc par bande. Glouton : par_cellule blocs distincts par GRECO x code, en
# reprenant d'abord les blocs deja choisis pour d'autres cellules.
if (!file.exists(f_("carres.rds"))) {
  pol <- sf::st_read(f_("tirage_polygones.gpkg"), quiet = TRUE)
  pos <- suppressWarnings(sf::st_point_on_surface(sf::st_geometry(pol)))
  ix <- aef_index(sf::st_bbox(sf::st_transform(pos, 4326)), years = AN)
  pol$tuile <- vapply(sf::st_intersects(sf::st_transform(pos, 4326), sf::st_transform(ix, 4326)),
                      function(z) if (length(z)) z[1] else NA_integer_, 0L)
  pos <- pos[!is.na(pol$tuile)]
  pol <- pol[!is.na(pol$tuile), ]
  pol$bloc <- NA_character_
  for (t in unique(pol$tuile)) {
    k <- which(pol$tuile == t)
    xy <- sf::st_coordinates(sf::st_transform(pos[k], ix$crs[t]))
    pol$bloc[k] <- paste(t, floor((xy[, 1] - ix$utm_west[t]) / BLOC),
                         floor((ix$utm_north[t] - xy[, 2]) / BLOC), sep = "_")
  }
  pol$cellule <- paste(pol$greco, pol$code_tfv)
  set.seed(graine + 1L)
  P <- as.integer(args$par_cellule)
  choisis <- character()
  for (cel in sample(unique(pol$cellule))) {
    b <- unique(pol$bloc[pol$cellule == cel])
    pris <- utils::head(intersect(b, choisis), P)
    reste <- setdiff(b, pris)
    if (length(pris) < P && length(reste)) {
      pris <- c(pris, reste[sample.int(length(reste), min(length(reste), P - length(pris)))])
    }
    choisis <- union(choisis, pris)
  }
  parts <- do.call(rbind, strsplit(choisis, "_"))
  carres <- data.frame(carre = sprintf("C%03d", seq_along(choisis)), bloc = choisis,
                       tuile = as.integer(parts[, 1]), i = as.integer(parts[, 2]),
                       j = as.integer(parts[, 3]))
  t <- carres$tuile
  carres$crs <- ix$crs[t]
  carres$xmin <- ix$utm_west[t] + carres$i * BLOC
  carres$ymax <- ix$utm_north[t] - carres$j * BLOC
  carres$xmax <- pmin(carres$xmin + BLOC, ix$utm_east[t])
  carres$ymin <- pmax(carres$ymax - BLOC, ix$utm_south[t])
  # Chemin de la tuile sans l'annee : retrouve pour chaque annee a l'etape 7.
  carres$chemin <- ix$path[t]
  geo <- lapply(seq_len(nrow(carres)), function(k) {
    g <- sf::st_as_sfc(sf::st_bbox(c(xmin = carres$xmin[k], ymin = carres$ymin[k],
                                     xmax = carres$xmax[k], ymax = carres$ymax[k]),
                                   crs = sf::st_crs(carres$crs[k])))
    sf::st_transform(g, 2154)[[1]]
  })
  carres <- sf::st_sf(carres, geometry = sf::st_sfc(geo, crs = 2154))
  ctr <- suppressWarnings(sf::st_centroid(sf::st_geometry(carres)))
  # Plus proche GRECO : un carre cotier peut avoir son centre en mer.
  carres$greco <- greco$greco[sf::st_nearest_feature(ctr, greco)]
  saveRDS(carres, f_("carres.rds"))
  sf::st_write(carres[, c("carre", "greco", "bloc")], f_("carres.gpkg"), delete_dsn = TRUE, quiet = TRUE)
  log_("carres : %d", nrow(carres))
}
carres <- readRDS(f_("carres.rds"))

# 5. BD Foret par carre ------------------------------------------------------
dir_bdf <- f_("bdforet")
dir.create(dir_bdf, showWarnings = FALSE)
a_faire <- which(!file.exists(file.path(dir_bdf, paste0(carres$carre, ".rds"))))
if (length(a_faire)) {
  log_("bdforet : %d carres", length(a_faire))
  parallel::mclapply(a_faire, function(k) {
    x <- tryCatch(suppressMessages(bdforet_fetch(sf::st_geometry(carres)[k], buffer = 0)),
                  error = function(e) e)
    if (inherits(x, "error")) {
      log_("bdforet %s ERREUR %s", carres$carre[k], conditionMessage(x))
      return(NULL)
    }
    x <- x[, intersect(c("id_wfs", "code_tfv", "tfv", "essence"), names(x))]
    x$carre <- carres$carre[k]
    saveRDS(x, file.path(dir_bdf, paste0(carres$carre[k], ".rds")))
    NULL
  }, mc.cores = 4, mc.preschedule = FALSE)
  if (!all(file.exists(file.path(dir_bdf, paste0(carres$carre, ".rds"))))) {
    stop("BD Foret incomplete : relancez la meme commande.")
  }
}

# 6. Etiquettes --------------------------------------------------------------
if (!file.exists(f_("points.rds"))) {
  l <- lapply(file.path(dir_bdf, paste0(carres$carre, ".rds")), readRDS)
  b <- sf::st_sf(do.call(rbind, lapply(l, sf::st_drop_geometry)),
                 geometry = do.call(c, lapply(l, sf::st_geometry)))
  b <- b[!duplicated(b$id_wfs), ]
  oso <- if (nzchar(args$oso)) args$oso else NULL
  set.seed(graine)
  pts <- bdforet_labels(b, oso = oso, min_polygons = 20, max_per_class = 0,
                        block_km = 10, max_per_polygon = 10, seed = graine)
  dans <- sf::st_intersects(pts, carres)
  pts$carre <- carres$carre[vapply(dans, function(z) if (length(z)) z[1] else NA_integer_, 0L)]
  pts <- pts[!is.na(pts$carre), ]
  pts$greco <- carres$greco[match(pts$carre, carres$carre)]
  pts$ser <- ser$codeser[sf::st_nearest_feature(pts, ser)]
  pts$forest <- pts$carre
  saveRDS(pts, f_("points.rds"))
  write.csv(attr(pts, "classes"), f_("classes_points.csv"), row.names = FALSE)
  log_("etiquettes : %d points, %d classes", nrow(pts), nlevels(pts$class))
}
pts <- readRDS(f_("points.rds"))

# 7. AlphaEarth --------------------------------------------------------------
f_emb <- f_(sprintf("embeddings_%d.rds", AN))
if (!file.exists(f_emb)) {
  dir_aef <- f_(sprintf("aef_%d", AN))
  dir.create(dir_aef, showWarnings = FALSE)
  # Tuile de l'annee : meme emprise UTM que celle de l'annee du tirage.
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
        src <- terra::rast(carres$url[k])
        e <- terra::ext(carres$xmin[k], carres$xmax[k], carres$ymin[k], carres$ymax[k])
        r <- aef_dequantize(terra::crop(src, e))
        v <- terra::extract(r, terra::vect(sf::st_transform(p, carres$crs[k])), ID = FALSE)
        names(v) <- sprintf("A%02d", seq_len(ncol(v)) - 1L)
        cbind(patch_id = p$patch_id, v)
      }, error = function(e) e)
      if (inherits(x, "error")) {
        log_("aef %s ERREUR %s", carres$carre[k], conditionMessage(x))
        return(NULL)
      }
      saveRDS(x, file.path(dir_aef, paste0(carres$carre[k], ".rds")))
      NULL
    }, mc.cores = W, mc.preschedule = FALSE)
  }
  emb <- do.call(rbind, lapply(list.files(dir_aef, full.names = TRUE), function(f) {
    e <- readRDS(f)
    e[, c("patch_id", grep("^A[0-9]{2}$", names(e), value = TRUE))]
  }))
  xy <- sf::st_coordinates(pts)
  d <- cbind(sf::st_drop_geometry(pts)[, c("patch_id", "code_tfv", "class", "conifer",
                                           "carre", "forest", "greco", "ser")],
             x = xy[, 1], y = xy[, 2])
  d <- merge(d, emb, by = "patch_id")
  A <- grep("^A[0-9]{2}$", names(d), value = TRUE)
  d <- d[stats::complete.cases(d[, A]), ]
  d$class <- droplevels(d$class)
  attr(d, "year") <- AN
  saveRDS(d, f_emb)
  manque <- sum(carres$carre %in% pts$carre) - length(unique(d$carre))
  log_("embeddings %d : %d points, %d carres%s", AN, nrow(d), length(unique(d$carre)),
       if (manque) sprintf(" (%d carres non lus : relancez)", manque) else "")
}
