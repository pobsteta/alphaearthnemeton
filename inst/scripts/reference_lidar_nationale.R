#!/usr/bin/env Rscript
# Sous-echantillon LiDAR HD du jeu national BD Foret (reference_bdforet_nationale.R) :
# environ par_classe points par essence (classes « Autre ... » exclues), un
# point par polygone, repartis entre les carres, sur les dalles LiDAR HD
# existantes. Les metriques du nuage sont ensuite lues par lidar_nuage.py
# (requetes HTTP Range sur les dalles COPC, ~5 Mo par point) :
#
#   Rscript reference_lidar_nationale.R sortie=data/national annee=2024
#   python -I lidar_nuage.py data/national/lidar_echantillon.csv data/national/lidar_nuage.csv 4
#
# Le lanceur (essences_alphaearth.R, lidar=oui) lit lidar_nuage.csv.
# Les metriques de lidar_metrics() sont identiques a celles de lidar_nuage.py.

suppressPackageStartupMessages({
  library(alphaearthnemeton)
  library(sf)
})
args <- list(sortie = "data/national", annee = "2024", par_classe = "1070", graine = "7")
for (a in strsplit(commandArgs(trailingOnly = TRUE), "=", fixed = TRUE)) {
  if (length(a) < 2 || !a[1] %in% names(args)) stop("Argument inconnu : ", paste(a, collapse = "="))
  args[[a[1]]] <- paste(a[-1], collapse = "=")
}
D <- args$sortie
set.seed(as.integer(args$graine))

fd <- file.path(D, "lidarhd_dalles.rds")
if (!file.exists(fd)) {
  carres <- readRDS(file.path(D, "carres.rds"))
  dalles <- do.call(rbind, lapply(seq_len(nrow(carres)), function(k) {
    message("Dalles LiDAR HD, carre ", k, "/", nrow(carres))
    lidar_tiles(carres[k, ], buffer = 0)
  }))
  dalles <- dalles[!duplicated(dalles$url), ]
  saveRDS(dalles, fd)
}
dalles <- readRDS(fd)

d <- readRDS(file.path(D, sprintf("embeddings_%s.rds", args$annee)))
d <- d[!grepl("^Autre", as.character(d$class)), ]
pts <- readRDS(file.path(D, "points.rds"))
d$polygon <- pts$polygon[match(d$patch_id, pts$patch_id)]
p <- st_as_sf(d[, c("patch_id", "x", "y")], coords = c("x", "y"), crs = 2154)
k <- vapply(st_intersects(p, dalles), function(z) if (length(z)) z[1] else NA_integer_, 0L)
d$url <- dalles$url[k]
d <- d[!is.na(d$url), ]
message(nrow(d), " points sur une dalle LiDAR HD (", round(100 * nrow(d) / nrow(p)), " %)")
# Un point par polygone, puis tour de role entre carres dans chaque essence.
d <- d[sample.int(nrow(d)), ]
d <- d[!duplicated(paste(d$carre, d$polygon)), ]
choix <- do.call(rbind, lapply(split(d, droplevels(d$class)), function(z) {
  z$rang <- stats::ave(seq_len(nrow(z)), z$carre, FUN = seq_along)
  utils::head(z[order(z$rang), ], as.integer(args$par_classe))
}))
# Dalles dans un ordre aleatoire : un resultat partiel reste representatif.
u <- unique(choix$url)
choix <- choix[order(match(choix$url, sample(u))), c("patch_id", "class", "carre", "x", "y", "url")]
utils::write.csv(choix, file.path(D, "lidar_echantillon.csv"), row.names = FALSE)
message(nrow(choix), " points, ", length(u), " dalles, ", length(unique(choix$carre)), " carres")
print(table(droplevels(choix$class)))
