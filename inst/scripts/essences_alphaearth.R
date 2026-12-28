#!/usr/bin/env Rscript
# Carte des essences forestieres a 10 m et perturbations, avec les embeddings
# AlphaEarth : equivalent R de essences_alphaearth.sh (sans Python).
#
#   Rscript essences_alphaearth.R carte zone=ma_foret.gpkg annee=2024
#   Rscript essences_alphaearth.R carte zone=ma_foret.gpkg annee=2024 \
#     fusions="Pins=Pin sylvestre+Pin laricio ou pin noir" exclues="Autre feuillu"
#   Rscript essences_alphaearth.R fiches zone=.../data/parcels.gpkg annee=2024
#   Rscript essences_alphaearth.R terrain zone=ma_foret.gpkg annee=2024 placettes=60
#   Rscript essences_alphaearth.R zone centre=4.957,47.268 rayon_km=3 nom=couchey
#   Rscript essences_alphaearth.R perturbations zone=couchey.gpkg annees=2024,2025
#   Rscript essences_alphaearth.R evenements zone=couchey.gpkg annee=2024 \
#     s2=.../sentinel2_theia radar=.../coupes icd=.../annuel/2026.tif
#
# Etapes :
#   carte          etiquettes : jeu BD Foret V2 national (source=national, defaut,
#                  table embeddings_<annee>.rds de reference_bdforet_nationale.R,
#                  sans les classes fourre-tout « Autre ... » sauf fourre_tout=oui),
#                  BD Foret V2 autour de la zone (source=bdforet) ou placettes
#                  PureForest (source=pureforest, reference_rf_pureforest.R) ;
#                  modele, validation, carte, produits, controle et rapport PDF.
#                  Avec source=national et lidar=oui (defaut : non), les pixels
#                  couverts par le LiDAR HD sont classes par un modele empile
#                  AlphaEarth + nuage de points (table lidar_nuage.csv du jeu
#                  national, voir reference_lidar_nationale.R ; dalles
#                  telechargees une fois dans le cache, 100 a 250 Mo chacune ;
#                  processus= calculs en parallele, memoire multipliee).
#                  annees_modele=2020,2021,2022,2023,2024 : modele appris sur
#                  plusieurs annees cote a cote (source=national ou pureforest,
#                  une table embeddings_<annee>.rds par annee ; annee= doit en
#                  faire partie). reseaux=3 : moyenne de la foret aleatoire et de
#                  petits reseaux de neurones.
#                  frequence=oui (defaut) : probabilites ponderees par la part de
#                  surface de chaque essence dans la BD Foret a frequence_km
#                  autour de la zone (defaut 10), a la puissance alpha (0.25)
#                  v3=oui (defaut) : avec source=national, ajoute les points purs
#                  de la BD Foret v3 (v3_dossier=, defaut data/v3, tables
#                  embeddings_v3_<annee>.rds de reference_bdforet_v3.R), avec des
#                  essences que la V2 ne distingue pas. code_v2=oui (defaut, avec v3=oui et
#                  masque=oui) : probabilites aussi ponderees par le code BD Foret
#                  V2 du pixel (aef_code_prior(), puissance alpha_code, 0.5)
#                  aoa=oui (defaut) : zone d'applicabilite (methode du paquet
#                  CAST), aoa_<annee>_l93.tif (1 dedans, 0 dehors) et
#                  dissimilarite_<annee>_l93.tif (indice, densite de points)
#   fiches         une page par UGF avec orthophotos et dates de vol IGN
#   terrain        plan de controle de terrain de la carte (apres l'etape carte) :
#                  placettes= placettes (defaut 60) tirees par essence predite et
#                  classe de confiance (bornes confiance=50,80), au moins
#                  min_strate= (2) par strate, espacement_m= (100) entre elles,
#                  dans les UGF si ugf= est donne ; livrables/terrain/
#   zone           ecrit un carre autour d'un point (<nom>.gpkg)
#   perturbations  coupes rases et feux d'une annee a l'autre, rapport PDF
#   evenements     essence, evenement et date par pixel (apres l'etape carte) :
#                  s2= dossier de scenes Sentinel-2 (cache de nemeton, B8A, B12,
#                  SCL) ; radar= sortie de nemetonsar_detecter() ; icd= annee de
#                  l'ICD de nemeton (annuel/<annee>.tif). Feux : EFFIS et feux=.
#                  sufosat= carte SUFOSAT publiee (raster des dates AAJJJ, usage
#                  non commercial), qui confirme des coupes rases en plus.
#                  s2_seul=non : ne pas chercher les coupes que le radar
#                  manque ("coupe probable", Sentinel-2 seul).
#                  Sans radar= ni sufosat= pas de coupe confirmee, sans icd= pas de
#                  deperissement.
#                  livrables/evenements/
# Les resultats vont dans travail= (defaut : ./essences_aef).

library(alphaearthnemeton)

etape <- commandArgs(trailingOnly = TRUE)[1]
args <- list(travail = "essences_aef", zone = "", annee = "2024", source = "national",
             rayon_km = "30", exclusion_m = "500", bloc_km = "5", arbres = "500",
             fusions = "", exclues = "", codes_exclus = "LA4,LA6", masque = "oui",
             fenetre = "3", surface_min_ha = "0.5", oso = "", pureforest = "data/rf_pureforest",
             national = "data/national", fourre_tout = "non",
             lidar = "non", lidar_table = "", processus = "1",
             annees_modele = "", reseaux = "0",
             frequence = "oui", frequence_km = "10", alpha = "0.25",
             v3 = "oui", v3_dossier = "data/v3", code_v2 = "oui", alpha_code = "0.5", aoa = "oui",
             ugf = "", colonne_ugf = "", ign = "oui", separees = "non",
             centre = "", nom = "zone", annees = "", seuil = "z", z = "5",
             surface_min_perturbation_ha = "0.5", feux = "", coupes = "", bdiff = "oui",
             max_fiches = "30", placettes = "60", confiance = "50,80", min_strate = "2",
             espacement_m = "100", graine = "1",
             s2 = "", radar = "", icd = "", sufosat = "", s2_seul = "oui")
etapes <- c("carte", "fiches", "terrain", "zone", "perturbations", "evenements")
if (is.na(etape) || !etape %in% etapes) {
  stop("Premiere valeur attendue : une etape parmi ", paste(etapes, collapse = ", "), ".")
}
for (a in strsplit(commandArgs(trailingOnly = TRUE)[-1], "=", fixed = TRUE)) {
  if (length(a) < 2 || !a[1] %in% names(args)) {
    stop("Argument inconnu : ", paste(a, collapse = "="), ". Attendus : ",
         paste(names(args), collapse = ", "))
  }
  args[[a[1]]] <- paste(a[-1], collapse = "=")
}
oui <- function(x) tolower(x) %in% c("oui", "yes", "true", "1")
liste <- function(x) if (nzchar(x)) trimws(strsplit(x, ",")[[1]]) else character()
annee <- as.integer(args$annee)
annees_modele <- sort(unique(as.integer(liste(args$annees_modele))))
if (length(annees_modele) && !annee %in% annees_modele) stop("annee= doit faire partie de annees_modele=.")
if (length(annees_modele) == 1L) annees_modele <- integer()
reseaux <- as.integer(args$reseaux)
codes <- setdiff(liste(args$codes_exclus), "AUCUN")
dir.create(args$travail, recursive = TRUE, showWarnings = FALSE)
lire_zone <- function() {
  if (!nzchar(args$zone) || !file.exists(args$zone)) stop("zone= : fichier vecteur de la zone introuvable.")
  sf::st_read(args$zone, quiet = TRUE)
}
nom_zone <- tools::file_path_sans_ext(basename(args$zone))
# Table d'apprentissage : une annee, ou plusieurs cote a cote.
lire_tables <- function(dossier, script, prefixe = "embeddings_") {
  ans <- if (length(annees_modele)) annees_modele else annee
  f <- file.path(dossier, sprintf("%s%s.rds", prefixe, ans))
  manque <- !file.exists(f)
  if (any(manque)) {
    stop(paste(f[manque], collapse = ", "), " absent : lancez d'abord ", script, " sortie=", dossier,
         " pour annee=", paste(ans[manque], collapse = ", "))
  }
  t <- lapply(f, readRDS)
  if (length(t) == 1L) t[[1]] else aef_bind_years(stats::setNames(t, ans))
}
options(timeout = max(600, getOption("timeout")))
# v3 : points de la BD Foret v3 en plus du national, si ses tables sont la.
avec_v3 <- args$source == "national" && oui(args$v3) &&
  all(file.exists(file.path(args$v3_dossier, sprintf("embeddings_v3_%s.rds",
                                                     if (length(annees_modele)) annees_modele else annee))))
# Un dossier par reglage : les etapes gardees (modele, validation) en dependent.
suffixe_reglages <- function() {
  paste0(if (length(annees_modele)) paste0("_", length(annees_modele), "ans"), if (reseaux > 0) paste0("_r", reseaux),
         if (avec_v3) "_v3")
}

if (etape == "zone") {
  c0 <- as.numeric(liste(args$centre))
  if (length(c0) != 2) stop("centre= : longitude,latitude en degres decimaux.")
  z <- aef_zone(c0[1], c0[2], radius_km = as.numeric(args$rayon_km), name = args$nom)
  f <- paste0(args$nom, ".gpkg")
  sf::st_write(z, f, delete_dsn = TRUE, quiet = TRUE)
  message("Zone ecrite : ", f)
}

if (etape == "carte") {
  zone <- lire_zone()
  # Un dossier par reglage : les etapes gardees (modele, validation) en dependent.
  suffixe <- suffixe_reglages()
  dossier <- file.path(args$travail, paste0("carte_", nom_zone, "_", annee, suffixe))
  dir.create(dossier, recursive = TRUE, showWarnings = FALSE)
  rds <- function(n) file.path(dossier, paste0(n, ".rds"))
  garde <- function(n, expr) {
    if (file.exists(rds(n))) return(readRDS(rds(n)))
    x <- expr
    saveRDS(x, rds(n))
    x
  }
  oso <- if (nzchar(args$oso)) args$oso else path.expand("~/.local/share/nemeton/cache/oso/oso.tif")
  if (!file.exists(oso)) oso <- NULL
  masque <- if (oui(args$masque)) garde("bdforet_zone", bdforet_fetch(zone)) else NULL

  sources <- c("national", "bdforet", "pureforest")
  if (!args$source %in% sources) stop("source= : une valeur parmi ", paste(sources, collapse = ", "), ".")
  reglages <- list()
  if (args$source == "national") {
    donnees <- lire_tables(args$national, "reference_bdforet_nationale.R")
    if (oui(args$v3)) {
      if (avec_v3) {
        v3 <- lire_tables(args$v3_dossier, "reference_bdforet_v3.R", "embeddings_v3_")
        for (n in setdiff(names(v3), names(donnees))) donnees[[n]] <- NA
        donnees$class <- as.character(donnees$class)
        v3$class <- as.character(v3$class)
        donnees <- rbind(donnees, v3[, names(donnees)])
        message(nrow(v3), " points purs de la BD Foret v3 ajoutes (", length(unique(v3$carre)), " carres ou groupes de zones)")
      } else {
        message("v3=oui mais ", args$v3_dossier, " n'a pas les tables embeddings_v3_<annee>.rds : ",
                "jeu national seul (voir reference_bdforet_v3.R)")
      }
    }
    # Points proches de la zone ecartes : le controle sur la zone reste independant.
    z <- sf::st_buffer(sf::st_union(sf::st_transform(zone, 2154)), as.numeric(args$exclusion_m))
    p <- sf::st_as_sf(donnees[, c("x", "y")], coords = c("x", "y"), crs = 2154)
    pres <- lengths(sf::st_intersects(p, z)) > 0
    if (any(pres)) message(sum(pres), " points du jeu national ecartes (zone)")
    donnees <- donnees[!pres, ]
    donnees <- donnees[!donnees$code_tfv %in% codes, ]
    if (!oui(args$fourre_tout)) donnees <- donnees[!grepl("^Autre", as.character(donnees$class)), ]
    donnees$class <- droplevels(as.factor(donnees$class))
    v3_ici <- if ("code_v3" %in% names(donnees)) !is.na(donnees$code_v3) else rep(FALSE, nrow(donnees))
    reglages$squares <- length(unique(donnees$carre[!v3_ici]))
    if (any(v3_ici)) {
      reglages$v3_points <- sum(v3_ici)
      reglages$v3_squares <- length(unique(donnees$carre[v3_ici]))
    }
    etiq <- NULL
  } else if (args$source == "bdforet") {
    region <- garde("bdforet_region", bdforet_fetch(zone, buffer = 1000 * as.numeric(args$rayon_km)))
    etiq <- garde("etiquettes", bdforet_labels(region, aoi = zone, exclusion = as.numeric(args$exclusion_m),
                                               oso = oso, exclude_codes = codes,
                                               block_km = as.numeric(args$bloc_km)))
    ans <- if (length(annees_modele)) annees_modele else annee
    emb <- garde(paste0("embeddings_", paste(ans, collapse = "_")), aef_extract(etiq, year = ans))
    donnees <- cbind(sf::st_drop_geometry(etiq), emb)
  } else {
    donnees <- lire_tables(args$pureforest, "reference_rf_pureforest.R")
    etiq <- NULL
  }
  fus <- list()
  for (r in liste(gsub(";", ",", args$fusions))) {
    m <- strsplit(r, "=", fixed = TRUE)[[1]]
    fus[[trimws(m[1])]] <- trimws(strsplit(m[2], "+", fixed = TRUE)[[1]])
  }
  donnees <- aef_merge_classes(donnees, merge = fus, exclude = liste(args$exclues))
  bench <- garde("validation", aef_rf_benchmark(donnees, trees = as.integer(args$arbres), networks = reseaux))
  print(bench$summary)
  modele <- garde("modele", aef_species_model(donnees, trees = as.integer(args$arbres), networks = reseaux))
  if (is.null(modele$ids) && "patch_id" %in% names(donnees)) {
    # Modele d'une version precedente : sans les lignes, pas d'empilement LiDAR.
    file.remove(rds("modele"))
    modele <- garde("modele", aef_species_model(donnees, trees = as.integer(args$arbres), networks = reseaux))
  }
  nuage <- NULL
  if (args$source == "national" && oui(args$lidar)) {
    f <- if (nzchar(args$lidar_table)) args$lidar_table else file.path(args$national, "lidar_nuage.csv")
    if (file.exists(f)) {
      nuage <- utils::read.csv(f, stringsAsFactors = FALSE)
      nuage <- nuage[nuage$patch_id %in% donnees$patch_id, ]
      message(nrow(nuage), " points d'apprentissage avec LiDAR HD")
    } else {
      message(f, " absent : carte sans LiDAR (voir reference_lidar_nationale.R)")
    }
  }
  bench_lidar <- NULL
  if (!is.null(nuage)) {
    bench_lidar <- garde("validation_lidar", aef_lidar_benchmark(donnees, nuage, trees = as.integer(args$arbres)))
    print(bench_lidar$summary)
    modele_carte <- garde("modele_lidar", aef_lidar_model(modele, donnees, nuage, trees = as.integer(args$arbres)))
  } else {
    modele_carte <- modele
  }
  prior <- NULL
  if (oui(args$frequence)) {
    voisin <- garde(paste0("bdforet_", args$frequence_km, "km"),
                    bdforet_fetch(zone, buffer = 1000 * as.numeric(args$frequence_km)))
    # Essences que la V2 ne distingue pas (apprises sur la v3 seule) : poids neutre.
    seules_v3 <- if ("code_v3" %in% names(donnees)) {
      setdiff(unique(as.character(donnees$class[!is.na(donnees$code_v3)])),
              unique(as.character(donnees$class[is.na(donnees$code_v3)])))
    }
    prior <- aef_species_prior(voisin, modele$classes, merge = fus, alpha = as.numeric(args$alpha),
                               neutral = seules_v3)
    print(round(attr(prior, "area_ha")))
  }
  code_prior <- NULL
  if (oui(args$code_v2) && "code_v2" %in% names(donnees) && any(!is.na(donnees$code_v2))) {
    if (is.null(masque)) {
      message("code_v2=oui demande masque=oui (BD Foret V2 de la zone) : pas de ponderation par le code V2")
    } else {
      code_prior <- aef_code_prior(donnees, modele$classes, alpha = as.numeric(args$alpha_code))
      print(code_prior)
    }
  }
  imp <- garde("dimensions", aef_dimension_importance(modele, donnees[sample.int(nrow(donnees), min(nrow(donnees), 5000)), ],
                                                     repeats = if (length(annees_modele)) 1 else 3))
  carte <- aef_predict_species(modele_carte, zone, annee, forest = masque, exclude_codes = codes,
                               workers = as.integer(args$processus), prior = prior, code_prior = code_prior)
  prod <- file.path(dossier, "livrables")
  aef_species_products(carte, zone, prod, window = as.integer(args$fenetre),
                       min_area = as.numeric(args$surface_min_ha))
  if (oui(args$aoa)) {
    domaine <- garde("applicabilite", aef_applicability(modele, donnees))
    print(domaine)
    r <- aef_applicability_map(domaine, carte, zone, annee)
    terra::writeRaster(r[["aoa"]], file.path(prod, sprintf("aoa_%s_l93.tif", annee)), datatype = "INT1U",
                       NAflag = 255, gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
    terra::writeRaster(r[[c("di", "lpd")]], file.path(prod, sprintf("dissimilarite_%s_l93.tif", annee)),
                       datatype = "FLT4S", gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
    dedans <- terra::global(r[["aoa"]], "mean", na.rm = TRUE)[1, 1]
    message(sprintf("Zone d'applicabilite : %.1f %% des pixels classes", 100 * dedans))
    reglages$aoa_share <- dedans
    reglages$aoa_threshold <- domaine$threshold
  }
  ctrl <- aef_check_species_map(file.path(prod, sprintf("essences_%s_l93.tif", annee)),
                                bdforet = masque, oso = oso)
  aef_species_report(prod, file.path(prod, sprintf("rapport_essences_%s_%s.pdf", nom_zone, annee)),
                     zone_name = nom_zone, source = args$source, model = modele, benchmark = bench,
                     importance = imp, training = donnees, labels = etiq, check = ctrl, lidar = bench_lidar,
                     settings = c(reglages, list(radius_km = as.numeric(args$rayon_km),
                                     exclusion_m = as.numeric(args$exclusion_m),
                                     block_km = as.numeric(args$bloc_km),
                                     merges = vapply(names(fus), function(n) paste(paste(fus[[n]], collapse = " + "), "->", n), ""))))
}

livrables <- function() {
  suffixe <- suffixe_reglages()
  prod <- file.path(args$travail, paste0("carte_", nom_zone, "_", annee, suffixe), "livrables")
  if (!file.exists(file.path(prod, "produits.json"))) stop(prod, " : lancez d'abord l'etape carte.")
  prod
}

if (etape == "terrain") {
  prod <- livrables()
  ugf <- if (nzchar(args$ugf)) sf::st_read(args$ugf, quiet = TRUE) else NULL
  pl <- aef_field_plan(file.path(prod, sprintf("essences_%s_l93.tif", annee)),
                       n = as.integer(args$placettes), confidence_breaks = as.numeric(liste(args$confiance)),
                       min_per_stratum = as.integer(args$min_strate), spacing = as.numeric(args$espacement_m),
                       parcels = ugf, dir = file.path(prod, "terrain"), seed = as.integer(args$graine))
  message(nrow(pl), " placettes : ", file.path(prod, "terrain", "placettes.gpkg"))
}

if (etape == "fiches") {
  prod <- livrables()
  aef_ugf_sheets(prod, file.path(prod, sprintf("fiches_ugf_%s_%s.pdf", nom_zone, annee)),
                 units = if (nzchar(args$ugf)) args$ugf else args$zone,
                 column = if (nzchar(args$colonne_ugf)) args$colonne_ugf else NULL,
                 ign = oui(args$ign), separate = oui(args$separees), zone_name = nom_zone)
}

if (etape == "evenements") {
  if (!nzchar(args$s2)) stop("s2= : dossier des scenes Sentinel-2 attendu.")
  zone <- lire_zone()
  prod <- livrables()
  colonnes <- function(x) sf::st_sf(debut = as.character(x$debut), geometry = sf::st_transform(sf::st_geometry(x), 2154))
  feux <- tryCatch(colonnes(effis_fires(zone)), error = function(e) {
    message("EFFIS indisponible, aucun feu d'EFFIS sur la carte : ", conditionMessage(e))
    NULL
  })
  if (nzchar(args$feux)) feux <- rbind(feux, colonnes(sf::st_read(args$feux, quiet = TRUE)))
  dossier <- file.path(prod, "evenements")
  ev <- aef_events(file.path(prod, sprintf("essences_%s_l93.tif", annee)), args$s2, fires = feux,
                   radar = if (nzchar(args$radar)) args$radar, icd = if (nzchar(args$icd)) args$icd,
                   sufosat = if (nzchar(args$sufosat)) args$sufosat,
                   s2_only = oui(args$s2_seul), aoi = zone, dir = dossier)
  aef_events_plot(ev, file.path(dossier, "evenements.png"), aoi = zone, fires = feux, title = nom_zone)
  print(ev$areas)
  if (!is.null(ev$zones)) print(ev$zones)
}

if (etape == "perturbations") {
  zone <- lire_zone()
  ans <- as.integer(liste(args$annees))
  if (length(ans) < 2) ans <- c(annee - 1L, annee)
  dossier <- file.path(args$travail, paste0("perturbations_", nom_zone))
  foret <- if (oui(args$masque)) bdforet_fetch(zone) else NULL
  feux <- tryCatch(list(effis_fires(zone)), error = function(e) {
    message("EFFIS indisponible : ", conditionMessage(e))
    list()
  })
  if (nzchar(args$feux)) feux <- c(feux, list(sf::st_read(args$feux, quiet = TRUE)))
  bd <- if (oui(args$bdiff)) tryCatch(bdiff_fires(zone, years = ans), error = function(e) {
    message("BDIFF indisponible : ", conditionMessage(e))
    NULL
  })
  seuil <- if (args$seuil %in% c("z", "fire", "feu")) sub("feu", "fire", args$seuil) else as.numeric(args$seuil)
  aef_disturbances(zone, ans, forest = foret, exclude_codes = codes, fires = feux,
                   cuts = if (nzchar(args$coupes)) sf::st_read(args$coupes, quiet = TRUE),
                   bdiff = bd, threshold = seuil, z = as.numeric(args$z),
                   min_area = as.numeric(args$surface_min_perturbation_ha), dir = dossier)
  aef_disturbance_report(dossier, file.path(dossier, sprintf("perturbations_%s.pdf", nom_zone)), zone,
                         forest = foret, zone_name = nom_zone, ign = oui(args$ign),
                         max_sheets = as.integer(args$max_fiches))
}
