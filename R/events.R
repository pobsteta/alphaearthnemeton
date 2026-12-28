# Carte des evenements : croise la carte des essences avec les feux et les
# coupes rases confirmes par Sentinel-2, les zones du radar Sentinel-1
# (nemetonsar) et l'indicateur de deperissement (ICD de nemeton). Ces deux
# paquets ne sont pas requis : on lit leurs fichiers.

.EVENEMENTS <- c(
  `0` = "Rien signal\u00e9", `1` = "D\u00e9p\u00e9rissement possible (ICD)",
  `2` = "Coupe rase", `3` = "Feu", `4` = "\u00c0 v\u00e9rifier (radar seul)",
  `5` = "Feu l\u00e9ger probable", `6` = "Coupe probable (Sentinel-2 seul)", `9` = "D\u00e9p\u00e9rissement non suivi")
.EVENEMENTS_COULEURS <- c(
  `0` = "#d9e8d3", `1` = "#e8a33d", `2` = "#7a3fa0", `3` = "#c8321e",
  `4` = "#2a6fd0", `5` = "#f08a7a", `6` = "#c39bd8", `9` = "#c9c9c9")

# Classes SCL masquees : sans donnee, sature, ombre, nuages, cirrus, neige.
.SCL_MASQUE <- c(0, 1, 3, 8, 9, 10, 11)

# Scenes d'un dossier Sentinel-2 : un sous-dossier par scene, avec B8A.tif,
# B12.tif et SCL.tif. La date est le premier bloc AAAAMMJJ du nom.
.s2_scenes <- function(s2_dir) {
  if (!is.character(s2_dir) || length(s2_dir) != 1L || !dir.exists(s2_dir)) {
    cli::cli_abort("{.arg s2_dir} must be an existing directory.")
  }
  d <- list.dirs(s2_dir, recursive = FALSE)
  ok <- vapply(d, function(x) all(file.exists(file.path(x, c("B8A.tif", "B12.tif", "SCL.tif")))), TRUE)
  d <- d[ok]
  jour <- regmatches(basename(d), gregexpr("20[0-9]{6}", basename(d)))
  jour <- as.Date(vapply(jour, function(x) if (length(x)) x[1] else NA_character_, ""), "%Y%m%d")
  s <- data.frame(dossier = unname(d), date = jour, stringsAsFactors = FALSE)
  s <- s[!is.na(s$date), , drop = FALSE]
  if (!nrow(s)) cli::cli_abort("No scene with B8A.tif, B12.tif and SCL.tif in {.path {s2_dir}}.")
  s <- s[order(s$date, s$dossier), , drop = FALSE]
  rownames(s) <- NULL
  s
}

# Decalage radiometrique des produits L2A de l'ESA (-1000 depuis la version
# 04.00 du traitement, 25 janvier 2022) ; aucun pour THEIA (MAJA).
.s2_decalage <- function(nom) {
  if (!grepl("^S2[A-D]_MSIL2A_", nom)) return(0)
  v <- regmatches(nom, regexpr("_N[0-9]{4}_", nom))
  if (length(v)) return(if (as.integer(substr(v, 3, 6)) >= 400) -1000 else 0)
  t <- regmatches(nom, gregexpr("20[0-9]{6}(?=T)", nom, perl = TRUE))[[1]]
  if (length(t) >= 2L && t[length(t)] >= "20220125") -1000 else 0
}

#' Normalized burn ratio of a Sentinel-2 scene
#'
#' `(B8A - B12) / (B8A + B12)` at 20 m, with clouds, shadows, snow and
#' missing data removed (SCL classes 0, 1, 3, 8, 9, 10 and 11). It drops
#' where the canopy is burnt or removed.
#'
#' @param scene Directory of one scene, with `B8A.tif`, `B12.tif` and
#'   `SCL.tif` (the Sentinel-2 cache of the 'nemeton' package). The
#'   radiometric offset of ESA products (names `S2x_MSIL2A_...`) is removed.
#' @return A SpatRaster named `NBR`.
#' @export
aef_nbr <- function(scene) {
  f <- file.path(scene, c("B8A.tif", "B12.tif", "SCL.tif"))
  if (!all(file.exists(f))) {
    cli::cli_abort("{.path {scene}} must hold B8A.tif, B12.tif and SCL.tif.")
  }
  a <- terra::rast(f[1])
  b <- terra::rast(f[2])
  s <- terra::rast(f[3])
  if (!terra::compareGeom(a, b, stopOnError = FALSE)) b <- terra::resample(b, a, method = "bilinear")
  if (!terra::compareGeom(a, s, stopOnError = FALSE)) s <- terra::resample(s, a, method = "near")
  va <- terra::values(a, mat = FALSE)
  vb <- terra::values(b, mat = FALSE)
  vs <- terra::values(s, mat = FALSE)
  vide <- is.na(va) | is.na(vb) | va <= 0 | vb <= 0 | is.na(vs) | vs %in% .SCL_MASQUE
  o <- .s2_decalage(basename(scene))
  va <- pmax(va + o, 0)
  vb <- pmax(vb + o, 0)
  n <- (va - vb) / (va + vb)
  n[vide | !is.finite(n)] <- NA_real_
  r <- terra::setValues(terra::rast(a, nlyrs = 1L), n)
  names(r) <- "NBR"
  r
}

.valeurs <- function(r) terra::values(r[[1]], mat = FALSE)
.entier_date <- function(d) as.integer(format(as.Date(d), "%Y%m%d"))
.sur_grille <- function(r, g) .valeurs(terra::project(r, g, method = "near"))
.dedans <- function(v, g) !is.na(.valeurs(terra::rasterize(terra::project(v, terra::crs(g)), g)))

# Scenes encadrant un feu : derniere avant, premiere au moins `delai` jours
# apres, claires sur au moins `clair` de l'emprise.
.scenes_feu <- function(scenes, zone, jour, delai = 10, limite = 120, clair = 0.9) {
  clarte <- function(i) {
    v <- .aef_vals_dans(aef_nbr(scenes$dossier[i]), zone)
    if (length(v)) mean(!is.na(v)) else 0
  }
  cherche <- function(i) {
    for (k in i) if (clarte(k) >= clair) return(k)
    NA_integer_
  }
  avant <- which(scenes$date < jour & scenes$date >= jour - limite)
  apres <- which(scenes$date >= jour + delai & scenes$date <= jour + limite)
  c(avant = cherche(rev(avant)), apres = cherche(apres))
}

.aef_vals_dans <- function(r, v) {
  terra::extract(r, terra::project(v, terra::crs(r)), ID = FALSE)[, 1]
}

# NBR median de chaque ete (juin a septembre) : une ligne par pixel, une colonne
# par annee.
.etes <- function(dates, nbr) {
  an <- as.integer(format(dates, "%Y"))
  ete <- as.integer(format(dates, "%m")) %in% 6:9
  a <- sort(unique(an[ete]))
  m <- vapply(a, function(x) {
    apply(nbr[, ete & an == x, drop = FALSE], 1, stats::median, na.rm = TRUE)
  }, numeric(nrow(nbr)))
  matrix(m, nrow(nbr), length(a), dimnames = list(NULL, a))
}

# Baisse a partir de chaque ete, sauf le premier : moyenne des deux etes
# d'avant (au plus), moins le plus bas de cet ete et du suivant.
.baisses <- function(etes) {
  n <- ncol(etes)
  d <- lapply(seq_len(n)[-1], function(k) {
    av <- rowMeans(etes[, max(1, k - 2):(k - 1), drop = FALSE], na.rm = TRUE)
    ap <- pmin(etes[, k], etes[, min(n, k + 1)], na.rm = TRUE)
    cbind(av, ap)
  })
  un <- function(j) matrix(vapply(d, function(x) x[, j], numeric(nrow(etes))), nrow(etes),
                           dimnames = list(NULL, colnames(etes)[-1]))
  list(avant = un(1L), apres = un(2L))
}

# Baisse mediane de la foret voisine, ete par ete : un ete sec touche tout le
# monde, une coupe non. 0 sans au moins `mini` pixels.
.recul_foret <- function(etes, mini = 200L) {
  b <- .baisses(etes)
  d <- b$avant - b$apres
  m <- apply(d, 2, stats::median, na.rm = TRUE)
  m[colSums(!is.na(d)) < mini | is.na(m)] <- 0
  pmax(m, 0)
}

# Coupe visible dans une zone : part de ses pixels dont le NBR d'ete baisse
# d'au moins `drop` de plus que la foret voisine (`recul`), a un an pres de
# `annee` ; puis les deux images qui l'encadrent, lues sur ces seuls pixels.
# NULL si Sentinel-2 ne couvre pas la zone.
.coupe_nbr <- function(dates, nbr, annee = NA, drop = 0.12, part = 0.25,
                       etes = .etes(dates, nbr), recul = 0) {
  if (!ncol(etes) || all(is.na(etes))) return(NULL)
  rien <- list(baisse = 0, part = 0, confirmee = FALSE)
  if (sum(colSums(!is.na(etes)) > 0) < 2L) return(rien)
  b <- .baisses(etes)
  a <- as.integer(colnames(b$avant))
  d <- sweep(b$avant - b$apres, 2, rep_len(recul, length(a)))
  p <- colMeans(d >= drop, na.rm = TRUE)
  p[colMeans(!is.na(d)) < 0.5] <- NA
  if (!is.na(annee)) p[abs(a - annee) > 1] <- NA
  if (all(is.na(p))) return(NULL)
  k <- which.max(p)
  tombe <- !is.na(d[, k]) & d[, k] >= drop
  r <- list(baisse = mean(d[, k], na.rm = TRUE), part = p[[k]], confirmee = p[[k]] >= part,
            tombe = tombe)
  if (!r$confirmee) return(r)
  av <- mean(b$avant[tombe, k])
  ap <- mean(b$apres[tombe, k])
  x <- nbr[tombe, , drop = FALSE]
  s <- colMeans(x, na.rm = TRUE)
  s[colMeans(is.na(x)) >= 0.5] <- NA
  # Images du dernier ete d'avant a l'ete le plus bas : ensuite, ca repousse.
  an <- as.integer(format(dates, "%Y"))
  mois <- as.integer(format(dates, "%m"))
  toutes <- as.integer(colnames(etes))
  j <- match(a[k], toutes)
  apres <- j:min(length(toutes), j + 1L)
  bas <- toutes[apres[which.min(colMeans(etes[tombe, apres, drop = FALSE], na.rm = TRUE))]]
  i <- which(!is.na(s) & mois %in% 5:10 & an >= toutes[j - 1L] & (an < bas | (an == bas & mois <= 9)))
  i <- i[order(dates[i])]
  # Une coupe en plusieurs fois est datee de la derniere image encore verte.
  intact <- i[s[i] >= av - (av - ap) * 0.4]
  if (!length(intact)) return(r)
  debut <- max(dates[intact])
  # En mai et en octobre, un feuillu sans feuilles ressemble a une coupe.
  nu <- i[dates[i] > debut & mois[i] %in% 6:9 & s[i] <= ap + (av - ap) * 0.4]
  if (!length(nu)) return(r)
  r$debut <- debut
  r$fin <- min(dates[nu])
  r
}

# AAJJJ (sortie de nemetonsar) en Date.
.aajjj <- function(x) as.Date(sprintf("20%05d", as.integer(x)), "%Y%j")

.lire_radar <- function(radar) {
  if (is.null(radar)) return(NULL)
  if (is.character(radar)) {
    f <- file.path(radar, c("objets.tif", "dates.tif"))
    if (!all(file.exists(f))) {
      cli::cli_abort("{.path {radar}} must hold objets.tif and dates.tif (output of nemetonsar_detecter()).")
    }
    radar <- c(terra::rast(f[1]), terra::rast(f[2]))
  }
  if (!inherits(radar, "SpatRaster") || terra::nlyr(radar) != 2L) {
    cli::cli_abort("{.arg radar} must be a directory or a two-layer SpatRaster (objects, YYDDD dates).")
  }
  names(radar) <- c("objet", "date")
  radar
}

# Dates SUFOSAT (AAJJJ, 0 = pas de coupe), chemin ou SpatRaster ; NA hors coupe.
.lire_sufosat <- function(x, g) {
  if (is.character(x)) {
    if (length(x) != 1L || !file.exists(x)) cli::cli_abort("{.arg sufosat} does not exist: {.path {x}}.")
    x <- terra::rast(x)
  }
  if (!inherits(x, "SpatRaster") || terra::nlyr(x) != 1L) {
    cli::cli_abort("{.arg sufosat} must be the one-layer raster of YYDDD dates (not the probabilities).")
  }
  zone <- terra::ext(terra::project(terra::as.polygons(terra::ext(g), crs = terra::crs(g)), terra::crs(x)))
  x <- tryCatch(terra::crop(x, zone + 5 * terra::res(x)[1]), error = function(e) {
    cli::cli_abort("{.arg sufosat} does not cover the species map.")
  })
  # En decimal : terra projette le vide d'un raster INT4U en 4294967296.
  x <- terra::setValues(terra::rast(x), as.numeric(.valeurs(x)))
  v <- .sur_grille(x, g)
  v[!is.finite(v) | v <= 0] <- NA
  if (any(v < 14001 | v > 99366 | v %% 1000 < 1 | v %% 1000 > 366, na.rm = TRUE)) {
    cli::cli_abort("{.arg sufosat} must hold YYDDD dates (for example 22194).")
  }
  v
}

# Table des zones radar : date mediane et concentration des dates.
.zones_radar <- function(radar) {
  o <- .valeurs(radar[["objet"]])
  j <- .valeurs(radar[["date"]])
  ids <- sort(unique(o[!is.na(o)]))
  ha <- prod(terra::res(radar)) / 1e4
  do.call(rbind, lapply(ids, function(i) {
    x <- as.numeric(.aajjj(j[which(o == i & !is.na(j))]))
    med <- if (length(x)) sort(x)[(length(x) + 1L) %/% 2L] else NA_real_
    data.frame(zone = i, surface_ha = sum(o == i, na.rm = TRUE) * ha,
               date_radar = as.Date(med, origin = "1970-01-01"),
               dates_groupees = if (length(x)) mean(abs(x - med) <= 60) else NA_real_)
  }))
}

# NBR de mai a octobre des pixels Sentinel-2 de chaque zone, et baisse d'ete de
# la foret `temoin` (raster : 1 = foret hors zone). `maille` : ligne de `nbr`
# de chaque pixel radar `cel`.
.series_zones <- function(scenes, radar, temoin, max_temoin = 5000L) {
  k <- which(as.integer(format(scenes$date, "%m")) %in% 5:10)
  z <- .valeurs(radar[["objet"]])
  cel <- which(!is.na(z))
  nbr <- tem <- matrix(NA_real_, 0L, length(k))
  maille <- integer(length(cel))
  ref <- NULL
  mailles <- function(r, i, n) terra::cellFromXY(n, terra::crds(terra::project(
    terra::vect(terra::xyFromCell(r, i), crs = terra::crs(r)), terra::crs(n))))
  for (j in seq_along(k)) {
    n <- aef_nbr(scenes$dossier[k[j]])
    if (is.null(ref)) {
      # Chaque pixel radar prend la maille Sentinel-2 qui le contient.
      grille <- terra::rast(n)
      cs <- mailles(radar, cel, grille)
      u <- unique(cs[!is.na(cs)])
      maille <- match(cs, u)
      t <- unique(mailles(temoin, which(!is.na(.valeurs(temoin))), grille))
      t <- setdiff(t[!is.na(t)], u)
      if (length(t) > max_temoin) t <- t[round(seq(1, length(t), length.out = max_temoin))]
      nbr <- matrix(NA_real_, length(u), length(k))
      tem <- matrix(NA_real_, length(t), length(k))
    }
    if (is.null(ref) || !terra::compareGeom(n, ref, stopOnError = FALSE)) {
      ref <- terra::rast(n)
      iu <- if (length(u)) mailles(grille, u, ref) else integer()
      it <- if (length(t)) mailles(grille, t, ref) else integer()
    }
    v <- .valeurs(n)
    nbr[, j] <- v[iu]
    tem[, j] <- v[it]
  }
  dates <- scenes$date[k]
  list(dates = dates, nbr = nbr, etes = .etes(dates, nbr), recul = .recul_foret(.etes(dates, tem)),
       zone = z[cel], maille = maille, cel = cel)
}

# Regle appliquee a une zone. Dates radar groupees : a un an pres, `part[1]`.
# Dispersees, leur mediane ne dit pas l'annee : toutes, mais `part[2]`.
# `px` : pixels radar ou le NBR baisse.
.coupe_zone <- function(s, zone, date, groupe, drop, part) {
  annee <- if (isTRUE(groupe)) as.integer(format(date, "%Y")) else NA
  part <- if (isTRUE(groupe)) part[1] else part[2]
  i <- which(s$zone == zone)
  m <- s$maille[i]
  r <- .coupe_nbr(s$dates, s$nbr[m, , drop = FALSE], annee, drop, part,
                  etes = s$etes[m, , drop = FALSE], recul = s$recul)
  if (!is.null(r)) r$px <- s$cel[i][which(r$tombe)]
  r
}

# Coupes que le radar ne signale pas : taches de pixels dont le NBR d'ete baisse
# de 0,15 de plus que la foret, la meme annee ou presque. Sans radar pour designer
# le lieu, il faut en plus une foret dense avant (0,65), un coeur de 3 x 3 pixels,
# une baisse moyenne de 0,20 et une baisse encore visible l'autre ete (0,04).
# `foret` : raster, 1 = foret a parcourir. NULL sans tache.
.coupes_s2 <- function(scenes, foret, pixel = 0.15, moyenne = 0.20, avant = 0.65,
                       second = 0.04, mini = 0.5) {
  an <- as.integer(format(scenes$date, "%Y"))
  ete <- as.integer(format(scenes$date, "%m")) %in% 6:9
  annees <- sort(unique(an[ete]))
  if (length(annees) < 3L) return(NULL)
  g <- terra::rast(aef_nbr(scenes$dossier[which(ete)[1]]))
  cel <- which(!is.na(.sur_grille(foret, g)))
  if (!length(cel)) return(NULL)
  etes <- vapply(annees, function(a) {
    v <- vapply(scenes$dossier[ete & an == a], function(d) {
      n <- aef_nbr(d)
      if (!terra::compareGeom(n, g, stopOnError = FALSE)) n <- terra::resample(n, g)
      .valeurs(n)[cel]
    }, numeric(length(cel)))
    apply(matrix(v, length(cel)), 1, stats::median, na.rm = TRUE)
  }, numeric(length(cel)))
  etes <- matrix(etes, length(cel), dimnames = list(NULL, annees))
  temoin <- round(seq(1, length(cel), length.out = min(5000L, length(cel))))
  b <- .baisses(etes)
  d <- sweep(b$avant - b$apres, 2, .recul_foret(etes[temoin, , drop = FALSE]))
  d[is.na(d)] <- -Inf
  k <- max.col(d, "first")
  m <- d[cbind(seq_along(k), k)]
  v <- rep(NA_real_, terra::ncell(g))
  v[cel[m >= pixel]] <- 1
  if (all(is.na(v))) return(NULL)
  tache <- .valeurs(terra::patches(terra::setValues(g, v), directions = 4))
  coeur <- .valeurs(terra::focal(terra::setValues(g, ifelse(is.na(v), 0, 1)), 3, "min", fillvalue = 0)) == 1
  ha <- prod(terra::res(g)) / 1e4
  tab <- lapply(split(seq_along(cel), tache[cel]), function(i) {
    n <- table(k[i])
    j <- as.integer(names(n)[which.max(n)]) + 1L
    e <- colMeans(etes[i, , drop = FALSE], na.rm = TRUE)
    av <- mean(e[max(1, j - 2):(j - 1)])
    # Le moins bas des deux etes ; inconnu pour la derniere annee.
    reste <- if (j < length(e)) min(av - e[j:(j + 1)]) else NA
    ok <- length(i) * ha >= mini * (1 - 1e-9) && isTRUE(av >= avant) && any(coeur[cel[i]]) &&
      mean(m[i]) >= moyenne && !isTRUE(reste < second)
    data.frame(tache = tache[cel[i[1]]], annee = annees[j], surface_ha = length(i) * ha,
               baisse = mean(m[i]), ok = ok)
  })
  tab <- do.call(rbind, tab)
  tab <- tab[tab$ok, , drop = FALSE]
  if (!nrow(tab)) return(NULL)
  tache[!tache %in% tab$tache] <- NA
  r <- terra::setValues(g, tache)
  names(r) <- "objet"
  list(raster = r, taches = tab)
}

#' Map of forest events: species, event and date
#'
#' Crosses a species map with what happened to the forest: fires and
#' clear-cuts confirmed by Sentinel-2, patches seen by the Sentinel-1 radar
#' only, and possible dieback. Each pixel gets a species, an event and the
#' two dates that bracket it.
#'
#' @section Rules:
#' * **Fire** (`fires` needed): the drop of the burn ratio ([aef_nbr()])
#'   between the last clear image before the fire and the first clear one at
#'   least 10 days after. *Fire*: patch of at least `min_fire` hectares above
#'   `dnbr[2]`, touching the perimeter. *Probable light fire*: drop between
#'   the two values of `dnbr`, inside the perimeter or a radar patch of the
#'   fire. The date is that of `fires`.
#' * **Clear-cut** (`radar` needed): radar patch, not a fire, where enough
#'   pixels lose burn ratio. A pixel counts when its summer value falls by at
#'   least `drop` more than the surrounding forest did that year: mean of up
#'   to two summers before, against the lower of the two that follow. When
#'   the radar dates of the patch are grouped, the share of such pixels must
#'   reach `drop_share[1]`, within a year of their median. When they are
#'   scattered, their median does not give the year: all years are searched
#'   and the share must reach `drop_share[2]`. Below half of the patch, only
#'   the pixels that fall are marked. The dates are the last image with the
#'   canopy still there and the first one without: Sentinel-2 dates, not the
#'   radar's.
#'   With `sufosat`, a radar patch is also a clear-cut when the published map
#'   covers at least `sufosat_min` of it: only the pixels of that map are then
#'   marked. A patch of the published map alone (0.1 ha or more) is a
#'   clear-cut if its burn ratio falls by the same rule. Without that fall,
#'   the date is the one of SUFOSAT.
#' * **To be checked**: radar patch that Sentinel-2 does not cover, or
#'   without a drop although its radar dates are grouped (half of them or
#'   more within 60 days of their median). A patch with neither is set aside:
#'   it stays in the `zones` table, not on the map.
#' * **Probable clear-cut** (`s2_only`): cut that neither the radar nor
#'   SUFOSAT shows, searched in the whole forest with Sentinel-2 alone.
#'   Without a radar patch to point at the place, more is asked: at least
#'   0.5 ha of touching pixels that fall by 0.15 more than the forest, 0.20 on
#'   average, a dense forest before (0.65), a core of 3 x 3 pixels, and a fall
#'   still seen the other summer (0.04). Three summers are needed. In the last
#'   one there is no other summer to confirm.
#' * **Possible dieback** (`icd` needed): alert level 2 or more. It means
#'   abnormal foliage that year, possibly drought, not dead trees.
#'
#' Fire goes first, then clear-cut, probable clear-cut, to be checked, and
#' dieback.
#'
#' @section How the clear-cut rule was set: On 123 squares of 10 km spread over
#'   the eleven ecological regions of France: 3 363 patches of the published
#'   SUFOSAT map (2019-2024) against 4 005 patches of the same shape laid at
#'   random in forest that SUFOSAT leaves untouched. The default rule keeps
#'   89 % of the former and 4.5 % of the latter; some of the latter are real
#'   cuts. The previous rule (mean over the patch, 0.20) kept 33 % and 0.2 %.
#'   SUFOSAT is not the truth: on 54 of its patches judged on yearly SPOT
#'   images, 27 showed a clear cut, 11 a partial one and 16 none. In Dabo,
#'   which was not used to set `drop`, 12 of the 13 cuts found by the radar
#'   are confirmed, 6 with the previous rule.
#'
#'   Probable clear-cuts were judged on 48 other places of the same squares,
#'   absent from SUFOSAT. The rule keeps 33 of them: 21 clear cuts, 7 partial
#'   ones and 5 errors. This is a little optimistic: the mean fall of 0.20 was
#'   chosen on these places.
#'
#' @section Limits: Nothing was checked in the field. The burn ratio tells that
#'   the canopy fell, not why: on the DISFOR reference pixels, within a year
#'   of the event and without the comparison to the forest around, 96 % of the
#'   clear-cuts pass, but also 64 % of the thinnings, 88 % of the insect
#'   diebacks and 7 % of the undisturbed pixels. False alarms are more frequent in the Alps (14 %), Corsica (10 %) and the west
#'   (9 %). The rule
#'   was set on Sen2Cor images; Dabo is the check on THEIA ones. The burn
#'   ratio does not see a ground fire that spared the crowns. `sufosat_min`
#'   was chosen on Dabo alone. SUFOSAT reads the same radar as `radar`: it is
#'   a second method, not an independent observation.
#'
#' @section Licence: The published SUFOSAT map (CESBIO, THEIA,
#'   \doi{10.71961/M18T-KB92}) is CC BY-NC 4.0: cite it, and do not use
#'   commercially a map made with `sufosat`.
#'
#' @param map Species map: path or SpatRaster ([aef_read_species_map()]).
#' @param s2_dir Directory of Sentinel-2 scenes, one folder each, with
#'   `B8A.tif`, `B12.tif` and `SCL.tif`; the date is read in the folder name.
#' @param fires sf perimeters with a `debut` column (date), as
#'   [effis_fires()] returns; `NULL`: no fire is looked for, and a fire seen
#'   by the radar would be called a clear-cut.
#' @param radar Output directory of `nemetonsar::nemetonsar_detecter()`
#'   (`objets.tif`, `dates.tif`), or a SpatRaster with these two layers.
#' @param sufosat Optional published SUFOSAT map: raster of the dates (YYDDD),
#'   path or SpatRaster, for example from
#'   `nemeton::load_theia_source("sufosat", aoi, asset = "dates")`.
#' @param sufosat_min Share of a radar patch that `sufosat` must cover to
#'   confirm it.
#' @param icd Yearly output of `nemeton::run_icd_decoloration()`: path or
#'   SpatRaster with the layers `niveau` and `mois_alerte`.
#' @param icd_year Year of `icd`. Default: read in the file name.
#' @param aoi Optional area; the map is masked to it.
#' @param dnbr Drops of the burn ratio for a light and a clear fire.
#' @param drop Drop of the summer burn ratio, beyond that of the surrounding
#'   forest, for a pixel to count as cut.
#' @param drop_share Share of such pixels that confirms a clear-cut: when the
#'   radar dates of the patch are grouped, then when they are scattered.
#' @param min_fire Smallest fire patch, in hectares.
#' @param dir Optional directory where `evenements.tif`, `evenements.gpkg`,
#'   `surfaces_ha.csv` and `zones_radar.csv` are written.
#' @param s2_only Also search the clear-cuts that the radar misses, with
#'   Sentinel-2 alone? A fire missing from `fires` can then be called one.
#' @return A list: `raster` (layers `essence`, `evenement`, `date_debut`,
#'   `date_fin`, dates as YYYYMMDD), `polygons` (sf), `areas` (hectares by
#'   species and event), `zones` (one row per patch, with its
#'   `source`, radar, SUFOSAT or Sentinel-2, the share covered by SUFOSAT, the mean
#'   drop, the share of pixels that fall and the decision), `fires` (images used for each fire), `classes` (code to
#'   species name).
#' @seealso [aef_events_plot()], [aef_disturbances()].
#' @export
aef_events <- function(map, s2_dir, fires = NULL, radar = NULL, icd = NULL, icd_year = NULL,
                       aoi = NULL, dnbr = c(0.10, 0.27), drop = 0.12, min_fire = 4, dir = NULL,
                       sufosat = NULL, sufosat_min = 0.4, drop_share = c(0.25, 0.4),
                       s2_only = TRUE) {
  if (!is.numeric(dnbr) || length(dnbr) != 2L || anyNA(dnbr) || dnbr[1] <= 0 || dnbr[1] >= dnbr[2]) {
    cli::cli_abort("{.arg dnbr} must be two increasing positive numbers.")
  }
  if (!is.numeric(sufosat_min) || length(sufosat_min) != 1L || is.na(sufosat_min) ||
      sufosat_min <= 0 || sufosat_min > 1) {
    cli::cli_abort("{.arg sufosat_min} must be a number above 0, at most 1.")
  }
  if (!is.logical(s2_only) || length(s2_only) != 1L || is.na(s2_only)) {
    cli::cli_abort("{.arg s2_only} must be TRUE or FALSE.")
  }
  if (!is.numeric(drop) || length(drop) != 1L || is.na(drop) || drop <= 0) {
    cli::cli_abort("{.arg drop} must be a positive number.")
  }
  if (!is.numeric(drop_share) || length(drop_share) != 2L || anyNA(drop_share) ||
      any(drop_share <= 0 | drop_share > 1)) {
    cli::cli_abort("{.arg drop_share} must be two numbers above 0, at most 1.")
  }
  map <- aef_read_species_map(map)
  codes <- .codes_classes(map)
  g <- terra::rast(map, nlyrs = 1L)
  ess <- .valeurs(map[["class"]])
  if (!is.null(aoi)) ess[!.dedans(terra::vect(.aef_aoi_sf(aoi)), g)] <- NA
  foret <- !is.na(ess)
  if (!any(foret)) cli::cli_abort("The species map has no classified pixel in the area.")
  scenes <- .s2_scenes(s2_dir)
  radar <- .lire_radar(radar)
  suf <- if (!is.null(sufosat)) .lire_sufosat(sufosat, g)

  ev <- ifelse(foret, 0L, NA_integer_)
  d1 <- d2 <- rep(NA_integer_, length(ev))

  # Deperissement
  if (!is.null(icd)) {
    if (is.character(icd)) {
      if (is.null(icd_year)) icd_year <- suppressWarnings(as.integer(sub("\\.tif$", "", basename(icd))))
      icd <- terra::rast(icd)
    }
    if (!all(c("niveau", "mois_alerte") %in% names(icd))) {
      cli::cli_abort("{.arg icd} must have the layers {.val niveau} and {.val mois_alerte}.")
    }
    if (length(icd_year) != 1L || is.na(icd_year)) cli::cli_abort("{.arg icd_year} is needed.")
    niv <- .sur_grille(icd[["niveau"]], g)
    mois <- .sur_grille(icd[["mois_alerte"]], g)
    ev[foret & is.na(niv)] <- 9L
    i <- which(foret & !is.na(niv) & niv >= 2)
    ev[i] <- 1L
    j <- i[!is.na(mois[i])]
    deb <- as.Date(sprintf("%d-%02d-01", as.integer(icd_year), as.integer(mois[j])))
    suiv <- as.Date(format(deb + 31, "%Y-%m-01"))
    d1[j] <- .entier_date(deb)
    d2[j] <- .entier_date(suiv - 1)
  }

  # Feux
  objet <- if (is.null(radar)) rep(NA_real_, length(ev)) else .sur_grille(radar[["objet"]], g)
  net <- leger <- rep(FALSE, length(ev))
  jour_feu <- rep(NA_integer_, length(ev))
  zones_feu <- numeric()
  suivi <- NULL
  if (!is.null(fires) && NROW(fires)) {
    if (!inherits(fires, "sf") || !"debut" %in% names(fires)) {
      cli::cli_abort("{.arg fires} must be sf with a {.field debut} column.")
    }
    for (f in seq_len(nrow(fires))) {
      jour <- as.Date(substr(as.character(fires$debut[f]), 1, 10))
      p <- terra::vect(sf::st_geometry(fires[f, ]))
      dedans <- .dedans(p, g)
      if (is.na(jour) || !any(dedans & foret)) next
      k <- .scenes_feu(scenes, p, jour)
      suivi <- rbind(suivi, data.frame(
        feu = f, debut = jour, image_avant = scenes$date[k[["avant"]]],
        image_apres = scenes$date[k[["apres"]]]))
      if (anyNA(k)) {
        cli::cli_warn("Fire of {jour}: no clear Sentinel-2 image on both sides, not mapped.")
        next
      }
      av <- aef_nbr(scenes$dossier[k[["avant"]]])
      ap <- aef_nbr(scenes$dossier[k[["apres"]]])
      if (!terra::compareGeom(av, ap, stopOnError = FALSE)) ap <- terra::resample(ap, av)
      q <- av - ap
      t <- terra::patches(terra::ifel(q > dnbr[2], 1, NA), directions = 8)
      vt <- .valeurs(t)
      n <- table(vt)
      grand <- as.numeric(names(n))[n * prod(terra::res(q)) / 1e4 >= min_fire * (1 - 1e-9)]
      garde <- intersect(grand, unique(vt[.dedans(p, q)]))
      ici <- .sur_grille(terra::setValues(t, ifelse(vt %in% garde, 1, NA)), g)
      ici <- foret & !is.na(ici)
      q10 <- .sur_grille(q, g)
      # Zones radar du feu : au moins la moitie dans le perimetre ou la tache.
      part <- tapply(dedans | ici, objet, mean)
      zf <- as.numeric(names(part))[part >= 0.5]
      baisse <- !is.na(q10) & q10 > dnbr[1]
      doux <- foret & baisse & !ici & (dedans | objet %in% zf)
      net <- net | ici
      leger <- leger | doux
      jour_feu[ici | doux] <- .entier_date(jour)
      zones_feu <- union(zones_feu, zf)
    }
    leger <- leger & !net
  }

  # Foret de reference : hors des zones du radar et de SUFOSAT, et hors des feux.
  temoin <- terra::setValues(g, ifelse(foret & is.na(objet) & !net & !leger &
                                         (if (is.null(suf)) TRUE else is.na(suf)), 1, NA))
  # Pixels de la carte ou le NBR baisse, d'apres les cellules `px` de `r`.
  tombe <- function(r, px) {
    v <- rep(NA_real_, terra::ncell(r))
    v[px] <- 1
    !is.na(.sur_grille(terra::setValues(terra::rast(r, nlyrs = 1L), v), g))
  }

  # Zones du radar
  avant <- list(ev = ev, d1 = d1, d2 = d2)
  zones <- NULL
  if (!is.null(radar)) {
    zones <- .zones_radar(radar)
    if (!is.null(zones)) {
      zones$source <- "radar"
      zones$part_sufosat <- NA_real_
      if (!is.null(suf)) {
        part <- tapply(!is.na(suf), objet, mean)
        zones$part_sufosat <- as.numeric(part[as.character(zones$zone)])
      }
      s <- .series_zones(scenes, radar, temoin)
      zones$baisse_nbr <- NA_real_
      zones$part_baisse <- NA_real_
      zones$date_debut <- as.Date(NA)
      zones$date_fin <- as.Date(NA)
      zones$decision <- "hors de la carte"
      sur <- unique(objet[foret])
      for (i in which(zones$zone %in% sur)) {
        z <- zones$zone[i]
        groupe <- isTRUE(zones$dates_groupees[i] >= 0.5)
        c0 <- if (z %in% zones_feu) NULL else {
          .coupe_zone(s, z, zones$date_radar[i], groupe, drop, drop_share)
        }
        zones$baisse_nbr[i] <- c0$baisse %||% NA_real_
        zones$part_baisse[i] <- c0$part %||% NA_real_
        zones$decision[i] <- if (z %in% zones_feu) "feu"
          else if (isTRUE(c0$confirmee)) "coupe rase"
          else if (is.null(c0)) "\u00e0 v\u00e9rifier : hors Sentinel-2"
          else if (groupe) "\u00e0 v\u00e9rifier : sans baisse du NBR"
          else "\u00e9cart\u00e9e"
        if (isTRUE(c0$confirmee) && !is.null(c0$debut)) {
          zones$date_debut[i] <- c0$debut
          zones$date_fin[i] <- c0$fin
        } else if (groupe && grepl("rifier", zones$decision[i])) {
          zones$date_debut[i] <- zones$date_fin[i] <- zones$date_radar[i]
        }
        code <- if (zones$decision[i] == "coupe rase") 2L
          else if (grepl("rifier", zones$decision[i])) 4L else NA_integer_
        if (is.na(code)) next
        px <- which(foret & objet == z)
        if (code == 2L && c0$part < 0.5) px <- px[tombe(radar, c0$px)[px]]
        ev[px] <- code
        d1[px] <- .entier_date(zones$date_debut[i])
        d2[px] <- .entier_date(zones$date_fin[i])
      }
    }
  }
  # Carte SUFOSAT publiee : zones radar qu'elle confirme, puis ses taches seules
  if (!is.null(suf)) {
    unite <- rep(NA_real_, length(ev))
    confirmees <- if (is.null(zones)) numeric() else {
      zones$zone[!zones$decision %in% c("feu", "coupe rase", "hors de la carte") &
                   !is.na(zones$part_sufosat) & zones$part_sufosat >= sufosat_min]
    }
    i <- which(foret & !is.na(suf) & objet %in% confirmees)
    unite[i] <- objet[i]
    prises <- c(confirmees, zones$zone[zones$decision %in% c("feu", "coupe rase")])
    t <- .valeurs(terra::patches(terra::setValues(g, ifelse(foret & !is.na(suf), 1, NA)), directions = 8))
    n <- table(t)
    seules <- as.numeric(names(n))[n * prod(terra::res(g)) / 1e4 >= 0.1 * (1 - 1e-9)]
    seules <- setdiff(seules, unique(t[objet %in% prises | net | leger]))
    base <- max(0, zones$zone)
    i <- which(t %in% seules)
    unite[i] <- base + match(t[i], seules)
    if (any(!is.na(unite))) {
      u <- terra::rast(g, nlyrs = 2L)
      terra::values(u) <- cbind(unite, ifelse(is.na(unite), NA, suf))
      names(u) <- c("objet", "date")
      tab <- .zones_radar(u)
      s <- .series_zones(scenes, u, temoin)
      for (k in seq_len(nrow(tab))) {
        z <- tab$zone[k]
        c0 <- .coupe_zone(s, z, tab$date_radar[k], tab$dates_groupees[k] >= 0.5, drop, drop_share)
        vue <- isTRUE(c0$confirmee)
        encadre <- vue && !is.null(c0$debut)
        d <- if (encadre) c(c0$debut, c0$fin) else rep(tab$date_radar[k], 2)
        if (z > base) {
          neuf <- data.frame(tab[k, ], source = "SUFOSAT", part_sufosat = 1,
                             baisse_nbr = c0$baisse %||% NA_real_,
                             part_baisse = c0$part %||% NA_real_, date_debut = as.Date(NA),
                             date_fin = as.Date(NA),
                             decision = if (vue) "coupe rase"
                               else if (is.null(c0)) "\u00e0 v\u00e9rifier : hors Sentinel-2"
                               else "\u00e9cart\u00e9e")
          zones <- rbind(zones, neuf[, if (is.null(zones)) names(neuf) else names(zones)])
        } else {
          zones$decision[zones$zone == z] <- "coupe rase (SUFOSAT)"
          # Hors des pixels de SUFOSAT, la zone radar est rendue a la carte.
          px <- which(foret & objet == z)
          ev[px] <- avant$ev[px]
          d1[px] <- avant$d1[px]
          d2[px] <- avant$d2[px]
        }
        l <- which(zones$zone == z)
        if (zones$decision[l] == "\u00e9cart\u00e9e") next
        zones$date_debut[l] <- d[1]
        zones$date_fin[l] <- d[2]
        px <- which(unite == z)
        if (z > base && vue && c0$part < 0.5) px <- px[tombe(u, c0$px)[px]]
        ev[px] <- if (grepl("^coupe", zones$decision[l])) 2L else 4L
        d1[px] <- .entier_date(d[1])
        d2[px] <- .entier_date(d[2])
      }
      rownames(zones) <- NULL
    }
  }
  # Coupes que ni le radar ni SUFOSAT ne montrent
  if (s2_only) {
    libre <- terra::setValues(g, ifelse(foret & !net & !leger, 1, NA))
    s2 <- .coupes_s2(scenes, libre)
    if (!is.null(s2)) {
      tache <- .sur_grille(s2$raster, g)
      tache[!foret | net | leger] <- NA
      s <- .series_zones(scenes, s2$raster, temoin)
      base <- max(0, zones$zone)
      for (i in seq_len(nrow(s2$taches))) {
        x <- s2$taches[i, ]
        px <- which(tache == x$tache)
        # Deja sur la carte pour moitie ou plus : rien a ajouter.
        if (!length(px) || mean(ev[px] == 2L) >= 0.5) next
        c0 <- .coupe_zone(s, x$tache, as.Date(sprintf("%d-07-01", x$annee)), TRUE, 0.15, c(0.25, 0.25))
        d <- if (is.null(c0$debut)) as.Date(sprintf(c("%d-06-01", "%d-09-30"), x$annee + c(-1L, 1L)))
          else c(c0$debut, c0$fin)
        base <- base + 1
        neuf <- data.frame(zone = base, surface_ha = x$surface_ha, date_radar = as.Date(NA),
                           dates_groupees = NA_real_, source = "Sentinel-2", part_sufosat = NA_real_,
                           baisse_nbr = x$baisse, part_baisse = 1, date_debut = d[1], date_fin = d[2],
                           decision = "coupe probable")
        zones <- rbind(zones, neuf[, if (is.null(zones)) names(neuf) else names(zones)])
        px <- px[ev[px] != 2L]
        ev[px] <- 6L
        d1[px] <- .entier_date(d[1])
        d2[px] <- .entier_date(d[2])
      }
      rownames(zones) <- NULL
    }
  }
  ev[leger] <- 5L
  ev[net] <- 3L
  d1[leger | net] <- d2[leger | net] <- jour_feu[leger | net]

  r <- terra::rast(g, nlyrs = 4L)
  terra::values(r) <- cbind(ess, ev, d1, d2)
  names(r) <- c("essence", "evenement", "date_debut", "date_fin")
  nom_ess <- codes[as.character(ess)]
  nom_ev <- .EVENEMENTS[as.character(ev)]
  ha <- prod(terra::res(g)) / 1e4
  surf <- as.data.frame(table(essence = nom_ess[foret], evenement = nom_ev[foret]),
                        responseName = "surface_ha", stringsAsFactors = FALSE)
  surf$surface_ha <- surf$surface_ha * ha
  surf <- surf[surf$surface_ha > 0, ]
  rownames(surf) <- NULL

  cle <- factor(ifelse(foret, paste(ess, ev, d1, d2), NA))
  p <- terra::as.polygons(terra::setValues(g, as.integer(cle)))
  names(p) <- "k"
  p <- terra::disagg(p)
  m <- match(p$k, as.integer(cle))
  en_date <- function(x) as.Date(as.character(x), "%Y%m%d")
  p <- sf::st_as_sf(p)
  p <- sf::st_sf(essence = unname(nom_ess[m]), evenement = unname(nom_ev[m]),
                 date_debut = en_date(d1[m]), date_fin = en_date(d2[m]),
                 geometry = sf::st_geometry(p))
  p$surface_ha <- round(as.numeric(sf::st_area(p)) / 1e4, 3)
  res <- list(raster = r, polygons = p, areas = surf, zones = zones, fires = suivi,
              classes = codes)
  if (!is.null(dir)) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    terra::metags(r) <- c(CLASSES = .json(as.list(codes)), EVENEMENTS = .json(as.list(.EVENEMENTS)))
    terra::writeRaster(r, file.path(dir, "evenements.tif"), overwrite = TRUE, datatype = "INT4S",
                       gdal = "COMPRESS=DEFLATE")
    sf::st_write(p, file.path(dir, "evenements.gpkg"), layer = "evenements",
                 delete_dsn = TRUE, quiet = TRUE)
    utils::write.csv(surf, file.path(dir, "surfaces_ha.csv"), row.names = FALSE)
    if (!is.null(zones)) utils::write.csv(zones, file.path(dir, "zones_radar.csv"), row.names = FALSE)
  }
  res
}

# Codes de la carte -> noms d'essences.
.codes_classes <- function(map) {
  cl <- jsonlite::fromJSON(.tags(map)$CLASSES)
  stats::setNames(as.character(unlist(cl)), names(cl))
}

#' Draw the map of forest events
#'
#' Two panels: species, then events.
#'
#' @param events Result of [aef_events()].
#' @param file PNG file to write.
#' @param aoi Optional outline.
#' @param fires Optional fire perimeters, drawn as dashed lines.
#' @param title Name of the area.
#' @return `file`, invisibly.
#' @export
aef_events_plot <- function(events, file, aoi = NULL, fires = NULL, title = "") {
  r <- events$raster
  ess <- .valeurs(r[["essence"]])
  ev <- .valeurs(r[["evenement"]])
  noms <- events$areas
  tot <- sort(tapply(noms$surface_ha, noms$essence, sum), decreasing = TRUE)
  tete <- names(tot)[seq_len(min(5L, length(tot)))]
  # Dans l'ordre des codes : memes couleurs d'une carte a l'autre.
  tete <- intersect(events$classes, tete)
  k <- match(events$classes[as.character(ess)], tete)
  k[is.na(k) & !is.na(ess)] <- length(tete) + 1L
  coul <- c("#8fbf6a", "#1f6f8b", "#d98032", "#e6c229", "#b04a8c")[seq_along(tete)]
  lab <- tete
  if (length(tot) > length(tete)) {
    coul <- c(coul, "#777777")
    lab <- c(lab, "Autres")
  }
  ordre <- intersect(c("3", "5", "2", "6", "1", "4", "0", "9"), as.character(unique(ev)))
  crs <- terra::crs(r)
  vers <- function(x) if (is.null(x)) NULL else terra::project(terra::vect(sf::st_geometry(sf::st_as_sf(x))), crs)
  contour <- vers(aoi)
  feux <- vers(fires)
  emprise <- terra::ext(terra::trim(r[["essence"]])) + 100
  grDevices::png(file, 1900, 1750, res = 160)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(2, 1))
  panneau <- function(v, col, lab, titre, tirets = NULL) {
    x <- terra::setValues(terra::rast(r, nlyrs = 1L), v)
    terra::plot(x, type = "interval", breaks = seq(0.5, length(col) + 0.5), col = col, legend = FALSE,
                axes = FALSE, mar = c(1, 1, 2.5, 15), ext = emprise, main = titre)
    if (!is.null(contour)) terra::lines(contour, col = "grey30")
    if (!is.null(tirets)) terra::lines(tirets, lty = 2)
    u <- graphics::par("usr")
    graphics::legend(u[2], u[4], lab, fill = col, bty = "n", xpd = NA, cex = 0.8)
  }
  panneau(k, coul, lab, trimws(paste(title, "- essences (AlphaEarth)"), whitespace = "[ -]"))
  panneau(match(as.character(ev), ordre), unname(.EVENEMENTS_COULEURS[ordre]),
          unname(.EVENEMENTS[ordre]), "\u00c9v\u00e9nements", feux)
  terra::sbar(1000, "bottomright", label = "1 km", cex = 0.7)
  invisible(file)
}
