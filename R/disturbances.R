# Coupes rases et feux : distance cosinus des embeddings AlphaEarth d'une
# annee a la suivante. Portage de la sous-commande detecter de
# perturbations_alphaearth.py.

.NATURES <- c("Feu", "Coupe rase (r\u00e9f\u00e9rence)", "Coupe rase probable",
              "Autre changement", "Feu possible (BDIFF)")
# Rang de la couleur de chaque nature dans la palette commune.
.RANG_NATURE <- c(7L, 6L, 0L, 4L, 1L)

#' Clear-cuts and fires from year-to-year changes of the embeddings
#'
#' Each 10 m pixel carries a 64-number vector per year. While the stand does
#' not change the vector moves little; after a clear-cut or a fire it moves
#' clearly. The score is the cosine distance between two consecutive years
#' (0: identical). Forest patches above a threshold become polygons, then are
#' named: a fire when half of the patch lies in a reference fire perimeter
#' (EFFIS or yours), a reference clear-cut when half lies in `cuts`, a probable
#' clear-cut when the vector moved towards the non-forest surfaces of the
#' area, otherwise another change. Remaining patches of a municipality with a
#' fire declared in the BDIFF are tied to it when their area matches the
#' declared area.
#'
#' AlphaEarth is annual: an event of year N shows when comparing N-1 and N,
#' once N is published (usually in the spring of N+1). The score says "it
#' changed", not why: clear-cut, windthrow, sudden dieback and fire look alike.
#'
#' @param aoi Study area, any CRS.
#' @param years At least two years, compared two by two.
#' @param forest Optional forest polygons (BD Foret V2 from
#'   [bdforet_fetch()]). Without it the whole area is analysed, crops
#'   included, and no patch can be called a probable clear-cut.
#' @param exclude_codes `code_tfv` codes of `forest` that are not forest.
#' @param fires Optional reference fire perimeters: [effis_fires()], your own
#'   polygons with an `annee` column (or a date), or a list of such layers.
#' @param cuts Optional known clear-cuts (polygons).
#' @param bdiff Optional fires of [bdiff_fires()].
#' @param threshold `"z"`: median + `z` robust deviations of the forest
#'   pixels; `"fire"`: the distance that best separates the reference fire of
#'   the later year from the rest (falls back to `"z"`); or a number.
#' @param z Robust deviations above the median.
#' @param axis_threshold Cosine with the forest-to-non-forest direction above
#'   which a patch is a probable clear-cut.
#' @param min_area Smallest patch, in hectares.
#' @param dir Optional output directory: rasters `changement_<a>_<b>_l93.tif`,
#'   polygons `perturbations_<a>_<b>.gpkg`, QGIS styles,
#'   `feux_reference.gpkg` and `perturbations.json`.
#' @param cache_dir,index See [aef_fetch()].
#' @return A list: `pairs` (one element per pair: `distance` SpatRaster,
#'   `patches` sf, `summary`), `fires` (the reference fires), `summary` (the
#'   content of `perturbations.json`).
#' @export
aef_disturbances <- function(aoi, years, forest = NULL, exclude_codes = c("LA4", "LA6"),
                             fires = NULL, cuts = NULL, bdiff = NULL,
                             threshold = "z", z = 5, axis_threshold = 0.25,
                             min_area = 0.5, dir = NULL,
                             cache_dir = aef_cache_dir(), index = NULL) {
  years <- sort(unique(as.integer(years)))
  if (length(years) < 2) cli::cli_abort("{.arg years}: at least two years.")
  if (!(identical(threshold, "z") || identical(threshold, "fire") || is.numeric(threshold))) {
    cli::cli_abort("{.arg threshold} must be {.val z}, {.val fire} or a number.")
  }
  zone <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  emb <- aef_fetch(zone, years = years, crs = 2154, cache_dir = cache_dir, index = index)
  grille <- terra::rast(emb[[1]][[1]])
  pas <- terra::res(grille)[1]
  ha <- pas * pas / 1e4
  nr <- terra::nrow(grille)
  nc <- terra::ncol(grille)
  cli::cli_alert_info("Lambert-93 grid of {nc} x {nr} pixels of {pas} m; years {years}")

  presence <- function(v) !is.na(terra::values(terra::rasterize(v, grille), mat = FALSE))
  dans_zone <- presence(terra::vect(zone))
  if (!is.null(forest)) {
    forest <- .foret_seule(forest, exclude_codes)
    if (!nrow(forest)) cli::cli_abort("{.arg forest} is empty.")
    en_foret <- presence(terra::vect(sf::st_transform(forest, 2154)))
  } else {
    cli::cli_alert_info("No forest mask: the whole area is analysed, crops and vineyards included.")
    en_foret <- rep(TRUE, terra::ncell(grille))
  }
  etude <- dans_zone & en_foret
  if (!any(etude)) cli::cli_abort("No forest pixel in {.arg aoi}.")
  U <- lapply(emb, .unitaires)

  emprise <- .boite(as.vector(terra::ext(grille))[c(1, 3, 2, 4)])
  feux <- .references(fires, emprise, NULL)
  coupes <- .references(cuts, emprise, "r\u00e9f\u00e9rence de coupes")
  ras_coupes <- if (!is.null(coupes) && nrow(coupes)) presence(terra::vect(coupes)) else NULL
  if (!is.null(bdiff)) bdiff <- sf::st_transform(sf::st_as_sf(bdiff), 2154)

  px_min <- max(1, ceiling(min_area / ha))
  date_calcul <- format(Sys.Date())
  resume <- list(annees = years, date_calcul = date_calcul,
                 surface_foret_ha = round(sum(etude) * ha, 2), masque_foret = !is.null(forest),
                 codes_exclus = paste(exclude_codes, collapse = ","), surface_min_ha = min_area,
                 seuil_demande = threshold, seuil_z = z, seuil_axe = axis_threshold, paires = list())
  if (!is.null(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paires <- list()

  for (i in seq_len(length(years) - 1L)) {
    a <- years[i]
    b <- years[i + 1L]
    ua <- U[[as.character(a)]]
    ub <- U[[as.character(b)]]
    d <- .distance(ua, ub)
    valide <- etude & !is.na(d)
    if (!any(valide)) {
      cli::cli_alert_warning("{a} -> {b}: no valid pixel.")
      next
    }
    med <- stats::median(d[valide])
    mad <- max(stats::median(abs(d[valide] - med)) * 1.4826, 1e-6)
    seuil_z <- med + z * mad

    # Feux de la paire : ceux de l'annee d'arrivee et ceux de l'annee de depart
    # (un feu de fin d'annee pese surtout sur l'annee suivante).
    ras_feux <- integer(length(d))
    feux_p <- NULL
    if (!is.null(feux)) {
      feux_p <- feux[feux$annee %in% c(a, b) | is.na(feux$annee), ]
      if (nrow(feux_p)) {
        v <- terra::vect(feux_p)
        v$k <- seq_len(nrow(feux_p))
        ras_feux <- terra::values(terra::rasterize(v, grille, field = "k"), mat = FALSE)
        ras_feux[is.na(ras_feux)] <- 0L
      }
    }
    bdiff_p <- if (!is.null(bdiff)) bdiff[bdiff$annee %in% c(a, b), ] else NULL
    cal <- NULL
    du_b <- rep(FALSE, length(d))
    loin <- rep(FALSE, length(d))
    if (!is.null(feux_p) && nrow(feux_p)) {
      du_b <- ras_feux %in% which(feux_p$annee == b)
      loin <- .dilater(ras_feux > 0, nr, nc, 10)
      cal <- .seuil_sur_reference(d, valide & du_b, valide & !loin)
    }
    if (identical(threshold, "z")) {
      seuil <- seuil_z
      origine <- sprintf("m\u00e9diane + %g \u00e9carts robustes des pixels de for\u00eat", z)
    } else if (identical(threshold, "fire")) {
      if (is.null(cal) || !cal$separe) {
        seuil <- seuil_z
        origine <- sprintf("m\u00e9diane + %g \u00e9carts robustes (%s)", z,
                           if (is.null(cal)) sprintf("pas de feu de r\u00e9f\u00e9rence en %d pour r\u00e9gler le seuil", b)
                           else sprintf("le feu de r\u00e9f\u00e9rence de %d ne se distingue pas assez du reste pour r\u00e9gler le seuil", b))
      } else {
        seuil <- cal$seuil
        origine <- sprintf("r\u00e9gl\u00e9 sur le feu de r\u00e9f\u00e9rence de %d", b)
      }
    } else {
      seuil <- as.numeric(threshold)
      origine <- "fix\u00e9 \u00e0 la main"
    }

    # Direction : du vecteur moyen de la foret vers celui des surfaces non forestieres.
    m_foret <- .moyenne(ua, etude)
    m_hors <- .moyenne(ua, !en_foret)
    axe <- if (!is.null(m_hors$v) && m_hors$n >= 200 && !is.null(forest)) m_hors$v - m_foret$v else NULL
    detecte <- valide & d >= seuil
    etiq <- .taches(detecte, nr, nc, px_min, grille)
    n <- max(c(0L, etiq), na.rm = TRUE)
    if (is.null(axe)) {
      cli::cli_alert_info("{a} -> {b}: too few non-forest pixels to find the non-forest direction: patches outside fires are {.val Autre changement}. Widen the area to include crops or meadows.")
    }
    cli::cli_alert_info("{a} -> {b}: median forest distance {round(med, 4)}, robust deviation {round(mad, 4)}, threshold {round(seuil, 4)} ({origine}); {n} patch{?es} of at least {min_area} ha, {round(sum(etiq > 0) * ha, 1)} ha")

    r_d <- terra::setValues(grille, d)
    names(r_d) <- sprintf("distance_%d_%d", a, b)
    nom_tif <- sprintf("changement_%d_%d_l93.tif", a, b)
    if (!is.null(dir)) {
      terra::metags(r_d) <- c(ATTRIBUTION = aef_info()$attribution,
                              CONTENU = sprintf("distance cosinus des embeddings AlphaEarth %d et %d", a, b),
                              SEUIL = sprintf("%.5f", seuil), DATE_CALCUL = date_calcul)
      terra::writeRaster(r_d, file.path(dir, nom_tif), datatype = "FLT4S", NAflag = -1,
                         gdal = c("COMPRESS=DEFLATE", "TILED=YES"), overwrite = TRUE)
      writeLines(.qml_score(max(2 * seuil, 0.05)), .qml(file.path(dir, nom_tif)))
    }

    # Second repere : le deplacement moyen des pixels du feu de reference.
    sign_feu <- NULL
    if (!is.null(cal) && cal$separe) {
      sel <- valide & du_b & d >= seuil
      mb <- .moyenne(ub, sel)
      ma <- .moyenne(ua, sel)
      if (mb$n >= 30) sign_feu <- mb$v - ma$v
    }

    # Persistance : la tache reste-t-elle changee l'annee d'apres ?
    z_suite <- NULL
    d2 <- NULL
    if (i + 2L <= length(years)) {
      d2 <- .distance(ua, U[[as.character(years[i + 2L])]])
      v2 <- etude & !is.na(d2)
      if (any(v2)) {
        m2 <- stats::median(d2[v2])
        s2 <- max(stats::median(abs(d2[v2] - m2)) * 1.4826, 1e-6)
        z_suite <- (d2 - m2) / s2
      }
    }

    poly <- NULL
    if (n > 0) {
      dedans <- etiq > 0
      id <- factor(etiq[dedans], levels = seq_len(n))
      compte <- as.vector(table(id))
      s_d <- as.vector(tapply(d[dedans], id, sum))
      ecarts <- rowsum(ub[dedans, , drop = FALSE] - ua[dedans, , drop = FALSE], id, reorder = TRUE)
      r_e <- terra::setValues(grille, ifelse(etiq > 0, etiq, NA))
      pv <- terra::as.polygons(r_e, dissolve = TRUE)
      poly <- sf::st_as_sf(pv)
      names(poly)[1] <- "tache"
      poly <- poly[order(poly$tache), ]
      rec <- lapply(poly$tache, function(k) {
        m <- dedans & etiq == k
        f <- ras_feux[m]
        part_feu <- mean(f > 0)
        kf <- if (any(f > 0)) as.integer(names(which.max(table(f[f > 0])))) else NA_integer_
        part_coupe <- if (is.null(ras_coupes)) NA_real_ else mean(ras_coupes[m])
        vers <- .cosinus(ecarts[k, ], axe)
        comme_feu <- .cosinus(ecarts[k, ], sign_feu)
        t <- if (part_feu >= 0.5) 1L else if (!is.null(ras_coupes) && part_coupe >= 0.5) 2L else
          if (!is.null(axe) && !is.na(vers) && vers >= axis_threshold) 3L else 4L
        dm <- s_d[k] / compte[k]
        out <- data.frame(
          annee_avant = a, annee_apres = b, nature = .NATURES[t],
          surface_ha = round(compte[k] * ha, 2), distance_moyenne = round(dm, 4),
          ecart_z = round((dm - med) / mad, 1), vers_non_foret = round(vers, 2),
          ressemblance_feu = round(comme_feu, 2), part_dans_feu_pct = round(100 * part_feu),
          part_dans_coupe_ref_pct = round(100 * part_coupe),
          persistant = if (is.null(z_suite)) NA else mean(z_suite[m], na.rm = TRUE) >= z,
          id_feu = NA_character_, date_feu = NA_character_, commune_feu = NA_character_,
          source_feu = NA_character_, stringsAsFactors = FALSE
        )
        if (!is.na(kf) && part_feu >= 0.5) {
          fr <- feux_p[kf, ]
          out$id_feu <- as.character(fr$id_feu)
          out$date_feu <- substr(as.character(fr$debut), 1, 16)
          out$commune_feu <- as.character(fr$commune)
          out$source_feu <- as.character(fr$source)
        }
        out
      })
      poly <- sf::st_sf(do.call(rbind, rec), geometry = sf::st_geometry(poly))
      poly <- poly[order(-poly$surface_ha), ]
      poly <- cbind(numero = sprintf("%d-%03d", b, seq_len(nrow(poly))), poly)
      poly$bdiff_commune <- NA_character_
      if (!is.null(bdiff_p) && nrow(bdiff_p)) poly <- .rattacher_bdiff(poly, bdiff_p, min_area)
      rownames(poly) <- NULL
      if (!is.null(dir)) {
        f_gpkg <- file.path(dir, sprintf("perturbations_%d_%d.gpkg", a, b))
        sf::st_write(poly, f_gpkg, layer = "perturbations", delete_dsn = TRUE, quiet = TRUE)
        classes <- stats::setNames(.NATURES[order(.RANG_NATURE)], sort(.RANG_NATURE))
        writeLines(.qml_vecteur(classes, "nature"), .qml(f_gpkg), useBytes = TRUE)
      }
    }

    # Bilan sur chaque feu de reference de la paire.
    bilan_feux <- list()
    if (!is.null(feux_p) && nrow(feux_p)) {
      for (k in seq_len(nrow(feux_p))) {
        m_tout <- ras_feux == k & dans_zone & !is.na(d)
        m <- m_tout & etude
        if (!any(m_tout)) next
        if (sum(m) < 0.5 * sum(m_tout)) {
          cli::cli_alert_info("Fire {feux_p$commune[k] %||% feux_p$id_feu[k]}: only {round(100 * sum(m) / sum(m_tout))} % of the perimeter lies in the forest mask.")
        }
        if (!any(m)) next
        q <- stats::quantile(d[m], c(0.25, 0.5, 0.75), names = FALSE)
        bf <- list(
          contour_dans_zone_ha = round(sum(m_tout) * ha, 2),
          quartiles_dans_contour = round(q, 4),
          part_au_dessus_du_seuil = round(mean(d[m] >= seuil), 3)
        )
        if (!is.null(d2) && any(!is.na(d2[m]))) {
          bf$annee_suivante <- years[i + 2L]
          bf$distance_mediane_annee_suivante <- round(stats::median(d2[m], na.rm = TRUE), 4)
          bf$part_changee_annee_suivante <- round(mean(z_suite[m] >= z, na.rm = TRUE), 3)
        }
        fr <- feux_p[k, ]
        bilan_feux[[length(bilan_feux) + 1L]] <- c(bf, list(
          id_feu = .na_null(fr$id_feu), debut = .na_null(substr(fr$debut, 1, 16)),
          commune = .na_null(fr$commune), annee = .na_null(fr$annee), source = as.character(fr$source),
          surface_source_ha = .na_null(fr$surface_source_ha),
          foret_dans_contour_ha = round(sum(m) * ha, 2),
          detecte_dans_contour_ha = round(sum(m & etiq > 0) * ha, 2),
          distance_mediane_dans_contour = round(stats::median(d[m]), 4)
        ))
      }
    }
    bilan_bdiff <- list()
    if (!is.null(bdiff_p) && nrow(bdiff_p)) {
      for (j in order(bdiff_p$date)) {
        x <- bdiff_p[j, ]
        fiche <- paste0(x$annee, "-", x$numero)
        lies <- if (!is.null(poly)) poly$numero[which(poly$id_feu == fiche)] else character()
        eff <- if (!is.null(poly)) {
          poly$numero[which(poly$nature == .NATURES[1] &
                              lengths(sf::st_intersects(poly, x)) > 0 &
                              substr(poly$date_feu, 1, 4) == as.character(x$annee))]
        } else character()
        bilan_bdiff[[length(bilan_bdiff) + 1L]] <- list(
          fiche = fiche, date = x$date, commune = x$commune,
          surface_ha = .na_null(x$surface_ha), surface_foret_ha = .na_null(x$surface_foret_ha),
          taches_rattachees = I(lies), taches_feu_avec_contour = I(eff))
      }
    }
    par_type <- list()
    if (!is.null(poly)) {
      for (t in .NATURES) if (any(poly$nature == t)) {
        par_type[[t]] <- list(nombre = sum(poly$nature == t),
                              surface_ha = round(sum(poly$surface_ha[poly$nature == t]), 2))
      }
    }
    hors <- if (any(ras_feux > 0)) valide & !loin else valide
    cent <- if (any(hors)) round(stats::quantile(d[hors], c(0.5, 0.9, 0.95, 0.99), names = FALSE), 4) else NULL
    s <- list(
      avant = a, apres = b, distance_mediane_foret = round(med, 5), ecart_robuste = round(mad, 5),
      centiles_hors_feux_50_90_95_99 = cent, seuil = round(seuil, 5), origine_seuil = origine,
      seuil_z_equivalent = round(seuil_z, 5), reglage_sur_feu = cal, taches = n,
      surface_detectee_ha = round(sum(etiq > 0) * ha, 2), par_type = par_type,
      feux = bilan_feux, bdiff = bilan_bdiff, axe_non_foret = !is.null(axe),
      signature_feu = !is.null(sign_feu), raster = nom_tif,
      polygones = if (n > 0) sprintf("perturbations_%d_%d.gpkg", a, b) else NULL
    )
    resume$paires[[length(resume$paires) + 1L]] <- s
    paires[[sprintf("%d_%d", a, b)]] <- list(distance = r_d, patches = poly, summary = s)
  }

  if (!is.null(dir)) {
    if (!is.null(feux) && nrow(feux)) {
      sf::st_write(feux, file.path(dir, "feux_reference.gpkg"), layer = "feux",
                   delete_dsn = TRUE, quiet = TRUE)
    }
    writeLines(jsonlite::toJSON(resume, auto_unbox = TRUE, pretty = TRUE, null = "null",
                                na = "null", digits = NA),
               file.path(dir, "perturbations.json"), useBytes = TRUE)
    cli::cli_alert_success("Written in {.path {dir}}: changement_*_l93.tif, perturbations_*.gpkg, perturbations.json")
  }
  list(pairs = paires, fires = feux, summary = resume)
}

# --------------------------------------------------------------- internes ---

.na_null <- function(x) if (length(x) == 0 || is.na(x)) NULL else x

# Vecteurs unitaires (la quantification laisse la norme a quelques milliemes de 1).
.unitaires <- function(r) {
  m <- terra::values(r)
  n <- sqrt(rowSums(m^2))
  m / pmax(n, 1e-6)
}

.distance <- function(a, b) pmin(pmax(1 - rowSums(a * b), 0), 2)

.moyenne <- function(u, masque) {
  m <- u[masque & stats::complete.cases(u), , drop = FALSE]
  if (!nrow(m)) return(list(v = NULL, n = 0L))
  list(v = colMeans(m), n = nrow(m))
}

.cosinus <- function(u, v) {
  if (is.null(u) || is.null(v)) return(NA_real_)
  nu <- sqrt(sum(u^2))
  nv <- sqrt(sum(v^2))
  if (nu > 0 && nv > 0) sum(u * v) / (nu * nv) else NA_real_
}

# Dilatation par une croix repetee k fois : losange de rayon k.
.dilater <- function(x, nr, nc, k) {
  if (!any(x)) return(x)
  w <- outer(-k:k, -k:k, function(i, j) abs(i) + abs(j) <= k) * 1
  r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = nc, ymin = 0, ymax = nr)
  f <- terra::focal(terra::setValues(r, as.numeric(x)), w, fun = "max", na.rm = TRUE,
                    fillvalue = 0)
  v <- terra::values(f, mat = FALSE)
  !is.na(v) & v > 0
}

# Taches connexes (8 voisins) d'au moins px_min pixels, numerotees 1..n.
.taches <- function(detecte, nr, nc, px_min, grille) {
  out <- integer(length(detecte))
  if (!any(detecte)) return(out)
  p <- terra::patches(terra::setValues(grille, ifelse(detecte, 1, NA)), directions = 8)
  v <- terra::values(p, mat = FALSE)
  tailles <- table(v)
  garde <- as.integer(names(tailles)[tailles >= px_min])
  v[!v %in% garde] <- NA
  out[!is.na(v)] <- match(v[!is.na(v)], sort(garde))
  out
}

# Seuil qui separe le mieux les pixels d'un feu de reference des autres pixels
# de foret (maximum de : part du feu detectee - part du reste detectee a tort).
.seuil_sur_reference <- function(d, positifs, negatifs) {
  p <- d[positifs & !is.na(d)]
  n <- d[negatifs & !is.na(d)]
  if (length(p) < 30 || length(n) < 30) return(NULL)
  cand <- sort(unique(stats::quantile(c(p, n), seq(0.01, 0.99, length.out = 197), names = FALSE)))
  vp <- vapply(cand, function(s) mean(p >= s), 0)
  fp <- vapply(cand, function(s) mean(n >= s), 0)
  k <- which.max(vp - fp)
  list(seuil = cand[k], part_feu_detectee = vp[k], part_reste_detectee = fp[k],
       separe = (vp[k] - fp[k]) >= 0.3)
}

# Couches de contours (feux ou coupes) en Lambert-93, limitees a l'emprise.
.references <- function(x, emprise, source_defaut) {
  if (is.null(x)) return(NULL)
  if (inherits(x, c("sf", "sfc")) || is.character(x)) x <- list(x)
  morceaux <- list()
  for (g in x) {
    nom <- if (is.character(g)) basename(g) else NULL
    if (is.character(g)) {
      if (!file.exists(g)) next
      g <- sf::st_read(g, quiet = TRUE)
    }
    g <- sf::st_as_sf(g)
    if (!nrow(g)) next
    if (is.na(sf::st_crs(g))) sf::st_crs(g) <- 2154
    g <- sf::st_transform(g, 2154)
    g <- g[!sf::st_is_empty(g), ]
    g <- g[lengths(sf::st_intersects(g, emprise)) > 0, ]
    if (!nrow(g)) next
    sf::st_geometry(g) <- sf::st_make_valid(sf::st_geometry(g))
    bas <- stats::setNames(names(g), tolower(names(g)))
    cd <- intersect(c("debut", "firedate", "date", "date_feu", "date_coupe"), names(bas))[1]
    if (!"annee" %in% names(bas)) g$annee <- if (is.na(cd)) NA_integer_ else .annee_de(as.character(g[[bas[[cd]]]]))
    else names(g)[names(g) == bas[["annee"]]] <- "annee"
    if (!"debut" %in% names(g)) g$debut <- if (is.na(cd)) NA_character_ else as.character(g[[bas[[cd]]]])
    for (v in c("id_feu", "commune")) if (!v %in% names(g)) g[[v]] <- NA_character_
    if (!"surface_source_ha" %in% names(g)) g$surface_source_ha <- NA_real_
    if (!"source" %in% names(g)) g$source <- source_defaut %||% nom %||% "contours fournis"
    g <- sf::st_sf(id_feu = as.character(g$id_feu), debut = as.character(g$debut),
                   commune = as.character(g$commune),
                   surface_source_ha = as.numeric(g$surface_source_ha),
                   annee = as.integer(g$annee), source = as.character(g$source),
                   geometry = sf::st_geometry(g))
    morceaux[[length(morceaux) + 1L]] <- g
  }
  if (!length(morceaux)) return(NULL)
  do.call(rbind, morceaux)
}

# Un incendie BDIFF n'est localise qu'a la commune : les taches de la commune,
# hors feu et hors coupe connus, lui sont rattachees quand leur surface
# s'accorde avec la surface declaree.
.rattacher_bdiff <- function(poly, bdiff_p, min_area) {
  libre <- !poly$nature %in% .NATURES[1:2]
  for (j in order(-bdiff_p$surface_ha)) {
    x <- bdiff_p[j, ]
    dans <- lengths(sf::st_intersects(poly, x)) > 0
    texte <- sprintf("%s : %g ha (fiche %s-%s)", x$date, x$surface_ha, x$annee, x$numero)
    for (k in which(dans)) {
      poly$bdiff_commune[k] <- paste(stats::na.omit(c(poly$bdiff_commune[k], texte)), collapse = "; ")
    }
    cand <- which(dans & libre)
    if (!length(cand) || is.na(x$surface_ha) || x$surface_ha < min_area) next
    ecart <- function(v) abs(log(max(v, 1e-9) / x$surface_ha))
    ordre <- cand[order(vapply(poly$surface_ha[cand], ecart, 0))]
    choix <- integer()
    if (ecart(poly$surface_ha[ordre[1]]) <= log(3)) {
      choix <- ordre[1]
      total <- poly$surface_ha[ordre[1]]
      ensemble <- sf::st_geometry(poly)[ordre[1]]
      for (k in ordre[-1][order(-poly$surface_ha[ordre[-1]])]) {
        if (as.numeric(sf::st_distance(sf::st_geometry(poly)[k], ensemble)) <= 300 &&
            ecart(total + poly$surface_ha[k]) < ecart(total)) {
          choix <- c(choix, k)
          total <- total + poly$surface_ha[k]
          ensemble <- sf::st_union(ensemble, sf::st_geometry(poly)[k])
        }
      }
    }
    for (k in choix) {
      poly$nature[k] <- .NATURES[5]
      poly$date_feu[k] <- x$date
      poly$commune_feu[k] <- x$commune
      poly$id_feu[k] <- paste0(x$annee, "-", x$numero)
      poly$source_feu[k] <- .BDIFF_SOURCE
      libre[k] <- FALSE
    }
  }
  poly
}

.qml_score <- function(maxi) {
  rampe <- c("#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
  v <- maxi * (0:5) / 5
  c(.QML_TETE, " <pipe>",
    sprintf('  <rasterrenderer type="singlebandpseudocolor" band="1" opacity="1" alphaBand="-1" classificationMin="0" classificationMax="%.4f">', maxi),
    "   <rastershader>",
    sprintf('    <colorrampshader colorRampType="INTERPOLATED" classificationMode="1" clip="0" minimumValue="0" maximumValue="%.4f">', maxi),
    sprintf('     <item value="%.4f" color="%s" alpha="255" label="%.3f"/>', v, rampe, v),
    "    </colorrampshader>", "   </rastershader>", "  </rasterrenderer>", " </pipe>", "</qgis>")
}
