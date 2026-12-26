# Rapport PDF des perturbations (coupes rases et feux) : portage de cmd_rapport
# de perturbations_alphaearth.py.

.ORANGE <- "#f47230"
# Milieux de la BD Foret V2 : nom, couleur de base, part de blanc de la teinte.
.MILIEUX <- data.frame(
  nom = c("For\u00eat ferm\u00e9e", "For\u00eat ouverte", "Lande", "Formation herbac\u00e9e",
          "Coupes et sans couvert arbor\u00e9", "Peupleraie", "Autre poste"),
  r = c(0, 0, 242, 138, 138, 0, 94), g = c(138, 184, 166, 122, 74, 105, 94), b = c(23, 148, 0, 0, 22, 90, 94),
  blanc = c(0.45, 0.55, 0.45, 0.55, 0.40, 0.45, 0.55), stringsAsFactors = FALSE)

.teinte_milieu <- function(m) {
  x <- .MILIEUX[m + 1, ]
  grDevices::rgb((x$r / 255) * (1 - x$blanc) + x$blanc, (x$g / 255) * (1 - x$blanc) + x$blanc,
                 (x$b / 255) * (1 - x$blanc) + x$blanc)
}

# Rang dans .MILIEUX d'un polygone de la BD Foret (libelle a 11 postes ou code).
.milieu_bdforet <- function(tfv, code) {
  t <- tolower(ifelse(is.na(tfv), "", tfv))
  c <- toupper(ifelse(is.na(code), "", code))
  ifelse(grepl("sans couvert", t) | grepl("^(FF0|FO0)", c), 4L,
  ifelse(grepl("ferm", t) | startsWith(c, "FF"), 0L,
  ifelse(grepl("ouverte", t) | startsWith(c, "FO"), 1L,
  ifelse(grepl("lande", t) | startsWith(c, "LA4"), 2L,
  ifelse(grepl("herbac", t) | startsWith(c, "LA6"), 3L,
  ifelse(grepl("peupl", t) | startsWith(c, "FP"), 5L, 6L))))))
}

.couleur_nature <- function(k) .couleur(.RANG_NATURE[match(k, .NATURES)])

#' PDF report of forest disturbances
#'
#' Summary per pair of years, reference fires, BDIFF fires, forest state
#' (BD Foret V2 settings and detected patches next to the IGN orthophoto),
#' change score maps and one sheet per patch (fires first, then the largest).
#'
#' @param dir Directory written by [aef_disturbances()].
#' @param file Output PDF.
#' @param aoi The analysed area.
#' @param forest Optional BD Foret V2 polygons (as given to
#'   [aef_disturbances()]) for the forest state page.
#' @param zone_name Name shown in the title.
#' @param ign Ask the IGN services for photos and dates.
#' @param max_sheets Largest number of patch sheets.
#' @param cache_dir,refresh Cache of the IGN answers.
#' @return `file`, invisibly.
#' @export
aef_disturbance_report <- function(dir, file, aoi, forest = NULL, zone_name = "zone", ign = TRUE,
                                   max_sheets = 30, cache_dir = file.path(dir, "cache_ign"),
                                   refresh = FALSE) {
  res <- jsonlite::fromJSON(file.path(dir, "perturbations.json"), simplifyVector = FALSE)
  zone <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  gz <- sf::st_union(sf::st_geometry(zone))
  f_feux <- file.path(dir, "feux_reference.gpkg")
  feux <- if (file.exists(f_feux)) sf::st_read(f_feux, quiet = TRUE) else NULL
  if (!is.null(feux)) feux <- sf::st_transform(feux, 2154)
  annees <- unlist(res$annees)
  paires <- res$paires
  tmp <- tempfile("perturbations_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  jour <- function(iso) {
    m <- regmatches(iso, regexec("(\\d{4})-(\\d{2})-(\\d{2})", iso))[[1]]
    if (length(m)) sprintf("%s/%s/%s", m[4], m[3], m[2]) else as.character(iso)
  }
  num <- function(v, d) if (is.null(v)) "-" else .fr(v, d)
  feux_de <- function(ans) if (is.null(feux) || !nrow(feux)) NULL else feux[is.na(feux$annee) | feux$annee %in% ans, ]
  tracer_feux <- function(ans, lw = 1.1) {
    s <- feux_de(ans)
    if (!is.null(s) && nrow(s)) {
      plot(sf::st_boundary(sf::st_geometry(s)), col = "white", lwd = lw + 1.2, add = TRUE)
      plot(sf::st_boundary(sf::st_geometry(s)), col = .ORANGE, lwd = lw, lty = "42", add = TRUE)
    }
  }
  rampe <- grDevices::colorRampPalette(.BLEUS)(256)

  # ---- Vue d'ensemble ----------------------------------------------------------
  H <- sprintf("#titre[Perturbations en for\u00eat - %s, %s \u00e0 %s][Coupes rases et feux rep\u00e9r\u00e9s par le d\u00e9placement des embeddings AlphaEarth d'une ann\u00e9e \u00e0 la suivante.]\n",
               .ty(zone_name), annees[1], annees[length(annees)])
  params <- list(
    c("Zone", sprintf("%s \u00b7 %s ha %s", zone_name, .fr(res$surface_foret_ha, 1),
                      if (isTRUE(res$masque_foret)) "de for\u00eat analys\u00e9s (masque BD For\u00eat V2)" else "analys\u00e9s, sans masque for\u00eat")),
    c("Ann\u00e9es compar\u00e9es", if (length(paires)) paste(vapply(paires, function(p) paste(p$avant, "\u2192", p$apres), ""), collapse = " ; ") else "aucune"),
    c("Score", "distance cosinus entre les vecteurs AlphaEarth de deux ann\u00e9es (0 = inchang\u00e9)"),
    c("Surface minimale", paste(.fr(res$surface_min_ha, 2), "ha")),
    c("Feux de r\u00e9f\u00e9rence", if (!is.null(feux) && nrow(feux)) sprintf("%d contour(s) : %s", nrow(feux), paste(sort(unique(as.character(feux$source))), collapse = ", ")) else "aucun contour sur la zone"),
    c("Calcul du", jour(res$date_calcul)))
  H <- c(H, "#block(width: 74%)[", .ty_cles_table(params, 0.24), "]", .ty_h1("Bilan par paire d'ann\u00e9es"))
  lig <- do.call(rbind, lapply(paires, function(p) {
    t <- p$par_type
    x <- c(paste(p$avant, "\u2192", p$apres), .fr(p$distance_mediane_foret, 3), .fr(p$seuil, 3),
           as.character(p$taches), .fr(p$surface_detectee_ha, 1),
                         vapply(.NATURES, function(k) if (!is.null(t[[k]])) .fr(t[[k]]$surface_ha, 1) else "-", ""))
    as.data.frame(as.list(stats::setNames(x, paste0("v", seq_along(x)))), stringsAsFactors = FALSE)
  }))
  if (!is.null(lig)) {
    H <- c(H, .ty_table(lig, c("Ann\u00e9es", "Distance m\u00e9diane en for\u00eat", "Seuil", "Taches", "Surface (ha)", paste(.NATURES, "(ha)")),
                        largeurs = c(0.10, 0.12, 0.07, 0.07, 0.09, rep(0.55 / length(.NATURES), length(.NATURES)))))
  }
  lf <- list()
  for (p in paires) for (f in p$feux) {
    part <- if (!is.null(f$foret_dans_contour_ha) && f$foret_dans_contour_ha > 0) 100 * f$detecte_dans_contour_ha / f$foret_dans_contour_ha else NA
    lf[[length(lf) + 1]] <- data.frame(
      f$commune %||% f$id_feu %||% "-", if (!is.null(f$debut)) jour(f$debut) else "-", num(f$surface_source_ha, 0),
      paste(p$avant, "\u2192", p$apres), num(f$foret_dans_contour_ha, 1), num(f$detecte_dans_contour_ha, 1),
      paste0(.fr(part, 0), "\u00a0%"), num(f$distance_mediane_dans_contour, 3),
      if (!is.null(f$annee_suivante)) sprintf("%s (%s\u00a0%%)", .fr(f$distance_mediane_annee_suivante, 3), .fr(100 * f$part_changee_annee_suivante, 0)) else "-")
  }
  if (length(lf)) {
    H <- c(H, .ty_h1("Feux de r\u00e9f\u00e9rence"),
           .ty_table(.lier(lapply(lf, stats::setNames, paste0("v", 1:9))),
                     c("Feu", "D\u00e9but", "Surface du contour (ha)", "Ann\u00e9es", "Analys\u00e9 dans le contour (ha)", "D\u00e9tect\u00e9 (ha)", "Part", "Distance m\u00e9diane", "Avec l'ann\u00e9e d'apr\u00e8s"),
                     gauche = c(1, 2, 4), largeurs = c(0.16, 0.09, 0.11, 0.10, 0.13, 0.09, 0.07, 0.10, 0.15)),
           .ty_note("\u00ab Avec l'ann\u00e9e d'apr\u00e8s \u00bb : distance m\u00e9diane dans le contour entre l'ann\u00e9e d'avant le feu et l'ann\u00e9e qui le suit, et part des pixels encore chang\u00e9s. C'est la mesure de ce qui reste du feu une fois l'ann\u00e9e enti\u00e8re pass\u00e9e."))
  }
  lb <- list()
  for (p in paires) for (x in p$bdiff) {
    rat <- unlist(x$taches_rattachees)
    avec <- unlist(x$taches_feu_avec_contour)
    lb[[length(lb) + 1]] <- data.frame(
      x$fiche, paste(jour(x$date), substr(x$date, 12, 16)), x$commune %||% "-", num(x$surface_ha, 1),
      num(x$surface_foret_ha, 1), paste(p$avant, "\u2192", p$apres),
      if (length(rat)) paste(rat, collapse = ", ") else if (length(avec)) paste("contour :", paste(avec, collapse = ", ")) else "aucune")
  }
  if (length(lb)) {
    H <- c(H, .ty_h1("Incendies d\u00e9clar\u00e9s dans la BDIFF"),
           .ty_table(.lier(lapply(lb, stats::setNames, paste0("v", 1:7))),
                     c("Fiche", "Alerte", "Commune", "Surface d\u00e9clar\u00e9e (ha)", "dont for\u00eat (ha)", "Ann\u00e9es", "Taches rattach\u00e9es"),
                     gauche = c(1, 2, 3, 6, 7), largeurs = c(0.10, 0.14, 0.20, 0.13, 0.11, 0.11, 0.21)),
           .ty_note("La BDIFF ne localise un incendie qu'\u00e0 la commune. Une tache lui est rattach\u00e9e quand elle est dans la commune, hors contour de feu et hors coupe connus, et que sa surface, avec celle de ses voisines \u00e0 moins de 300 m, s'accorde avec la surface d\u00e9clar\u00e9e (du tiers au triple). C'est un indice, pas une localisation : une coupe de m\u00eame taille dans la m\u00eame commune serait rattach\u00e9e de la m\u00eame fa\u00e7on. L'ann\u00e9e en cours de saisie n'est pas diffus\u00e9e par la BDIFF."))
  }
  notes <- "Un contour de feu est une surface parcourue : il contient des \u00eelots non br\u00fbl\u00e9s, et la part d\u00e9tect\u00e9e n'atteint pas 100 %. Un feu d'\u00e9t\u00e9 ne p\u00e8se que sur une partie de l'ann\u00e9e : il ressort souvent mieux en comparant l'ann\u00e9e d'avant \u00e0 l'ann\u00e9e d'apr\u00e8s."
  for (p in paires) {
    c0 <- p$reglage_sur_feu
    if (is.null(c0)) next
    notes <- c(notes, if (!isTRUE(c0$separe %||% TRUE)) {
      sprintf("%s \u2192 %s : le feu de r\u00e9f\u00e9rence ne se distingue pas du reste de la for\u00eat sur cette paire d'ann\u00e9es ; voir la colonne \u00ab Avec l'ann\u00e9e d'apr\u00e8s \u00bb.", p$avant, p$apres)
    } else {
      sprintf("%s \u2192 %s : le seuil qui s\u00e9pare le mieux le feu de r\u00e9f\u00e9rence du reste de la for\u00eat est %s (%s %% du feu, %s %% du reste) ; seuil appliqu\u00e9 : %s (%s).",
              p$avant, p$apres, .fr(c0$seuil, 3), .fr(100 * c0$part_feu_detectee, 0), .fr(100 * c0$part_reste_detectee, 1), .fr(p$seuil, 3), p$origine_seuil)
    })
  }
  notes <- c(notes, "\u00ab Coupe rase probable \u00bb : tache hors feu connu dont le vecteur s'est d\u00e9plac\u00e9 vers celui des surfaces non foresti\u00e8res voisines. Ce classement n'est pas une preuve : chablis et d\u00e9p\u00e9rissement brutal donnent le m\u00eame signal.")
  H <- c(H, vapply(notes, function(t) .ty_note(.ty(t)), ""))

  # Taches de toutes les paires.
  polys <- lapply(paires, function(p) if (!is.null(p$polygones)) sf::st_read(file.path(dir, p$polygones), quiet = TRUE))
  pert <- do.call(rbind, Filter(Negate(is.null), polys))
  ordre_nat <- c("Autre changement", "Coupe rase probable", "Coupe rase (r\u00e9f\u00e9rence)", "Feu possible (BDIFF)", "Feu")
  natures <- if (is.null(pert)) character() else ordre_nat[ordre_nat %in% pert$nature]
  r0 <- if (length(paires)) terra::rast(file.path(dir, paires[[1]]$raster)) else NULL

  # ---- Etat de la foret ---------------------------------------------------------
  if (!is.null(forest) && !is.null(r0)) {
    bd <- sf::st_transform(if (is.character(forest)) sf::st_read(forest, quiet = TRUE) else forest, 2154)
    bd <- bd[!sf::st_is_empty(bd) & lengths(sf::st_intersects(bd, gz)) > 0, ]
    nm <- tolower(names(bd))
    col_de <- function(n) if (n %in% nm) sf::st_drop_geometry(bd)[[which(nm == n)[1]]] else rep(NA_character_, nrow(bd))
    bd$milieu <- .milieu_bdforet(col_de("tfv_g11"), col_de("code_tfv"))
    presents <- sort(unique(bd$milieu))
    cad <- .cadre_carre(gz, marge = 0.02)
    photo <- if (ign) ign_orthophoto(cad, .COUCHE_ORTHO, 1000, cache_dir, refresh) else NA_character_
    avec_photo <- !is.na(photo)
    f_img <- .figure(tmp, "etat_foret", if (avec_photo) 9.8 else 5.6, if (avec_photo) 5.3 else 5.6, {
      graphics::layout(rbind(if (avec_photo) 1:2 else 1, if (avec_photo) c(3, 3) else 2), heights = c(0.86, 0.14))
      for (j in if (avec_photo) 1:2 else 1) {
        graphics::par(mar = c(0.2, 0.2, 1.3, 0.2))
        plot(NA, xlim = c(cad[1], cad[1] + cad[3]), ylim = c(cad[2], cad[2] + cad[3]), asp = 1, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
        if (j == 1) {
          graphics::rect(cad[1], cad[2], cad[1] + cad[3], cad[2] + cad[3], col = "#f4f4f4", border = NA)
          for (m in presents) plot(sf::st_geometry(bd[bd$milieu == m, ]), col = .teinte_milieu(m), border = "white", lwd = 0.3, add = TRUE)
          graphics::title("Milieux (BD For\u00eat V2) et perturbations d\u00e9tect\u00e9es", adj = 0, cex.main = 0.95, font.main = 1, col.main = .ENCRE)
        } else {
          a <- suppressWarnings(terra::as.array(terra::rast(photo)))[, , 1:3] / 255
          graphics::rasterImage(grDevices::as.raster(a), cad[1], cad[2], cad[1] + cad[3], cad[2] + cad[3])
          graphics::title("Orthophoto IGN, m\u00eames contours", adj = 0, cex.main = 0.95, font.main = 1, col.main = .ENCRE)
        }
        for (k in natures) {
          s <- sf::st_geometry(pert[pert$nature == k, ])
          if (j == 1) {
            plot(s, col = .couleur_nature(k), border = .ENCRE, lwd = 0.5, add = TRUE)
          } else {
            plot(sf::st_boundary(s), col = "white", lwd = 2, add = TRUE)
            plot(sf::st_boundary(s), col = .couleur_nature(k), lwd = 1.1, add = TRUE)
          }
        }
        tracer_feux(annees, 1.2)
        plot(sf::st_boundary(gz), col = .ENCRE, lwd = 0.7, add = TRUE)
        if (j == 1) {
          pas <- c(100, 200, 500, 1000, 2000, 5000)
          pas <- pas[which.min(abs(pas - cad[3] / 5))]
          graphics::segments(cad[1] + 0.03 * cad[3], cad[2] + 0.03 * cad[3], cad[1] + 0.03 * cad[3] + pas, cad[2] + 0.03 * cad[3], lwd = 2, lend = 1, col = .ENCRE)
          graphics::text(cad[1] + 0.03 * cad[3], cad[2] + 0.045 * cad[3], if (pas >= 1000) paste(pas / 1000, "km") else paste(pas, "m"), adj = c(0, 0), cex = 0.8, col = .ENCRE)
        }
      }
      graphics::par(mar = c(0, 0, 0, 0))
      graphics::plot.new()
      lab <- c(.MILIEUX$nom[presents + 1], "Hors BD For\u00eat (cultures, b\u00e2ti...)", rev(natures))
      fil <- c(.teinte_milieu(presents), "#f4f4f4", .couleur_nature(rev(natures)))
      bor <- c(rep(NA, length(presents)), .AXE, rep(.ENCRE, length(natures)))
      lty <- rep(0, length(lab))
      if (!is.null(feux_de(annees)) && nrow(feux_de(annees))) {
        lab <- c(lab, "Contour de feu de r\u00e9f\u00e9rence")
        fil <- c(fil, NA)
        bor <- c(bor, NA)
        lty <- c(lty, 2)
      }
      graphics::legend("center", legend = lab, fill = fil, border = bor, ncol = 4, bty = "n", cex = 0.85,
                       lty = ifelse(lty == 0, NA, lty), col = ifelse(lty == 0, NA, .ORANGE), text.col = .ENCRE,
                       merge = TRUE, x.intersp = 0.6)
    }, res = 190)

    # Surfaces par milieu, au pixel de 10 m.
    gabarit <- terra::rast(r0)
    dedans <- !is.na(terra::values(terra::rasterize(terra::vect(gz), gabarit), mat = FALSE))
    vm <- terra::values(terra::rasterize(terra::vect(bd), gabarit, field = bd$milieu + 1), mat = FALSE)
    vm[is.na(vm)] <- 0
    fe <- feux_de(annees)
    vf <- if (!is.null(fe) && nrow(fe)) !is.na(terra::values(terra::rasterize(terra::vect(fe), gabarit), mat = FALSE)) else rep(FALSE, length(dedans))
    vn <- rep(0L, length(dedans))
    for (i in seq_along(natures)) {
      s <- pert[pert$nature == natures[i], ]
      x <- terra::values(terra::rasterize(terra::vect(s), gabarit), mat = FALSE)
      vn[!is.na(x)] <- i
    }
    ha <- function(m) sum(m) * prod(terra::res(gabarit)) / 1e4
    col_nat <- rev(natures)
    lm <- list()
    for (m in c(presents, -1)) {
      sel <- dedans & (vm == m + 1)
      if (!any(sel)) next
      lm[[length(lm) + 1]] <- c(if (m >= 0) .MILIEUX$nom[m + 1] else "Hors BD For\u00eat", .fr(ha(sel), 1), .fr(ha(sel & vf), 1),
                                vapply(col_nat, function(k) .fr(ha(sel & vn == match(k, natures)), 1), ""))
    }
    lm[[length(lm) + 1]] <- c("Zone enti\u00e8re", .fr(ha(dedans), 1), .fr(ha(dedans & vf), 1),
                              vapply(col_nat, function(k) .fr(ha(dedans & vn == match(k, natures)), 1), ""))
    tm <- as.data.frame(do.call(rbind, lm), stringsAsFactors = FALSE)
    exclus <- trimws(strsplit(as.character(res$codes_exclus %||% ""), ",")[[1]])
    exclus <- exclus[nzchar(exclus) & toupper(exclus) != "AUCUN"]
    H <- c(H, .ty_saut(), .ty_h1(sprintf("\u00c9tat de la for\u00eat et perturbations, %s \u00e0 %s", annees[1], annees[length(annees)])),
           .ty_image(f_img), .ty_saut(), .ty_h1("Surfaces par milieu"),
           .ty_table(tm, c("Milieu (BD For\u00eat V2)", "Surface (ha)", "dont dans un contour de feu (ha)", paste0("dont ", tolower(col_nat), " (ha)")),
                     largeurs = c(0.24, rep(0.76 / (2 + length(col_nat)), 2 + length(col_nat))), total = TRUE),
           .ty_note(.ty(paste0("Les milieux viennent de la BD For\u00eat V2 de l'IGN, qui date de la photo-interpr\u00e9tation et non des ann\u00e9es \u00e9tudi\u00e9es : for\u00eat ouverte, lande et formation herbac\u00e9e y sont les zones ouvertes d\u00e9j\u00e0 connues. Les taches sont celles de toutes les paires d'ann\u00e9es, compt\u00e9es une fois ; quand deux natures se recouvrent, le feu l'emporte. Surfaces compt\u00e9es en pixels de 10 m.",
                               if (length(exclus)) paste0(" Postes exclus de l'analyse : ", paste(exclus, collapse = ", "), ".") else ""))))
  }

  # ---- Cartes du score par paire ------------------------------------------------
  evenements <- list()
  rasters <- list()
  for (ip in seq_along(paires)) {
    p <- paires[[ip]]
    d <- terra::rast(file.path(dir, p$raster))
    rasters[[ip]] <- d
    vmax <- max(2 * p$seuil, 0.05)
    rap <- terra::nrow(d) / terra::ncol(d)
    f_img <- .figure(tmp, sprintf("ensemble_%s_%s", p$avant, p$apres), 9.6, min(5.6, max(3, 9.6 * 0.62 * rap)) * 1.25, {
      graphics::par(mar = c(0.2, 0.2, 0.2, 0.2))
      v <- terra::values(d, mat = FALSE)
      col <- ifelse(is.na(v), "#FFFFFF00", rampe[pmin(pmax(round(255 * v / vmax), 0), 255) + 1])
      .trace_carte(d, col)
      plot(sf::st_boundary(gz), col = .ENCRE, lwd = 0.6, add = TRUE)
      if (!is.null(polys[[ip]]) && nrow(polys[[ip]])) plot(sf::st_boundary(sf::st_geometry(polys[[ip]])), col = .ENCRE, lwd = 0.8, add = TRUE)
      tracer_feux(c(p$avant, p$apres))
    }, res = 170)
    H <- c(H, .ty_saut(), .ty_h1(sprintf("Score de changement %s \u2192 %s", p$avant, p$apres)), .ty_image(f_img, "88%"),
           .ty_note("Du blanc (inchang\u00e9) au bleu fonc\u00e9 (changement fort, au-del\u00e0 de deux fois le seuil). Trait noir : taches retenues. Tirets orange : contours de feux de r\u00e9f\u00e9rence."))
    if (!is.null(polys[[ip]])) for (j in seq_len(nrow(polys[[ip]]))) evenements[[length(evenements) + 1]] <- list(ip = ip, r = polys[[ip]][j, ])
  }

  # ---- Fiches -------------------------------------------------------------------
  if (length(evenements)) {
    feu <- vapply(evenements, function(e) e$r$nature %in% c("Feu", "Feu possible (BDIFF)"), TRUE)
    s <- vapply(evenements, function(e) e$r$surface_ha, 0)
    evenements <- evenements[order(!feu, -s)]
  }
  retenus <- utils::head(evenements, max_sheets)
  graphe <- NULL
  images <- list()
  releve <- NULL
  if (length(retenus) && ign) {
    tous <- do.call(c, lapply(retenus, function(e) sf::st_geometry(e$r)))
    graphe <- ign_shooting_dates(sf::st_sf(geometry = tous), cache_dir = cache_dir, refresh = refresh)
    if (!nrow(graphe)) graphe <- NULL
    injoignable <- NULL
    for (k in seq_along(retenus)) {
      cad <- .cadre_carre(sf::st_geometry(retenus[[k]]$r), marge = 0.25, mini = 300)
      px <- as.integer(min(1000, max(256, round(cad[3] / 0.2))))
      for (nom in c("ortho", "irc")) {
        if (!is.null(injoignable)) {
          images[[paste(k, nom)]] <- injoignable
          next
        }
        x <- ign_orthophoto(cad, if (nom == "ortho") .COUCHE_ORTHO else .COUCHE_IRC, px, cache_dir, refresh)
        images[[paste(k, nom)]] <- x
        if (k == 1 && nom == "ortho" && is.na(x) && grepl("injoignable", attr(x, "reason"))) injoignable <- x
      }
    }
  }
  fiches <- character()
  vide <- sf::st_sfc(crs = 2154)
  for (k in seq_along(retenus)) {
    e <- retenus[[k]]
    p <- paires[[e$ip]]
    r <- e$r
    g <- sf::st_geometry(r)
    cad <- .cadre_carre(g, marge = 0.25, mini = 300)
    d <- rasters[[e$ip]]
    vmax <- max(2 * p$seuil, 0.05)
    ext <- terra::ext(cad[1], cad[1] + cad[3], cad[2], cad[2] + cad[3])
    dd <- terra::crop(terra::extend(d, ext), ext, snap = "out")
    v <- terra::values(dd, mat = FALSE)
    col <- ifelse(is.na(v), "#FFFFFF00", rampe[pmin(pmax(round(255 * v / vmax), 0), 255) + 1])
    ex <- as.vector(terra::ext(dd))
    f1 <- .vignette(file.path(tmp, sprintf("score_%d.png", k)), cad, {
      graphics::rasterImage(grDevices::as.raster(matrix(col, terra::nrow(dd), terra::ncol(dd), byrow = TRUE)), ex[1], ex[3], ex[2], ex[4], interpolate = FALSE)
      tracer_feux(c(p$avant, p$apres), 1.4)
      .habiller(cad, g, vide)
    })
    vols <- .vols_de(g, graphe)
    txt_vol <- if (!is.null(vols)) .texte_vols(vols) else if (!ign) "non demand\u00e9e" else "non disponible"
    ph <- lapply(c("ortho", "irc"), function(nom) {
      src <- if (ign) images[[paste(k, nom)]] else structure(NA_character_, reason = "images IGN non demand\u00e9es")
      list(f = .vignette_photo(file.path(tmp, sprintf("%s_%d.png", nom, k)), cad, g, vide, src, attr(src, "reason")),
           leg = if (!is.na(src)) paste("Prise de vue :", if (!is.null(vols)) .texte_vols(vols, court = TRUE) else txt_vol) else "Photo non obtenue.")
    })
    position <- ""
    if (!is.null(vols)) {
      dv <- vols$date[1]
      df <- if (!is.na(r$date_feu %||% NA)) as.Date(substr(r$date_feu, 1, 10), optional = TRUE) else NA
      if (!is.na(df)) {
        apres <- sum(vols$part[vols$date > df]) / sum(vols$part)
        position <- if (apres >= 0.95) {
          ans <- as.numeric(dv - df) / 365.25
          if (ans < 1) "La photo a\u00e9rienne est post\u00e9rieure au feu : elle montre la surface br\u00fbl\u00e9e."
          else sprintf("La photo a\u00e9rienne est post\u00e9rieure au feu de %.0f an(s) : elle montre l'\u00e9tat d'apr\u00e8s, repousse comprise.", ans)
        } else if (apres <= 0.05) {
          "La photo a\u00e9rienne est ant\u00e9rieure au feu : elle montre le peuplement d'avant."
        } else {
          sprintf("La photo a\u00e9rienne est post\u00e9rieure au feu sur %d %% de la tache et ant\u00e9rieure sur le reste.", round(100 * apres))
        }
      } else {
        an <- as.integer(format(dv, "%Y"))
        position <- if (an < p$apres) {
          sprintf("La photo a\u00e9rienne (%d) est ant\u00e9rieure \u00e0 l'ann\u00e9e %s : elle montre l'\u00e9tat d'avant le changement.", an, p$apres)
        } else if (an > p$apres) {
          sprintf("La photo a\u00e9rienne (%d) est post\u00e9rieure : elle doit montrer le changement.", an)
        } else {
          sprintf("La photo a\u00e9rienne est de %d, l'ann\u00e9e du changement : selon la date du vol, elle montre l'\u00e9tat d'avant ou d'apr\u00e8s.", an)
        }
      }
    }
    val <- function(x, d = 2) if (is.null(x) || is.na(x)) "-" else .fr(x, d)
    mes <- data.frame(
      m = c("Nature", "Surface", "Distance moyenne", "\u00c9cart \u00e0 la for\u00eat stable", "D\u00e9placement vers le non-for\u00eat",
            "Ressemblance au feu de r\u00e9f\u00e9rence", "Part dans un contour de feu"),
      v = c(r$nature, paste(.fr(r$surface_ha, 2), "ha"), sprintf("%s (seuil %s)", .fr(r$distance_moyenne, 3), .fr(p$seuil, 3)),
            paste(val(r$ecart_z, 1), "\u00e9carts robustes"), paste(val(r$vers_non_foret), "(de -1 \u00e0 1)"),
            paste(val(r$ressemblance_feu), "(de -1 \u00e0 1)"), paste0(val(r$part_dans_feu_pct, 0), "\u00a0%")))
    if (!is.null(r$persistant) && !is.na(r$persistant)) mes <- rbind(mes, data.frame(m = "Encore chang\u00e9 l'ann\u00e9e suivante", v = if (r$persistant) "oui" else "non"))
    dates <- list(c("Ann\u00e9es compar\u00e9es", sprintf("%s \u2192 %s (synth\u00e8ses annuelles AlphaEarth)", p$avant, p$apres)))
    if (!is.null(r$bdiff_commune) && !is.na(r$bdiff_commune)) dates <- c(dates, list(c("BDIFF, dans la commune", r$bdiff_commune)))
    if (!is.null(r$date_feu) && !is.na(r$date_feu)) dates <- c(dates, list(c("Feu de r\u00e9f\u00e9rence", sprintf("%s \u00b7 %s \u00b7 %s", jour(r$date_feu), r$commune_feu %||% "", r$source_feu %||% ""))))
    dates <- c(dates, list(c("Prise de vue a\u00e9rienne IGN", txt_vol), c("Calcul du", jour(res$date_calcul))))
    pt <- sf::st_coordinates(sf::st_point_on_surface(g))
    fiches[k] <- .ty_fiche(
      titre = paste(r$nature, r$numero),
      sous = sprintf("%s ha \u00b7 %s \u2192 %s \u00b7 Lambert-93 : %.0f, %.0f", .fr(r$surface_ha, 2), p$avant, p$apres, pt[1], pt[2]),
      repere = sprintf("%s \u00b7 %d/%d", zone_name, k, length(retenus)),
      cartes = list(list("Score de changement AlphaEarth", f1, "Du blanc (inchang\u00e9) au bleu fonc\u00e9 (changement fort). Tirets orange : contour de feu de r\u00e9f\u00e9rence."),
                    list("Orthophoto IGN, couleurs naturelles", ph[[1]]$f, ph[[1]]$leg),
                    list("Orthophoto IGN, infrarouge couleur", ph[[2]]$f, ph[[2]]$leg)),
      titre_tab = "Mesures",
      tableau = paste0(.ty_table(mes, c("Mesure", "Valeur"), gauche = 1:2, largeurs = c(1, 1)),
                       .ty_note("D\u00e9placement vers le non-for\u00eat : proche de 1 quand le vecteur du pixel s'est rapproch\u00e9 de celui des surfaces non foresti\u00e8res de la zone.")),
      dates = dates,
      note_dates = paste0(if (nzchar(position)) paste0(position, " ") else "",
                          "Infrarouge couleur : v\u00e9g\u00e9tation active en rouge, sols nus, coupes et surfaces br\u00fbl\u00e9es en gris-bleu \u00e0 noir."))
  }
  if (length(evenements) > length(retenus)) {
    H <- c(H, .ty_note(sprintf("%d taches au total ; les %d premi\u00e8res (feux, puis les plus grandes) ont une fiche. Les autres sont dans les fichiers de polygones.",
                               length(evenements), length(retenus))))
  }
  pied <- c(paste0("Orthophotographies : IGN, BD ORTHO (licence ouverte Etalab 2.0). Contours de feux : ", .EFFIS_SOURCE, ". Score : embeddings AlphaEarth."),
            aef_info()$attribution)
  .ecrire_fiches(c(H, if (length(fiches)) paste0(.ty_saut(), fiches)), tmp, file,
                 sprintf("Perturbations en for\u00eat - %s", zone_name), pied)
  invisible(file)
}
