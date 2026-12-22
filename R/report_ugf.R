# Fiches par unite de gestion (UGF) : portage de rapport_ugf.py.

.COLONNES_UGF <- c("ug_id", "ugf_id", "id_ugf", "ugf", "ug")
.COLONNES_NOM <- c("libelle", "label", "nom", "name", "id", "idu")

#' One sheet per management unit (UGF)
#'
#' A landscape page per unit: the non-smoothed species map, the IGN
#' orthophoto in natural colours and in colour infrared over the same square
#' frame, the species table and the dates (aerial shooting, satellite year,
#' prediction). An overview page comes first. The summary per unit is also
#' written to `ugf_essences_<year>.gpkg` (with its QGIS style) in `products`.
#'
#' @param products Directory written by [aef_species_products()].
#' @param file Output PDF.
#' @param units Management units: an sf layer or a file. With a file and no
#'   `column`, a `tenements.gpkg` next to it is tried first.
#' @param column Column that groups features into units (default: the first
#'   of `ug_id`, `ugf_id`, `id_ugf`, `ugf`, `ug`). Without one, each feature
#'   gets a sheet.
#' @param ugs_json Labels of a nemeton project (`ugs.json`); found next to
#'   the units file when `NULL`.
#' @param ign Ask the IGN services for photos and dates.
#' @param ortho_layer,irc_layer WMS layers.
#' @param max_px,min_pixel Largest side of the photos (pixels) and finest
#'   pixel asked (metres).
#' @param cache_dir Cache of photos and dates.
#' @param refresh Ask the IGN again.
#' @param separate Also write one PDF per unit, in a folder named after
#'   `file`.
#' @param zone_name Name shown in the title.
#' @return The summary per unit (sf), invisibly.
#' @export
aef_ugf_sheets <- function(products, file, units, column = NULL, ugs_json = NULL, ign = TRUE,
                           ortho_layer = .COUCHE_ORTHO, irc_layer = .COUCHE_IRC,
                           max_px = 1000, min_pixel = 0.2,
                           cache_dir = file.path(products, "cache_ign"), refresh = FALSE,
                           separate = FALSE, zone_name = NULL) {
  prod <- jsonlite::fromJSON(file.path(products, "produits.json"))
  annee <- prod$annee
  f_ess <- file.path(products, prod$fichiers$essences)
  carte <- aef_read_species_map(f_ess, file.path(products, prod$fichiers$confiance))
  lv <- terra::levels(carte[["class"]])[[1]]
  classes <- stats::setNames(as.character(lv[[2]]), lv$value)
  K <- length(classes)
  if (is.null(zone_name)) zone_name <- if (is.character(units)) tools::file_path_sans_ext(basename(units)) else "zone"
  d_pred <- if (!is.null(prod$date_prediction)) as.Date(prod$date_prediction) else
    as.Date(.tags(carte)$DATE_PREDICTION %||% as.character(as.Date(file.mtime(f_ess))))
  txt_pred <- .date_fr(d_pred)

  u <- .lire_ugf(units, column, ugs_json)
  info <- attr(u, "info")
  mot <- info$mot
  n <- nrow(u)
  cli::cli_inform("{n} {if (mot == 'UGF') 'UGF' else 'entit\u00e9s'} read from {.file {basename(info$fichier)}}{if (!is.na(info$colonne)) paste0(' (grouped by \"', info$colonne, '\")') else ''}.")

  # Statistiques par unite (regle du centre du pixel).
  num <- terra::rasterize(terra::vect(u), carte, field = seq_len(n))
  vn <- terra::values(num, mat = FALSE)
  vc <- terra::values(carte[["class"]], mat = FALSE)
  vf <- terra::values(carte[["confidence"]], mat = FALSE)
  ok <- !is.na(vn) & !is.na(vc)
  px_ha <- prod(terra::res(carte)) / 1e4
  cle <- (vn[ok] - 1) * K + vc[ok]
  compte <- matrix(tabulate(cle + 1, n * K), n, K, byrow = TRUE)
  s_conf <- matrix(vapply(split(vf[ok], factor(cle, levels = 0:(n * K - 1))), sum, 0), n, K, byrow = TRUE)
  ha <- compte * px_ha
  conf_moy <- s_conf / pmax(compte, 1)

  cadres <- lapply(sf::st_geometry(u), .cadre_carre)
  graphe <- NULL
  raison_dates <- "dates non demand\u00e9es (ign = FALSE)"
  releve <- NULL
  images <- list()
  if (ign) {
    graphe <- ign_shooting_dates(u, cache_dir = cache_dir, refresh = refresh)
    raison_dates <- attr(graphe, "reason")
    releve <- attr(graphe, "releve")
    if (!is.null(raison_dates)) cli::cli_warn("Shooting dates unavailable: {raison_dates}")
    if (!is.null(graphe) && !nrow(graphe)) graphe <- NULL
    cli::cli_inform("IGN orthophotos: {2 * n} images.")
    injoignable <- NULL
    for (i in seq_len(n)) for (nom in c("ortho", "irc")) {
      if (!is.null(injoignable)) {
        images[[paste(i, nom)]] <- injoignable
        next
      }
      cad <- cadres[[i]]
      px <- as.integer(min(max_px, max(256, round(cad[3] / min_pixel))))
      r <- ign_orthophoto(cad, if (nom == "ortho") ortho_layer else irc_layer, px, cache_dir, refresh)
      images[[paste(i, nom)]] <- r
      if (is.na(r) && i == 1 && nom == "ortho" && grepl("injoignable", attr(r, "reason"))) injoignable <- r
    }
    rates <- Filter(is.na, images)
    if (length(rates)) cli::cli_warn("{length(rates)} photo(s) not obtained: grey frames instead. First reason: {attr(rates[[1]], 'reason')}")
    ob <- unlist(Filter(Negate(is.na), images))
    if (length(ob)) {
      r2 <- as.Date(min(file.mtime(ob)))
      releve <- if (is.null(releve)) r2 else min(releve, r2)
    }
  }

  tmp <- tempfile("fiches_ugf_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  periode <- sprintf("1er janvier au 31 d\u00e9cembre %s", annee)
  geoms <- sf::st_geometry(u)
  fiches <- character(n)
  synth <- vector("list", n)
  lignes_gpkg <- vector("list", n)
  for (i in seq_len(n)) {
    g <- geoms[i]
    cad <- cadres[[i]]
    fen <- sf::st_as_sfc(sf::st_bbox(c(xmin = cad[1], ymin = cad[2], xmax = cad[1] + cad[3], ymax = cad[2] + cad[3]),
                                     crs = sf::st_crs(u)))
    vois <- geoms[-i][lengths(sf::st_intersects(geoms[-i], fen)) > 0]
    s_ugf <- as.numeric(sf::st_area(g)) / 1e4
    s_cl <- sum(ha[i, ])
    ordre <- order(-ha[i, ])
    pres <- ordre[ha[i, ordre] > 0]
    garde <- utils::head(pres, 8)
    reste <- pres[-seq_along(garde)]
    fenetre <- terra::crop(carte[["class"]], terra::ext(cad[1], cad[1] + cad[3], cad[2], cad[2] + cad[3]))
    visibles <- sort(unique(stats::na.omit(terra::values(fenetre, mat = FALSE))))

    lig <- data.frame(e = classes[garde], s = .fr(ha[i, garde], 2), p = paste0(.fr(100 * ha[i, garde] / s_cl, 0), "\u00a0%"),
                      c = .fr(conf_moy[i, garde], 0))
    past <- .couleur(names(classes)[garde])
    if (length(reste)) {
      s_r <- sum(ha[i, reste])
      lig <- rbind(lig, data.frame(e = sprintf("Autres essences (%d)", length(reste)), s = .fr(s_r, 2),
                                   p = paste0(.fr(100 * s_r / s_cl, 0), "\u00a0%"), c = "-"))
      past <- c(past, NA)
    }
    c_moy <- if (s_cl > 0) sum(conf_moy[i, ] * ha[i, ]) / s_cl else NA
    if (nrow(lig)) {
      lig <- rbind(lig, data.frame(e = "Surface cartographi\u00e9e", s = .fr(s_cl, 2), p = "100\u00a0%", c = .fr(c_moy, 0)))
      past <- c(past, NA)
    }
    hors <- setdiff(visibles + 1L, garde)
    note_tab <- "Surfaces compt\u00e9es en pixels de 10 m dont le centre est dans l'unit\u00e9. Confiance : probabilit\u00e9 moyenne de l'essence retenue, de 0 \u00e0 100."
    if (length(hors)) {
      note_tab <- paste0(.ty(note_tab), " Sur la carte, hors de l'unit\u00e9 ou r\u00e9unies ci-dessus : ",
                         paste(sprintf('#text(fill: rgb("%s"))[\u25a0] %s', .couleur(names(classes)[hors]), .ty(classes[hors])), collapse = ", "), ".")
    } else {
      note_tab <- .ty(note_tab)
    }

    vols <- .vols_de(g, graphe)
    if (!is.null(vols)) {
      txt_vol <- .texte_vols(vols)
      txt_court <- .texte_vols(vols, court = TRUE)
      if (sum(vols$part) > 1.05) txt_vol <- paste(txt_vol, "- emprises superpos\u00e9es, la photo affich\u00e9e vient de l'une d'elles")
      res_cm <- vols$res[1]
    } else {
      txt_vol <- txt_court <- if (!ign) "non demand\u00e9e" else if (is.null(graphe)) "non disponible" else "non renseign\u00e9e par le graphe de mosa\u00efquage"
      res_cm <- NA
    }
    leg_photo <- paste0("Prise de vue : ", txt_court, if (!is.na(res_cm)) sprintf(" \u00b7 r\u00e9solution d'origine %s cm", format(res_cm)) else "")

    f1 <- .vignette_essences(file.path(tmp, sprintf("e_%d.png", i)), cad, g, vois, carte[["class"]], num, i, classes, visibles)
    ph <- lapply(c("ortho", "irc"), function(nom) {
      src <- if (ign) images[[paste(i, nom)]] else structure(NA_character_, reason = "images IGN non demand\u00e9es (ign = FALSE)")
      list(f = .vignette_photo(file.path(tmp, sprintf("%s_%d.png", nom, i)), cad, g, vois, src, attr(src, "reason")),
           leg = if (!is.na(src)) leg_photo else "Photo non obtenue.")
    })
    dates <- list(c("Prise de vue a\u00e9rienne IGN", txt_vol),
                  c("Images satellite de la carte", paste(periode, "(synth\u00e8se annuelle AlphaEarth)")),
                  c("Pr\u00e9diction de la carte", txt_pred))
    if (!is.null(releve)) dates <- c(dates, list(c("Photos et dates relev\u00e9es le", .date_fr(releve))))
    note <- "Infrarouge couleur : la v\u00e9g\u00e9tation active ressort en rouge, d'autant plus vif qu'elle est vigoureuse ; les r\u00e9sineux sont plus sombres que les feuillus ; sols nus et coupes tirent vers le gris-bleu."
    if (!is.null(vols)) {
      ecart <- as.integer(format(vols$date[1], "%Y")) - as.integer(annee)
      if (ecart != 0) {
        note <- paste0(sprintf("La photo a\u00e9rienne date de %s, les images de la carte de %s : une coupe ou un d\u00e9p\u00e9rissement survenu %s se voit sur %s. ",
                               format(vols$date[1], "%Y"), annee, if (ecart > 0) "entre-temps" else "depuis la photo",
                               if (ecart > 0) "la photo, pas sur la carte" else "la carte, pas sur la photo"), note)
      }
    }
    sous <- paste(Filter(nzchar, c(u$detail[i], paste(.fr(s_ugf, 2), "ha"),
                                   paste0("dont ", .fr(s_cl, 2), " ha cartographi\u00e9s",
                                          if (s_ugf > 0) sprintf(" (%s\u00a0%%)", .fr(100 * min(s_cl / s_ugf, 1), 0)) else ""))),
                  collapse = " \u00b7 ")
    fiches[i] <- .ty_fiche(
      titre = u$titre[i], sous = sous, repere = sprintf("%s \u00b7 carte %s \u00b7 %d/%d", zone_name, annee, i, n),
      cartes = list(list("Essences pr\u00e9dites, carte non liss\u00e9e", f1,
                         sprintf("Images satellite %s (AlphaEarth, pixel de 10 m) \u00b7 pr\u00e9diction du %s. Couleurs estomp\u00e9es hors de l'unit\u00e9 ; blanc : non class\u00e9.", annee, txt_pred)),
                    list("Orthophoto IGN, couleurs naturelles", ph[[1]]$f, ph[[1]]$leg),
                    list("Orthophoto IGN, infrarouge couleur", ph[[2]]$f, ph[[2]]$leg)),
      titre_tab = if (mot == "UGF") "Essences pr\u00e9dites dans l'UGF" else "Essences pr\u00e9dites dans l'entit\u00e9",
      lignes = lig, pastilles = past, note_tab = note_tab, dates = dates, note_dates = note)

    dom <- pres[1]
    sec <- pres[2]
    synth[[i]] <- data.frame(u$titre[i], .fr(s_ugf, 2), .fr(s_cl, 2), if (is.na(dom)) "-" else classes[dom],
                             if (is.na(dom)) "-" else paste0(.fr(100 * ha[i, dom] / s_cl, 0), "\u00a0%"),
                             if (is.na(sec)) "-" else classes[sec],
                             if (is.na(sec)) "-" else paste0(.fr(100 * ha[i, sec] / s_cl, 0), "\u00a0%"),
                             if (length(pres)) .fr(c_moy, 0) else "-", txt_court)
    l <- data.frame(ugf = u$cle[i], libelle = u$titre[i], surface_ha = round(s_ugf, 2), surface_classee_ha = round(s_cl, 2),
                    essence_dominante = if (is.na(dom)) NA else classes[[dom]],
                    part_dominante_pct = if (is.na(dom)) NA else round(100 * ha[i, dom] / s_cl),
                    confiance_moyenne = if (length(pres)) round(c_moy) else NA,
                    date_prise_de_vue = if (is.null(vols)) NA else as.character(vols$date[1]),
                    dates_prise_de_vue = if (is.null(vols)) NA else txt_vol,
                    annee_images_carte = as.integer(annee), date_prediction = as.character(d_pred))
    for (k in which(colSums(ha) > 0)) l[[paste0("ha_", .nom_colonne(classes[k]))]] <- round(ha[i, k], 2)
    lignes_gpkg[[i]] <- l
  }

  # Page de synthese.
  toutes <- if (is.null(graphe)) NULL else sort(unique(do.call(c, lapply(seq_len(n), function(i) .vols_de(geoms[i], graphe)$date))))
  txt_zone <- if (length(toutes) == 1) .date_fr(toutes) else if (length(toutes)) {
    sprintf("du %s au %s (%d jours de vol)", .date_fr(toutes[1]), .date_fr(toutes[length(toutes)]), length(toutes))
  } else if (!is.null(raison_dates)) paste0("non disponible (", raison_dates, ")") else "non renseign\u00e9e"
  params <- list(
    c("Zone", zone_name),
    c("Unit\u00e9s", paste0(n, if (mot == "UGF") " UGF, " else " entit\u00e9s, ", .fr(sum(as.numeric(sf::st_area(u))) / 1e4, 1), " ha \u00b7 ",
                         basename(info$fichier),
                         if (!is.na(info$colonne)) sprintf(", r\u00e9unies par la colonne \u00ab %s \u00bb", info$colonne) else ", une fiche par entit\u00e9 (aucune colonne d'UGF)",
                         if (info$ugs_json) " \u00b7 libell\u00e9s de ugs.json" else "")),
    c("Carte des essences", paste0(basename(f_ess), " : carte non liss\u00e9e, pixel de 10 m, Lambert-93")),
    c("Images satellite de la carte", paste(periode, "(synth\u00e8se annuelle AlphaEarth)")),
    c("Pr\u00e9diction de la carte", txt_pred),
    c("Prise de vue a\u00e9rienne IGN", txt_zone),
    c("Couches IGN", sprintf("%s (couleurs naturelles) \u00b7 %s (infrarouge couleur)", ortho_layer, irc_layer)))
  if (!is.null(releve)) params <- c(params, list(c("Photos et dates relev\u00e9es le", .date_fr(releve))))
  if (info$sans_ugf > 0) params <- c(params, list(c("Entit\u00e9s sans UGF", sprintf("%d entit\u00e9(s) sans valeur de \u00ab %s \u00bb, sans fiche", info$sans_ugf, info$colonne))))
  titre_doc <- sprintf("Fiches par %s - essences pr\u00e9dites, %s, %s", if (mot == "UGF") "UGF" else "entit\u00e9", zone_name, annee)
  sy <- do.call(rbind, lapply(synth, stats::setNames, paste0("v", 1:9)))
  page1 <- c(sprintf("#titre[%s][Une page par unit\u00e9 : carte pr\u00e9dite non liss\u00e9e, orthophoto IGN en couleurs naturelles et en infrarouge couleur, au m\u00eame cadrage, nord en haut.]\n", .ty(titre_doc)),
             "#block(width: 74%)[", .ty_cles_table(params, 0.27), "]",
             .ty_h1("Vue d'ensemble"),
             .ty_table(sy, c("Unit\u00e9", "Surface (ha)", "Cartographi\u00e9 (ha)", "Essence dominante", "Part", "Deuxi\u00e8me essence", "Part", "Confiance", "Prise de vue IGN"),
                       gauche = c(1, 4, 6, 9), largeurs = c(0.17, 0.08, 0.10, 0.16, 0.055, 0.16, 0.055, 0.075, 0.145)),
             .ty_note("La date de prise de vue est celle du vol, lue dans le graphe de mosa\u00efquage de la BD ORTHO ; elle vaut pour les deux orthophotos, tir\u00e9es du m\u00eame vol. Les photos sont celles que le service de l'IGN diffusait le jour du relev\u00e9 : si l'IGN a mis en ligne un vol plus r\u00e9cent sans mettre \u00e0 jour son graphe, ou l'inverse, la date peut ne pas correspondre \u00e0 l'image. La carte des essences est une pr\u00e9diction ; son exactitude est d\u00e9crite dans le rapport principal."))
  pied <- c("Orthophotographies et dates de prise de vue : IGN, BD ORTHO (G\u00e9oplateforme, licence ouverte Etalab 2.0). Carte des essences : mod\u00e8le entra\u00een\u00e9 sur les embeddings AlphaEarth.",
            aef_info()$attribution)
  .ecrire_fiches(c(page1, paste0(.ty_saut(), fiches)), tmp, file, titre_doc, pied)
  if (separate) {
    dossier <- sub("\\.pdf$", "", file, ignore.case = TRUE)
    dir.create(dossier, recursive = TRUE, showWarnings = FALSE)
    for (i in seq_len(n)) {
      nom <- gsub("^_+|_+$", "", gsub("[^[:alnum:]._-]+", "_", u$titre[i]))
      .ecrire_fiches(fiches[i], tmp, file.path(dossier, paste0(if (nzchar(nom)) nom else paste0("ugf", i), ".pdf")),
                     u$titre[i], pied, bavard = FALSE)
    }
    cli::cli_alert_success("One sheet per file: {.file {dossier}}")
  }

  tab <- sf::st_sf(.lier(lignes_gpkg), geometry = geoms)
  f_gpkg <- file.path(products, sprintf("ugf_essences_%s.gpkg", annee))
  if (file.exists(f_gpkg)) unlink(f_gpkg)
  sf::st_write(tab, f_gpkg, layer = "ugf", quiet = TRUE)
  writeLines(.qml_vecteur(classes, "essence_dominante"), sub("\\.gpkg$", ".qml", f_gpkg), useBytes = TRUE)
  cli::cli_alert_success("Summary per unit: {.file {f_gpkg}}")
  invisible(tab)
}

# Lignes de colonnes differentes -> un data.frame (colonnes manquantes a NA).
.lier <- function(l) {
  cols <- unique(unlist(lapply(l, names)))
  do.call(rbind, lapply(l, function(d) {
    for (c in setdiff(cols, names(d))) d[[c]] <- NA
    d[cols]
  }))
}

.ecrire_fiches <- function(corps, tmp, file, titre, pied, bavard = TRUE) {
  typ <- file.path(tmp, "fiches.typ")
  doc <- paste0(
    '#set document(title: "', .ty(titre), '")\n',
    '#set page(paper: "a4", flipped: true, margin: (x: 1.4cm, top: 1.1cm, bottom: 1.35cm),\n',
    '  footer: context [#set text(size: 6.8pt, fill: rgb("', .GRIS, '")); #grid(columns: (1fr, auto), [', .ty(pied[1]), ' \\ ', .ty(pied[2]),
    '], [Page #counter(page).display()])])\n',
    '#set text(font: ("DejaVu Sans", "Liberation Sans", "Arial"), size: 8pt, fill: rgb("', .ENCRE, '"), lang: "fr")\n',
    '#set par(leading: 0.5em)\n',
    '#show heading.where(level: 1): it => block(above: 1.2em, below: 0.6em)[#text(size: 12pt, weight: "bold")[#it.body]]\n',
    '#let note(body) = block(above: 0.4em, below: 0.6em)[#text(size: 7.2pt, fill: rgb("', .GRIS, '"))[#body]]\n',
    '#let titre(t, s) = block(below: 0.8em)[#text(size: 17pt, weight: "bold")[#t] \\ #text(size: 9pt, fill: rgb("', .GRIS, '"))[#s]]\n',
    paste(corps, collapse = ""))
  writeLines(enc2utf8(doc), typ, useBytes = TRUE)
  out <- file.path(tmp, "fiches.pdf")
  unlink(out)
  .ty_compiler(typ, out)
  dir.create(dirname(normalizePath(file, mustWork = FALSE)), recursive = TRUE, showWarnings = FALSE)
  file.copy(out, file, overwrite = TRUE)
  if (bavard) cli::cli_alert_success("Written: {.file {file}}")
  invisible(file)
}

# Tableau cle / valeur sans en-tete.
.ty_cles_table <- function(paires, part = 0.36) {
  l <- vapply(paires, function(p) sprintf('[#text(size: 7.5pt, fill: rgb("%s"))[%s]], [%s],', .GRIS, .ty(p[1]), .ty(p[2])), "")
  paste0("#table(columns: (", part, "fr, ", 1 - part, "fr), align: left, inset: (x: 0pt, y: 3pt), column-gutter: 4pt,\n",
         "stroke: (x, y) => (bottom: 0.4pt + rgb(\"", .FILET, "\")),\n", paste(l, collapse = "\n"), "\n)\n")
}

.ty_fiche <- function(titre, sous, repere, cartes, titre_tab, lignes, pastilles, note_tab, dates, note_dates) {
  cel <- vapply(cartes, function(k) sprintf(
    '[#text(size: 8.5pt, weight: "bold")[%s] #v(2pt) #box(stroke: 0.5pt + rgb("%s"))[#image("%s", width: 100%%)] #v(2pt) #text(size: 7.2pt, fill: rgb("%s"))[%s]]',
    .ty(k[[1]]), .ENCRE, basename(k[[2]]), .GRIS, .ty(k[[3]])), "")
  tab <- if (nrow(lignes)) {
    paste0(.ty_table(lignes, c("Essence", "Surface (ha)", "Part", "Confiance"), largeurs = c(2.4, 1, 1, 1),
                     total = TRUE, pastilles = pastilles), "#note[", note_tab, "]")
  } else {
    "Aucun pixel class\u00e9 dans cette unit\u00e9 : elle est hors du masque for\u00eat, ou sans donn\u00e9e AlphaEarth."
  }
  paste0(
    '\n#block(below: 6pt)[#grid(columns: (1fr, auto), [#text(size: 16pt, weight: "bold")[', .ty(titre),
    ']], [#text(size: 8pt, fill: rgb("', .GRIS, '"))[', .ty(repere), ']])]\n',
    '#text(size: 9pt)[', .ty(sous), ']\n#v(-2pt)\n#line(length: 100%, stroke: 0.6pt + rgb("', .AXE, '"))\n#v(2pt)\n',
    '#grid(columns: (1fr, 1fr, 1fr), column-gutter: 12pt, ', paste(cel, collapse = ", "), ')\n#v(6pt)\n',
    '#grid(columns: (1.62fr, 1.38fr), column-gutter: 24pt, [#text(size: 9pt, weight: "bold")[', .ty(titre_tab), ']\n', tab,
    '], [#text(size: 9pt, weight: "bold")[Dates]\n', .ty_cles_table(dates), '#note[', .ty(note_dates), ']])\n')
}

# Couche des UGF en Lambert-93 : cle, titre, detail.
.lire_ugf <- function(units, column = NULL, ugs_json = NULL) {
  choisi <- NULL
  if (inherits(units, "sf")) {
    g <- units
    fichier <- "couche fournie"
    col <- .colonne_parmi(names(g), column %||% .COLONNES_UGF)
    if (!is.null(column) && is.na(col)) cli::cli_abort("Column {.val {column}} not found in the units.")
    dossier <- NULL
  } else {
    cands <- c(if (is.null(column)) file.path(dirname(units), "tenements.gpkg"), units)
    cands <- unique(cands[file.exists(cands)])
    if (!length(cands)) cli::cli_abort("Units layer not found: {.file {units}}")
    for (f in cands) {
      g <- sf::st_read(f, quiet = TRUE)
      if (is.na(sf::st_crs(g)) || !nrow(g)) next
      col <- .colonne_parmi(names(g), column %||% .COLONNES_UGF)
      if (!is.na(col) || f == cands[length(cands)]) {
        choisi <- f
        break
      }
    }
    if (is.null(choisi)) cli::cli_abort("No readable units layer.")
    if (!is.null(column) && is.na(col)) cli::cli_abort("Column {.val {column}} not found in {.file {choisi}}.")
    fichier <- choisi
    dossier <- dirname(choisi)
  }
  g <- g[!sf::st_is_empty(g), ]
  g <- sf::st_make_valid(sf::st_transform(g, 2154))
  sans <- 0L
  if (!is.na(col)) {
    sans <- sum(is.na(g[[col]]))
    g <- g[!is.na(g[[col]]), ]
    k <- sub("^(-?\\d+)\\.0$", "\\1", as.character(g[[col]]))
    att <- sf::st_drop_geometry(g)[!duplicated(k), , drop = FALSE]
    geo <- lapply(split(sf::st_geometry(g), factor(k, levels = unique(k))), sf::st_union)
    u <- sf::st_sf(att, cle = unique(k), geometry = do.call(c, geo), crs = 2154)
  } else {
    u <- g
    cnom <- .colonne_parmi(names(u), .COLONNES_NOM)
    u$cle <- if (is.na(cnom)) as.character(seq_len(nrow(u))) else as.character(sf::st_drop_geometry(u)[[cnom]])
    if (anyDuplicated(u$cle)) u$cle <- sprintf("%s (%d)", u$cle, seq_len(nrow(u)))
  }
  if (!nrow(u)) cli::cli_abort("No unit with a value of {.val {col}}.")
  ugs <- NULL
  fj <- ugs_json %||% if (!is.null(dossier) && !is.na(col)) file.path(dossier, "ugs.json")
  if (!is.null(fj) && file.exists(fj)) ugs <- .lire_ugs_json(fj)
  d <- sf::st_drop_geometry(u)
  valeur <- function(i, json, couche) {
    if (!is.null(ugs) && u$cle[i] %in% ugs$ug_id) {
      r <- ugs[match(u$cle[i], ugs$ug_id), ]
      for (n in intersect(json, names(ugs))) {
        v <- r[[n]]
        if (!is.null(v) && !is.na(v) && nzchar(trimws(v))) return(trimws(as.character(v)))
      }
    }
    c <- .colonne_parmi(names(d), couche)
    if (!is.na(c)) {
      v <- d[[c]][i]
      if (!is.na(v) && nzchar(trimws(v))) return(trimws(as.character(v)))
    }
    NULL
  }
  mot <- if (is.na(col)) "Entit\u00e9" else "UGF"
  cnom <- .colonne_parmi(names(d), .COLONNES_NOM)
  nomme <- is.na(col) && !is.na(cnom) && tolower(cnom) %in% c("libelle", "label", "nom", "name")
  titres <- details <- noms <- character(nrow(u))
  rang_num <- rep(Inf, nrow(u))
  for (i in seq_len(nrow(u))) {
    lib <- valeur(i, c("label", "libelle"), if (!is.na(col)) c("libelle", "label") else character())
    foret <- valeur(i, c("onf_foret_nom", "foret"), c("foret", "onf_foret_nom"))
    parc <- valeur(i, c("onf_parcelle", "parcelle_onf"), c("parcelle_onf", "onf_parcelle"))
    groupe <- valeur(i, "groupe", "groupe")
    nom <- lib %||% u$cle[i]
    noms[i] <- nom
    nu <- grepl("^\\s*(ugf|ug|unit\u00e9)\\b", nom, ignore.case = TRUE, perl = TRUE) || nomme
    titres[i] <- if (nu) nom else paste(mot, nom)
    details[i] <- paste(c(foret, if (!is.null(parc)) paste("parcelle ONF", parc), if (!is.null(groupe)) paste("groupe", groupe),
                          if (!is.null(lib) && lib != u$cle[i]) paste("identifiant", u$cle[i])), collapse = " \u00b7 ")
    if (!is.null(parc)) rang_num[i] <- suppressWarnings(as.numeric(parc))
    if (is.na(rang_num[i])) rang_num[i] <- Inf
  }
  ordre <- order(is.infinite(rang_num), rang_num, .ordre_naturel(noms))
  out <- sf::st_sf(cle = u$cle, titre = titres, detail = details, geometry = sf::st_geometry(u))[ordre, ]
  rownames(out) <- NULL
  attr(out, "info") <- list(fichier = fichier, colonne = col, sans_ugf = sans, mot = mot, ugs_json = !is.null(ugs))
  out
}

.colonne_parmi <- function(cols, cands) {
  i <- match(tolower(cands), tolower(cols))
  i <- i[!is.na(i)]
  if (length(i)) cols[i[1]] else NA_character_
}

.lire_ugs_json <- function(f) {
  j <- tryCatch(jsonlite::fromJSON(f), error = function(e) NULL)
  if (is.list(j) && !is.data.frame(j) && !is.null(j$ugs)) j <- j$ugs
  t <- tryCatch(as.data.frame(j, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(t) || !"ug_id" %in% names(t)) {
    cli::cli_warn("{.file {f}} unreadable: unit labels ignored.")
    return(NULL)
  }
  t$ug_id <- as.character(t$ug_id)
  t[!duplicated(t$ug_id), , drop = FALSE]
}

# Cle de tri naturel : les nombres sont completes par des zeros.
.ordre_naturel <- function(x) {
  x <- tolower(as.character(x))
  m <- gregexpr("[0-9]+", x)
  regmatches(x, m) <- lapply(regmatches(x, m), function(v) formatC(as.numeric(v), width = 12, flag = "0", format = "f", digits = 0))
  x
}

# ---------------------------------------------------------------- vignettes ---

.habiller <- function(cad, g, vois) {
  if (length(vois)) {
    plot(sf::st_boundary(vois), col = grDevices::adjustcolor(.ENCRE, 0.45), lwd = 1.3 * 1.05, add = TRUE)
    plot(sf::st_boundary(vois), col = grDevices::adjustcolor("white", 0.9), lwd = 0.55 * 1.05, add = TRUE)
  }
  plot(sf::st_boundary(g), col = .ENCRE, lwd = 2.8 * 1.05, add = TRUE)
  plot(sf::st_boundary(g), col = "white", lwd = 1.3 * 1.05, add = TRUE)
  cote <- cad[3]
  pas <- c(10, 20, 50, 100, 200, 500, 1000, 2000, 5000)
  pas <- pas[which.min(abs(pas - cote / 4.5))]
  bx <- cad[1] + 0.04 * cote
  by <- cad[2] + 0.045 * cote
  graphics::rect(bx - 0.015 * cote, by - 0.022 * cote, bx + pas + 0.015 * cote, by + 0.063 * cote,
                 col = grDevices::adjustcolor("white", 0.82), border = NA)
  graphics::segments(bx, by, bx + pas, by, col = .ENCRE, lwd = 1.6 * 1.05, lend = 1)
  graphics::text(bx + pas / 2, by + 0.012 * cote, if (pas >= 1000) paste(pas / 1000, "km") else paste(pas, "m"),
                 adj = c(0.5, 0), cex = 0.62, col = .ENCRE)
}

.vignette <- function(f, cad, code) {
  grDevices::png(f, width = 3.42, height = 3.42, units = "in", res = 250)
  op <- graphics::par(mar = c(0, 0, 0, 0), bg = "white")
  on.exit({
    graphics::par(op)
    grDevices::dev.off()
  })
  plot(NA, xlim = c(cad[1], cad[1] + cad[3]), ylim = c(cad[2], cad[2] + cad[3]), asp = 1, axes = FALSE,
       xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  code
  f
}

.vignette_essences <- function(f, cad, g, vois, classe, num, rang, classes, visibles) {
  e <- terra::ext(cad[1], cad[1] + cad[3], cad[2], cad[2] + cad[3])
  r <- terra::crop(terra::extend(classe, e), e, snap = "out")
  nr <- terra::crop(terra::extend(num, e), e, snap = "out")
  v <- terra::values(r, mat = FALSE)
  dedans <- !is.na(terra::values(nr, mat = FALSE)) & terra::values(nr, mat = FALSE) == rang
  col <- rep("#FFFFFF00", length(v))
  for (k in visibles) {
    m <- !is.na(v) & v == k
    col[m & dedans] <- .couleur(k)
    col[m & !dedans] <- grDevices::adjustcolor(.couleur(k), 0.30)
  }
  ex <- as.vector(terra::ext(r))
  .vignette(f, cad, {
    graphics::rasterImage(grDevices::as.raster(matrix(col, terra::nrow(r), terra::ncol(r), byrow = TRUE)),
                          ex[1], ex[3], ex[2], ex[4], interpolate = FALSE)
    .habiller(cad, g, vois)
  })
}

.vignette_photo <- function(f, cad, g, vois, src, raison) {
  .vignette(f, cad, {
    if (!is.na(src)) {
      a <- suppressWarnings(terra::as.array(terra::rast(src)))
      a <- a[, , 1:3, drop = FALSE] / 255
      graphics::rasterImage(grDevices::as.raster(a), cad[1], cad[2], cad[1] + cad[3], cad[2] + cad[3], interpolate = TRUE)
    } else {
      graphics::rect(cad[1], cad[2], cad[1] + cad[3], cad[2] + cad[3], col = "#f0f0f0", border = NA)
      graphics::text(cad[1] + cad[3] / 2, cad[2] + cad[3] * 0.60, "Image indisponible", font = 2, cex = 0.95, col = .ENCRE)
      w <- strwrap(raison %||% "", 44)[1:min(5, length(strwrap(raison %||% "", 44)))]
      graphics::text(cad[1] + cad[3] / 2, cad[2] + cad[3] * 0.47, paste(w, collapse = "\n"), adj = c(0.5, 1), cex = 0.65, col = .GRIS)
    }
    .habiller(cad, g, vois)
  })
}
