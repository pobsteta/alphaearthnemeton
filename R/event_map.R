# Carte des evenements en un seul appel : modele national livre avec la version
# publiee, puis signatures, essences, feux EFFIS et aef_events().

.MODELE_FICHIER <- "essences_fr.rds"
.MODELE_MD5 <- "b5386bd08645ff92c6a5804d94076fb3"
.RELEASES <- "https://github.com/pobsteta/alphaearthnemeton/releases"

# La version stable du paquet installe d'abord, la derniere publiee ensuite.
.modele_urls <- function(version = utils::packageVersion("alphaearthnemeton")) {
  v <- unlist(unclass(version))
  tag <- paste0("v", paste(v[seq_len(min(3L, length(v)))], collapse = "."))
  c(paste(.RELEASES, "download", tag, .MODELE_FICHIER, sep = "/"),
    paste(.RELEASES, "latest/download", .MODELE_FICHIER, sep = "/"))
}

#' Download the national species model
#'
#' Downloads once the species model published with the package release, checks
#' its fingerprint (MD5) and keeps it in the cache. The file holds the model,
#' its date and the list of its sources with their licences.
#'
#' @param dir Cache directory.
#' @param url Addresses tried in turn. Default: the release of the installed
#'   version, then the latest release.
#' @param md5 Expected fingerprint. A file that does not match is refused.
#' @return Path of the model file.
#' @export
aef_model_download <- function(dir = file.path(aef_cache_dir(), "modele"), url = NULL,
                               md5 = .MODELE_MD5) {
  fichier <- file.path(dir, .MODELE_FICHIER)
  bon <- function(f) file.exists(f) && identical(unname(tools::md5sum(f)), md5)
  if (bon(fichier)) return(fichier)
  if (is.null(url)) url <- .modele_urls()
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(tmpdir = dir, fileext = ".part")
  on.exit(unlink(temp), add = TRUE)
  ancien <- options(timeout = max(1800, getOption("timeout")))
  on.exit(options(ancien), add = TRUE)
  refus <- character()
  for (u in url) {
    unlink(temp)
    ok <- tryCatch(suppressWarnings(utils::download.file(u, temp, mode = "wb", quiet = TRUE)) == 0L,
                   error = function(e) FALSE)
    if (!ok) next
    if (bon(temp)) {
      unlink(fichier)
      if (!file.rename(temp, fichier)) cli::cli_abort("Cannot write {.path {fichier}}.")
      return(fichier)
    }
    refus <- c(refus, u)
  }
  if (length(refus)) {
    cli::cli_abort(c("Species model refused: its fingerprint is not the expected one.",
                     "i" = "Expected MD5 {md5}, from {.url {refus}}."))
  }
  cli::cli_abort(c("The species model is missing and cannot be downloaded (offline?).",
                   "i" = "Download {.url {url[1]}} and put it at {.path {fichier}}."))
}

.lire_modele <- function(fichier) {
  m <- readRDS(fichier)
  if (!is.list(m) || !identical(m$format, 2L) || !inherits(m$model, "aef_species_model")) {
    cli::cli_abort("{.path {fichier}} is not a species model for {.fn aef_event_map}.")
  }
  m
}

# Empreinte de fichiers sans les relire : chemin, taille et date.
.etat_fichiers <- function(f) {
  i <- file.info(f)
  paste(f, i$size, as.numeric(i$mtime))
}

.message_court <- function(e) {
  substr(gsub("\\s+", " ", cli::ansi_strip(conditionMessage(e))), 1, 100)
}

# Refuse un fichier qui emporterait un chemin ou un nom d'utilisateur du poste.
.controler_modele <- function(livre, interdits = c("/home", "/Users", Sys.info()[["user"]])) {
  octets <- serialize(livre, NULL)
  vus <- Filter(function(x) length(grepRaw(x, octets, fixed = TRUE)) > 0, interdits)
  if (length(vus)) cli::cli_abort("The model file holds local paths or user names ({length(vus)} pattern{?s}).")
  invisible(livre)
}

.exiger <- function(paquet) {
  if (!requireNamespace(paquet, quietly = TRUE)) cli::cli_abort("Package {.pkg {paquet}} is required.")
}

# Ecrit a cote puis renomme : une coupure ne laisse pas de fichier a moitie.
.a_cote <- function(cible, ecrire) {
  temp <- paste0(cible, ".part")
  unlink(temp, recursive = TRUE)
  on.exit(unlink(temp, recursive = TRUE))
  dir.create(temp, recursive = TRUE)
  ecrire(temp)
  dir.create(cible, showWarnings = FALSE, recursive = TRUE)
  # La liste de ce qui a ete ecrit : seuls ces fichiers-la sont retires quand le
  # calcul suivant ne les produit plus.
  liste <- file.path(cible, ".produits")
  anciens <- if (file.exists(liste)) readLines(liste)
  nouveaux <- list.files(temp)
  writeLines(union(anciens, nouveaux), liste)
  unlink(file.path(cible, setdiff(anciens, nouveaux)), recursive = TRUE)
  for (f in nouveaux) {
    unlink(file.path(cible, f), recursive = TRUE)
    if (!file.rename(file.path(temp, f), file.path(cible, f))) cli::cli_abort("Cannot write {.path {cible}}.")
  }
  writeLines(nouveaux, liste)
}

.enregistrer <- function(x, f) {
  saveRDS(x, paste0(f, ".part"))
  unlink(f)
  file.rename(paste0(f, ".part"), f)
}

# Ce que change une source qui manque.
.SANS <- c(
  signatures = "", sentinel2 = "",
  bdforet = paste("Pas de masque for\u00eat ni de fr\u00e9quences locales : des pixels hors for\u00eat",
                  "re\u00e7oivent une essence, et les essences sont moins s\u00fbres."),
  voisinage = "Pas de fr\u00e9quences locales des essences : essences moins s\u00fbres.",
  feux = paste("Sans les feux connus, un feu peut \u00eatre pris pour une coupe,",
               "et aucun feu n'est dessin\u00e9."),
  radar = paste("Pas de zones vues au radar : des coupes rases manquent ou restent",
                "\u00ab coupe probable \u00bb."),
  icd = "Le d\u00e9p\u00e9rissement n'est pas signal\u00e9.")

#' Event map of a forest in one call
#'
#' Fetches the national species model and the AlphaEarth signatures, maps the
#' tree species, asks EFFIS for the fires and crosses them with the
#' Sentinel-2 scenes, the radar zones and the dieback indicator with
#' [aef_events()] (without SUFOSAT). A source that fails does not stop the
#' map, except the signatures, the species model and Sentinel-2.
#'
#' Each step is kept in `dir`: a step already done with the same inputs is not
#' run again. A source that failed is tried again. EFFIS is asked again on a
#' new day or with new Sentinel-2 scenes.
#'
#' Over an area without forest in BD Foret V2, `events` and `polygons` are
#' `NULL`, `areas` is empty and the code of "bdforet" is "sans_foret".
#'
#' The national model was also trained on points near the area: an accuracy
#' check over the area is therefore not independent.
#'
#' @param aoi Area: sf, sfc, SpatVector or bbox, any CRS.
#' @param s2_dir Sentinel-2 folder of 'nemeton' (one sub-folder per scene).
#' @param dir Output folder.
#' @param icd Optional dieback raster of 'nemeton' (`annuel/<year>.tif`).
#' @param radar Optional output folder of `nemetonsar_detecter()`.
#' @param model Optional path of the species model. Default:
#'   [aef_model_download()].
#' @param progress Optional function, called as `progress(step, i, n, state)`
#'   with `state` among `"debut"`, `"fait"`, `"repris"` and `"echec"`. An error it raises
#'   stops the chain; the steps already done are kept.
#' @inheritParams aef_fetch
#' @return A list: `events` (SpatRaster), `polygons` (sf), `areas` (hectares),
#'   `sources` (`source`, `statut` among "lue", "absente", "en échec", a stable
#'   `code` among "ok", "non_fourni", "panne", "illisible", "ecartee", "anciens"
#'   (the fires last read, EFFIS being down), "sans_foret" and "sans_objet",
#'   `consequence`, a short `message`), `steps` (`etape`, `duree_s`, `reprise`),
#'   `model` (year, date and sources of the model) and `dir`.
#' @export
aef_event_map <- function(aoi, s2_dir, dir, icd = NULL, radar = NULL, model = NULL,
                          progress = NULL, cache_dir = aef_cache_dir(), index = NULL) {
  .exiger("ranger")
  zone <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  zone_sf <- sf::st_sf(geometry = zone)
  scenes <- .s2_scenes(s2_dir)
  etat_s2 <- .etat_fichiers(file.path(rep(scenes$dossier, each = 3), c("B8A.tif", "B12.tif", "SCL.tif")))
  memoire <- file.path(dir, "etapes")
  dir.create(memoire, recursive = TRUE, showWarnings = FALSE)
  version <- as.character(utils::packageVersion("alphaearthnemeton"))
  noms <- c("modele", "bdforet", "voisinage", "signatures", "essences", "feux", "evenements")
  durees <- data.frame(etape = noms, duree_s = NA_real_, reprise = NA)
  # `code` est stable : une application le traduit sans lire le message.
  sources <- data.frame(source = names(.SANS), statut = "absente", code = "non_fourni",
                        consequence = unname(.SANS), message = "")
  noter <- function(s, statut, code = if (statut == "lue") "ok" else "panne", message = "") {
    i <- match(s, sources$source)
    sources$statut[i] <<- statut
    sources$code[i] <<- code
    sources$message[i] <<- message
    if (code == "ok") sources$consequence[i] <<- ""
  }
  ecrire_sources <- function() {
    utils::write.csv(sources, file.path(dir, "sources.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  }
  dire <- function(etape, etat) {
    if (!is.null(progress)) progress(etape, match(etape, noms), length(noms), etat)
  }
  # Une etape : reprise si les entrees et ses fichiers sont la, sinon calculee.
  # `calcul` rend list(valeur, fichiers) ; une erreur n'est jamais gardee. Celle
  # d'une source facultative (`source`) est notee et l'etape rend NULL ; celles
  # de `progress` ne sont jamais rattrapees.
  etape <- function(nom, entrees, calcul, source = NULL) {
    f <- file.path(memoire, paste0(nom, ".rds"))
    cle <- .aef_hash(c(version, entrees))
    dire(nom, "debut")
    t0 <- Sys.time()
    vu <- if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL)
    repris <- !is.null(vu) && identical(vu$cle, cle) && all(file.exists(vu$fichiers))
    if (!repris) {
      # La marque tombe avant le calcul : une etape coupee n'est jamais faite.
      unlink(f)
      vu <- if (is.null(source)) calcul() else tryCatch(calcul(), error = function(e) {
        noter(source, "en \u00e9chec", "panne", .message_court(e))
        NULL
      })
      if (!is.null(vu)) {
        vu <- c(list(cle = cle), vu)
        if (!isFALSE(vu$garder)) .enregistrer(vu, f)
      }
    }
    durees[match(nom, noms), c("duree_s", "reprise")] <<-
      list(as.numeric(difftime(Sys.time(), t0, units = "secs")), repris)
    dire(nom, if (repris) "repris" else if (is.null(vu)) "echec" else "fait")
    vu$valeur
  }

  if (is.null(model)) model <- aef_model_download(file.path(cache_dir, "modele"))
  md5 <- unname(tools::md5sum(model))
  info <- etape("modele", md5, function() {
    m <- .lire_modele(model)
    list(valeur = list(annee = m$annee, annees = m$model$years, date = m$date, sources = m$sources),
         fichiers = character())
  })
  annees <- if (length(info$annees)) info$annees else info$annee
  geo <- sf::st_as_text(zone, digits = 15)

  bd <- etape("bdforet", geo, function() {
    x <- tryCatch(bdforet_fetch(zone), aef_bdforet_vide = function(e) {
      sf::st_sf(code_tfv = character(), geometry = sf::st_sfc(crs = 2154))
    })
    list(valeur = x, fichiers = character())
  }, source = "bdforet")
  if (!is.null(bd)) {
    noter("bdforet", "lue")
    if (!NROW(bd) || !NROW(.foret_seule(bd, c("LA4", "LA6")))) {
      # Ni foret ni erreur : une carte vide, dite comme telle.
      noter("bdforet", "lue", "sans_foret", "Aucune for\u00eat de la BD For\u00eat V2 sur l'emprise.")
      sources$code[sources$source != "bdforet"] <- "sans_objet"
      for (d in file.path(dir, c("essences", "evenements"))) {
        if (dir.exists(d)) .a_cote(d, function(x) NULL)
      }
      ecrire_sources()
      return(list(events = NULL, polygons = NULL,
                  areas = data.frame(essence = character(), evenement = character(), surface_ha = numeric()),
                  sources = sources, steps = durees, model = info, dir = dir))
    }
  }
  voisin <- if (!is.null(bd)) etape("voisinage", geo, function() {
    list(valeur = bdforet_fetch(zone, buffer = 10000), fichiers = character())
  }, source = "voisinage")
  if (!is.null(voisin)) noter("voisinage", "lue") else if (is.null(bd)) {
    noter("voisinage", "absente", "sans_objet")
  }

  etape("signatures", c(geo, annees, cache_dir), function() {
    r <- aef_fetch(zone, years = annees, cache_dir = cache_dir, index = index)
    if (!is.list(r)) r <- list(r)
    list(valeur = NULL, fichiers = unname(vapply(r, function(x) terra::sources(x)[1], "")))
  })
  noter("signatures", "lue")

  cle_essences <- c(md5, geo, is.null(bd), is.null(voisin))
  carte <- etape("essences", cle_essences, function() {
    # Le modele n'est charge que pour cette etape, et libere aussitot.
    on.exit(gc(), add = TRUE)
    m <- .lire_modele(model)
    masque <- prior <- code_prior <- NULL
    if (!is.null(bd)) {
      masque <- bd
      code_prior <- m$code_prior
    }
    if (!is.null(voisin)) {
      prior <- aef_species_prior(voisin, m$model$classes, alpha = 0.25, neutral = m$neutral)
    }
    r <- aef_predict_species(m$model, zone, m$annee, forest = masque, cache_dir = cache_dir,
                             index = index, prior = prior, code_prior = code_prior)
    annee <- m$annee
    rm(m)
    prod <- file.path(dir, "essences")
    .a_cote(prod, function(d) aef_species_products(r, zone_sf, d, window = 3, min_area = 0.5))
    f <- file.path(prod, sprintf("essences_%s_l93.tif", annee))
    list(valeur = f, fichiers = f)
  })

  feux <- etape("feux", c(geo, etat_s2, format(Sys.Date())), function() {
    x <- effis_fires(zone)
    x <- sf::st_sf(debut = as.character(x$debut),
                   geometry = sf::st_transform(sf::st_geometry(x), 2154))
    list(valeur = x, fichiers = character())
  }, source = "feux")
  derniers <- file.path(memoire, "feux_derniers.rds")
  if (!is.null(feux)) {
    noter("feux", "lue", message = sprintf("%d feu(x) pr\u00e8s de l'emprise.", nrow(feux)))
    if (!isTRUE(durees$reprise[durees$etape == "feux"])) {
      .enregistrer(list(geo = geo, date = Sys.Date(), feux = feux), derniers)
    }
  } else if (file.exists(derniers)) {
    vu <- readRDS(derniers)
    if (identical(vu$geo, geo)) {
      feux <- vu$feux
      jour <- format(vu$date, "%d/%m/%Y")
      noter("feux", "en \u00e9chec", "anciens", sprintf("EFFIS en panne : feux lus le %s repris.", jour))
      sources$consequence[sources$source == "feux"] <- sprintf("Les feux d\u00e9clar\u00e9s depuis le %s manquent.", jour)
    }
  }

  # Sources facultatives : verifiees avant le croisement.
  essayer <- function(nom, chemin, lire) {
    if (is.null(chemin) || !all(file.exists(chemin))) return(NULL)
    tryCatch({
      lire(chemin)
      noter(nom, "lue")
      chemin
    }, error = function(e) {
      noter(nom, "en \u00e9chec", "illisible", .message_court(e))
      NULL
    })
  }
  radar <- essayer("radar", radar, function(x) .zones_radar(.lire_radar(x)))
  annee_icd <- NULL
  icd <- essayer("icd", icd, function(x) {
    r <- terra::rast(x)
    annee_icd <<- suppressWarnings(as.integer(sub("\\.tif$", "", basename(x))))
    if (!all(c("niveau", "mois_alerte") %in% names(r)) || is.na(annee_icd)) {
      cli::cli_abort("ICD: layers niveau and mois_alerte, and a file named <year>.tif, are needed.")
    }
    terra::minmax(r, compute = TRUE)
  })
  noter("sentinel2", "lue", message = sprintf("%d sc\u00e8nes, du %s au %s.", nrow(scenes),
                                    min(scenes$date), max(scenes$date)))

  sorties <- file.path(dir, "evenements")
  entrees <- c(cle_essences, etat_s2,
               if (!is.null(radar)) .etat_fichiers(file.path(radar, c("objets.tif", "dates.tif"))),
               "icd", if (!is.null(icd)) .etat_fichiers(icd),
               "feux", is.null(feux), if (!is.null(feux)) c(feux$debut, sf::st_as_text(feux$geometry)))
  res <- etape("evenements", entrees, function() {
    croiser <- function(d, p) {
      aef_events(carte, s2_dir, fires = p$feux, radar = p$radar, icd = p$icd, icd_year = annee_icd,
                 aoi = zone, dir = d)
    }
    presentes <- Filter(Negate(is.null), list(radar = radar, icd = icd, feux = feux))
    ecartees <- list()
    ev <- NULL
    png <- file.path(sorties, "evenements.png")
    unlink(png)
    .a_cote(sorties, function(d) {
      ev <<- tryCatch(croiser(d, presentes), error = function(e) {
        # Une source facultative illisible plus loin : la carte se fait sans elle,
        # en en retirant le moins possible.
        for (k in seq_along(presentes)) for (sans in utils::combn(names(presentes), k, simplify = FALSE)) {
          essai <- tryCatch(croiser(d, presentes[setdiff(names(presentes), sans)]), error = function(e2) NULL)
          if (!is.null(essai)) {
            ecartees <<- stats::setNames(rep(list(.message_court(e)), length(sans)), sans)
            return(essai)
          }
        }
        stop(e)
      })
      tryCatch(aef_events_plot(ev, file.path(d, "evenements.png"), aoi = zone,
                               fires = if (!"feux" %in% names(ecartees)) feux),
               error = function(e) {
                 unlink(file.path(d, "evenements.png"))
                 cli::cli_warn("Map drawing failed: {conditionMessage(e)}")
               })
    })
    # Une source ecartee sera reessayee : l'etape n'est pas gardee.
    list(valeur = list(areas = ev$areas, ecartees = ecartees), garder = !length(ecartees),
         fichiers = file.path(sorties, c("evenements.tif", "evenements.gpkg", "surfaces_ha.csv")))
  })
  for (s in names(res$ecartees)) {
    noter(s, "en \u00e9chec", "ecartee", res$ecartees[[s]])
    sources$consequence[sources$source == s] <- unname(.SANS[s])
  }
  ecrire_sources()
  list(events = terra::rast(file.path(sorties, "evenements.tif")),
       polygons = sf::st_read(file.path(sorties, "evenements.gpkg"), quiet = TRUE),
       areas = res$areas, sources = sources, steps = durees, model = info, dir = dir)
}
