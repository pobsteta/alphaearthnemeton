# Carte des evenements en un seul appel : modele national livre avec la version
# publiee, puis signatures, essences, feux EFFIS et aef_events().

.MODELE_FICHIER <- "essences_fr.rds"
.MODELE_MD5 <- "027e464c9f65a3b609cd3086a28c8a73"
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
  if (!is.list(m) || !identical(m$format, 1L) || !inherits(m$model, "aef_species_model")) {
    cli::cli_abort("{.path {fichier}} is not a species model for {.fn aef_event_map}.")
  }
  m
}

# Empreinte de fichiers sans les relire : chemin, taille et date.
.etat_fichiers <- function(f) {
  i <- file.info(f)
  paste(f, i$size, as.numeric(i$mtime))
}

.message_court <- function(e) gsub("\\s+", " ", cli::ansi_strip(conditionMessage(e)))

# Ce que change une source qui manque.
.SANS <- c(
  signatures = "", sentinel2 = "",
  bdforet = paste("Pas de masque for\u00eat ni de fr\u00e9quences locales : des pixels hors for\u00eat",
                  "re\u00e7oivent une essence, et les essences sont moins s\u00fbres."),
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
#'   `sources` (`source`, `statut` among "lue", "absente", "en échec",
#'   `consequence`, `message`), `steps` (`etape`, `duree_s`, `reprise`),
#'   `model` (year, date and sources of the model) and `dir`.
#' @export
aef_event_map <- function(aoi, s2_dir, dir, icd = NULL, radar = NULL, model = NULL,
                          progress = NULL, cache_dir = aef_cache_dir(), index = NULL) {
  zone <- sf::st_transform(.aef_aoi_sf(aoi), 2154)
  zone_sf <- sf::st_sf(geometry = zone)
  scenes <- .s2_scenes(s2_dir)
  etat_s2 <- .etat_fichiers(file.path(rep(scenes$dossier, each = 3), c("B8A.tif", "B12.tif", "SCL.tif")))
  memoire <- file.path(dir, "etapes")
  dir.create(memoire, recursive = TRUE, showWarnings = FALSE)
  version <- as.character(utils::packageVersion("alphaearthnemeton"))
  noms <- c("modele", "signatures", "bdforet", "essences", "feux", "evenements")
  durees <- data.frame(etape = noms, duree_s = NA_real_, reprise = NA)
  sources <- data.frame(source = names(.SANS), statut = "absente", consequence = unname(.SANS),
                        message = "")
  noter <- function(s, statut, message = "") {
    i <- match(s, sources$source)
    sources$statut[i] <<- statut
    sources$message[i] <<- message
    if (statut == "lue") sources$consequence[i] <<- ""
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
      vu <- if (is.null(source)) calcul() else tryCatch(calcul(), error = function(e) {
        noter(source, "en \u00e9chec", .message_court(e))
        NULL
      })
      if (!is.null(vu)) {
        vu <- c(list(cle = cle), vu)
        saveRDS(vu, f)
      }
    }
    durees[match(nom, noms), c("duree_s", "reprise")] <<-
      list(as.numeric(difftime(Sys.time(), t0, units = "secs")), repris)
    dire(nom, if (repris) "repris" else if (is.null(vu)) "echec" else "fait")
    vu$valeur
  }

  if (is.null(model)) model <- aef_model_download(file.path(cache_dir, "modele"))
  md5 <- unname(tools::md5sum(model))
  charge <- NULL
  modele <- function() {
    if (is.null(charge)) charge <<- .lire_modele(model)
    charge
  }
  info <- etape("modele", md5, function() {
    m <- modele()
    list(valeur = list(annee = m$annee, annees = m$model$years, date = m$date, sources = m$sources),
         fichiers = character())
  })
  annees <- if (length(info$annees)) info$annees else info$annee
  geo <- sf::st_as_text(zone, digits = 15)

  etape("signatures", c(geo, annees, cache_dir), function() {
    r <- aef_fetch(zone, years = annees, cache_dir = cache_dir, index = index)
    if (!is.list(r)) r <- list(r)
    list(valeur = NULL, fichiers = unname(vapply(r, function(x) terra::sources(x)[1], "")))
  })
  noter("signatures", "lue")

  bd <- etape("bdforet", geo, function() {
    list(valeur = list(zone = bdforet_fetch(zone), voisin = bdforet_fetch(zone, buffer = 10000)),
         fichiers = character())
  }, source = "bdforet")
  if (!is.null(bd)) {
    if (NROW(bd$zone)) noter("bdforet", "lue") else {
      noter("bdforet", "absente", "Aucun polygone de la BD For\u00eat V2 sur l'emprise.")
      bd <- NULL
    }
  }

  cle_essences <- c(md5, geo, is.null(bd))
  carte <- etape("essences", cle_essences, function() {
    m <- modele()
    masque <- prior <- code_prior <- NULL
    if (!is.null(bd)) {
      masque <- bd$zone
      prior <- aef_species_prior(bd$voisin, m$model$classes, alpha = 0.25, neutral = m$neutral)
      code_prior <- m$code_prior
    }
    r <- aef_predict_species(m$model, zone, m$annee, forest = masque, cache_dir = cache_dir,
                             index = index, prior = prior, code_prior = code_prior)
    prod <- file.path(dir, "essences")
    aef_species_products(r, zone_sf, prod, window = 3, min_area = 0.5)
    f <- file.path(prod, sprintf("essences_%s_l93.tif", m$annee))
    list(valeur = f, fichiers = f)
  })

  feux <- etape("feux", c(geo, etat_s2, format(Sys.Date())), function() {
    x <- effis_fires(zone)
    x <- sf::st_sf(debut = as.character(x$debut),
                   geometry = sf::st_transform(sf::st_geometry(x), 2154))
    list(valeur = x, fichiers = character())
  }, source = "feux")
  if (!is.null(feux)) noter("feux", "lue", sprintf("%d feu(x) EFFIS pr\u00e8s de l'emprise.", nrow(feux)))

  # Sources facultatives : verifiees avant le croisement.
  essayer <- function(nom, chemin, lire) {
    if (is.null(chemin) || !all(file.exists(chemin))) return(NULL)
    tryCatch({
      lire(chemin)
      noter(nom, "lue")
      chemin
    }, error = function(e) {
      noter(nom, "en \u00e9chec", .message_court(e))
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
  noter("sentinel2", "lue", sprintf("%d sc\u00e8nes, du %s au %s.", nrow(scenes),
                                    min(scenes$date), max(scenes$date)))

  sorties <- file.path(dir, "evenements")
  entrees <- c(cle_essences, etat_s2,
               if (!is.null(radar)) .etat_fichiers(file.path(radar, c("objets.tif", "dates.tif"))),
               "icd", if (!is.null(icd)) .etat_fichiers(icd),
               "feux", is.null(feux), if (!is.null(feux)) c(feux$debut, sf::st_as_text(feux$geometry)))
  res <- etape("evenements", entrees, function() {
    croiser <- function(radar, icd) {
      aef_events(carte, s2_dir, fires = feux, radar = radar, icd = icd, icd_year = annee_icd,
                 aoi = zone, dir = sorties)
    }
    ecartees <- list()
    ev <- tryCatch(croiser(radar, icd), error = function(e) {
      # Une source facultative illisible plus loin : la carte se fait sans elle.
      essais <- list(list(sans = "radar", r = NULL, i = icd), list(sans = "icd", r = radar, i = NULL),
                     list(sans = c("radar", "icd"), r = NULL, i = NULL))
      donnees <- c("radar", "icd")[c(!is.null(radar), !is.null(icd))]
      for (x in essais) {
        if (!all(x$sans %in% donnees)) next
        ev <- tryCatch(croiser(x$r, x$i), error = function(e2) NULL)
        if (!is.null(ev)) {
          ecartees <<- stats::setNames(rep(list(.message_court(e)), length(x$sans)), x$sans)
          return(ev)
        }
      }
      stop(e)
    })
    aef_events_plot(ev, file.path(sorties, "evenements.png"), aoi = zone, fires = feux)
    list(valeur = list(areas = ev$areas, ecartees = ecartees),
         fichiers = file.path(sorties, c("evenements.tif", "evenements.gpkg", "surfaces_ha.csv")))
  })
  for (s in names(res$ecartees)) {
    noter(s, "en \u00e9chec", res$ecartees[[s]])
    sources$consequence[sources$source == s] <- unname(.SANS[s])
  }
  utils::write.csv(sources, file.path(dir, "sources.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  list(events = terra::rast(file.path(sorties, "evenements.tif")),
       polygons = sf::st_read(file.path(sorties, "evenements.gpkg"), quiet = TRUE),
       areas = res$areas, sources = sources, steps = durees, model = info, dir = dir)
}
