# Rapport PDF de la carte des essences. Portage de rapport_pdf.py.

.PUREFOREST_NOMS <- list(
  "ch\u00eanes d\u00e9cidus" = "Deciduous oak", "ch\u00eanes sempervirents" = "Evergreen oak",
  "h\u00eatre" = "Beech", "ch\u00e2taignier" = "Chestnut", "robinier" = "Black locust",
  "pin maritime" = "Maritime pine", "pin sylvestre" = "Scotch pine",
  "pin laricio ou pin noir" = "Black pine", "pin d'alep" = "Aleppo pine",
  "sapin ou \u00e9pic\u00e9a" = c("Fir", "Spruce"), "m\u00e9l\u00e8ze" = "Larch", "douglas" = "Douglas"
)
.SEUIL_CONF <- 50

#' PDF report of a species map
#'
#' Method, training labels, validation, useful embedding dimensions, maps,
#' summary per parcel, checks against BD Foret and OSO, limits and files.
#' Each part is skipped, with a mention, when its input is missing.
#'
#' @param products Directory written by [aef_species_products()].
#' @param file Output PDF.
#' @param zone_name Name of the area, for the title.
#' @param source `"bdforet"` (labels from [bdforet_labels()] around the
#'   area), `"national"` (the national BD Foret set of
#'   `reference_bdforet_nationale.R`) or `"pureforest"`.
#' @param model Optional [aef_species_model()].
#' @param benchmark Optional result of [aef_rf_benchmark()]: the confusion
#'   matrices and scores of the direct model.
#' @param importance Optional result of [aef_dimension_importance()].
#' @param training Optional training table (with `class`, and `split`,
#'   `polygon` or `block` when known).
#' @param labels Optional points of [bdforet_labels()] (map and draw summary).
#' @param check Optional result of [aef_check_species_map()].
#' @param lidar Optional result of [aef_lidar_benchmark()]: the map was made
#'   with an [aef_lidar_model()].
#' @param settings Named list shown in the settings table and used in the
#'   text: `radius_km`, `exclusion_m`, `block_km`, `exclude_codes`,
#'   `merges` (character), `label_year`, `squares` (national source),
#'   `v3_points` and `v3_squares` (BD Foret v3 points added), `aoa_share` and `aoa_threshold` (area of applicability).
#' @return `file`, invisibly.
#' @export
aef_species_report <- function(products, file, zone_name = basename(products),
                               source = c("bdforet", "national", "pureforest"), model = NULL,
                               benchmark = NULL, importance = NULL, training = NULL,
                               labels = NULL, check = NULL, lidar = NULL, settings = list()) {
  source <- match.arg(source)
  nat <- source == "national"
  bdf <- source %in% c("bdforet", "national")
  prod <- jsonlite::fromJSON(file.path(products, "produits.json"))
  tmp <- tempfile("rapport_essences_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  annee <- prod$annee
  fichiers <- prod$fichiers
  carte <- aef_read_species_map(file.path(products, fichiers$essences),
                                file.path(products, fichiers$confiance))
  lisse <- terra::rast(file.path(products, fichiers$essences_lissee))
  parcelles <- sf::st_read(file.path(products, fichiers$parcelles), quiet = TRUE)
  lv <- terra::levels(carte[["class"]])[[1]]
  classes <- stats::setNames(as.character(lv[[2]]), lv$value)
  cl <- terra::values(carte[["class"]], mat = FALSE)
  conf <- terra::values(carte[["confidence"]], mat = FALSE)
  cl_l <- terra::values(lisse, mat = FALSE)
  ha <- prod(terra::res(carte)) / 1e4
  s_brut <- vapply(names(classes), function(k) sum(cl == as.integer(k), na.rm = TRUE) * ha, 0)
  s_lisse <- vapply(names(classes), function(k) sum(cl_l == as.integer(k), na.rm = TRUE) * ha, 0)
  manque <- character()
  # Points v3 dans l'apprentissage ; a priori tires de la BD Foret V2 : le
  # controle contre la V2 n'est alors plus independant.
  v3 <- !is.null(settings$v3_points)
  a_priori <- c(if (!is.null(.tags(carte)$PRIOR)) "la fr\u00e9quence locale des essences",
                if (!is.null(.tags(carte)$PRIOR_CODE_V2)) "le code de chaque pixel")
  merges <- settings$merges %||% character()

  # Matrices de confusion du modele de la carte : ensemble avec reseaux, sinon
  # foret aleatoire directe.
  modele_valide <- if ("ensemble" %in% benchmark$predictions$model) "ensemble" else "direct"
  variables <- if (length(model$years)) {
    sprintf("les %d valeurs des embeddings annuels AlphaEarth de %s", length(model$features), .ty(paste(model$years, collapse = ", ")))
  } else {
    sprintf("les 64 valeurs de l'embedding annuel AlphaEarth %s", annee)
  }
  methode <- if (length(model$networks)) "Moyenne d'une for\u00eat al\u00e9atoire et de petits r\u00e9seaux de neurones" else "For\u00eat al\u00e9atoire"
  confusions <- list()
  if (!is.null(benchmark)) {
    titres <- c(forest_cv = if (nat) "Validation crois\u00e9e par carr\u00e9s de 10 km" else if (bdf) "Validation crois\u00e9e par blocs spatiaux" else "Validation crois\u00e9e par for\u00eat",
                official = "Lot de test (d\u00e9coupage officiel)")
    for (p in intersect(names(titres), unique(benchmark$predictions$protocol))) {
      d <- benchmark$predictions[benchmark$predictions$protocol == p &
                                   benchmark$predictions$model == modele_valide, ]
      confusions[[titres[[p]]]] <- unclass(table(droplevels(d$truth), factor(d$predicted, levels = levels(d$truth))))
    }
  }
  glob <- if (length(confusions)) .metriques(confusions[[1]]) else NULL
  purs <- if (!is.null(check$bdforet)) .accord_purs(check$bdforet, merges, model$classes %||% classes) else NULL

  cles <- list(c(paste(.fr(prod$surface_classee_ha, 0), "ha"), "surface class\u00e9e"),
               c(as.character(sum(s_brut > 0)), "essences sur la carte"))
  if (!is.null(glob)) {
    cles <- c(cles, list(c(.pct(glob$global$oa), "pr\u00e9cision globale en validation"),
                         c(.fr(glob$global$f1_macro, 2), "F1 macro en validation")))
  }
  if (!is.null(purs) && sum(purs$surface[purs$connu]) > 0) {
    c0 <- purs[purs$connu, ]
    cles <- c(cles, list(c(.pct(sum(c0$juste) / sum(c0$surface)),
                           if (length(a_priori)) "accord avec les peuplements purs de la BD For\u00eat V2, qui sert aussi d'a priori"
                           else "accord avec les peuplements purs de la BD For\u00eat, sur la zone")))
  }

  H <- c(sprintf('#titre[Carte des essences foresti\u00e8res \u00e0 10 m][Zone \u00ab %s \u00bb \u00b7 embeddings AlphaEarth %s \u00b7 \u00e9tiquettes %s \u00b7 rapport du %s]\n',
                 .ty(zone_name), annee, if (nat && v3) "BD For\u00eat V2 nationale et v3" else if (nat) "BD For\u00eat V2 nationale" else if (bdf) "BD For\u00eat V2 r\u00e9gionale" else "PureForest",
                 .date_fr(Sys.Date())),
         .ty_cles(cles))

  # 1. Methode
  H <- c(H, .ty_h1("1. M\u00e9thode"))
  if (nat) {
    H <- c(H, .ty_puces(c(
      sprintf("*\u00c9tiquettes.* Points tir\u00e9s dans les polygones mono-essence de la BD For\u00eat V2, dans %s carr\u00e9s de 10 km r\u00e9partis dans les 11 grandes r\u00e9gions \u00e9cologiques (GRECO), \u00e0 plus de 20 m du bord des polygones.", .fr(settings$squares %||% NA, 0)),
      if (v3) sprintf("*\u00c9tiquettes v3.* S'y ajoutent %s points des peuplements purs de la BD For\u00eat v3 (IGN, donn\u00e9es de test produites avec de l'IA)%s, avec des essences que la V2 ne distingue pas.",
                      .fr(settings$v3_points, 0), if (!is.null(settings$v3_squares)) sprintf(", dans %s carr\u00e9s", .fr(settings$v3_squares, 0)) else ""),
      sprintf("*Filtre OSO.* Les points %sdont le type OSO (feuillus ou conif\u00e8res) contredit la BD For\u00eat sont retir\u00e9s.", if (v3) "de la V2 " else ""),
      sprintf("*Zone tenue \u00e0 l'\u00e9cart.* Les points \u00e0 moins de %s m de la zone ne servent pas \u00e0 l'apprentissage.", .fr(settings$exclusion_m %||% 500, 0)),
      sprintf("*Variables.* Pour chaque point, %s du pixel de 10 m.", variables),
      sprintf("*Mod\u00e8le.* %s, valid\u00e9e par validation crois\u00e9e sur des carr\u00e9s entiers de 10 km.", methode),
      "*Carte.* Le mod\u00e8le classe chaque pixel de la zone situ\u00e9 dans le masque for\u00eat de la BD For\u00eat V2.",
      if (!is.null(lidar)) sprintf("*LiDAR HD.* Pour %s points d'apprentissage, %d mesures du nuage de points LiDAR HD de l'IGN sont calcul\u00e9es dans une fen\u00eatre de 20 m : hauteurs, profil vertical, couvert, \u00e9chos multiples et intensit\u00e9s. Un second mod\u00e8le apprend de ces mesures et des probabilit\u00e9s du mod\u00e8le AlphaEarth. Il classe les pixels de la zone couverts par le LiDAR HD ; les autres gardent la pr\u00e9diction AlphaEarth.",
                                   .fr(lidar$summary$n_patches[1], 0), length(LIDAR_VARIABLES)))))
  } else if (bdf) {
    H <- c(H, .ty_puces(c(
      sprintf("*\u00c9tiquettes.* Points tir\u00e9s dans les polygones mono-essence de la BD For\u00eat V2, dans un rayon de %s km autour de la zone, \u00e0 plus de 20 m du bord des polygones.", .fr(settings$radius_km %||% NA, 0)),
      "*Filtre OSO.* Les points dont le type OSO (feuillus ou conif\u00e8res) contredit la BD For\u00eat sont retir\u00e9s.",
      sprintf("*Zone tenue \u00e0 l'\u00e9cart.* Les polygones \u00e0 moins de %s m de la zone ne servent pas \u00e0 l'apprentissage : le contr\u00f4le final sur la zone est ind\u00e9pendant dans l'espace.", .fr(settings$exclusion_m %||% 500, 0)),
      sprintf("*Variables.* Pour chaque point, %s du pixel de 10 m.", variables),
      sprintf("*Mod\u00e8le.* %s, valid\u00e9e par validation crois\u00e9e sur des blocs spatiaux de %s km.", methode, .fr(settings$block_km %||% 5, 0)),
      "*Carte.* Le mod\u00e8le classe chaque pixel de la zone situ\u00e9 dans le masque for\u00eat de la BD For\u00eat V2.")))
  } else {
    H <- c(H, .ty_puces(c(
      "*\u00c9tiquettes.* Placettes mono-essence du jeu PureForest de l'IGN (50 m de c\u00f4t\u00e9), toute la France.",
      sprintf("*Variables.* Pour chaque placette, la moyenne des embeddings annuels AlphaEarth %s de ses pixels int\u00e9rieurs (64 valeurs).", settings$label_year %||% annee),
      "*Mod\u00e8le.* For\u00eat al\u00e9atoire, \u00e9valu\u00e9e sur le lot de test de PureForest et par validation crois\u00e9e par for\u00eat.",
      "*Carte.* Le mod\u00e8le classe chaque pixel de la zone situ\u00e9 dans le masque for\u00eat de la BD For\u00eat V2.")))
  }
  reg <- data.frame(r = c("Source des \u00e9tiquettes", "Ann\u00e9e des embeddings de la carte"),
                    v = c(if (nat) paste0("BD For\u00eat V2 nationale, filtr\u00e9e par OSO", if (v3) ", et BD For\u00eat v3") else if (bdf) "BD For\u00eat V2 r\u00e9gionale, filtr\u00e9e par OSO" else "PureForest (IGN)", as.character(annee)))
  if (!is.null(model)) {
    reg <- rbind(reg, data.frame(r = "Mod\u00e8le", v = sprintf("for\u00eat al\u00e9atoire, %d arbres%s, %s lignes, %d classes",
                                                                 model$model$num.trees,
                                                                 if (length(model$networks)) sprintf(" + %d r\u00e9seaux de neurones", length(model$networks)) else "", .fr(sum(model$n), 0), length(model$classes))))
  }
  if (nat) {
    reg <- rbind(reg, data.frame(r = c("Carr\u00e9s d'apprentissage", "Blocs de validation"),
                                 v = c(sprintf("%s carr\u00e9s de 10 km%s", .fr(settings$squares %||% NA, 0),
                                               if (!is.null(settings$v3_squares)) sprintf(" (V2) et %s (v3)", .fr(settings$v3_squares, 0)) else ""), "carr\u00e9s de 10 km")))
  } else if (bdf) {
    reg <- rbind(reg, data.frame(r = c("Rayon des \u00e9tiquettes", "Blocs de validation"),
                                 v = c(paste(.fr(settings$radius_km %||% NA, 0), "km"), paste(.fr(settings$block_km %||% 5, 0), "km"))))
  }
  if (!is.null(settings$v3_points)) {
    reg <- rbind(reg, data.frame(r = "Points de la BD For\u00eat v3 (IGN)",
                                 v = sprintf("%s points de peuplements purs ajout\u00e9s au jeu national", .fr(settings$v3_points, 0))))
  }
  if (!is.null(settings$aoa_share)) {
    reg <- rbind(reg, data.frame(r = "Zone d'applicabilit\u00e9 du mod\u00e8le (m\u00e9thode CAST)",
                                 v = paste0(.fr(100 * settings$aoa_share, 1), " % des pixels class\u00e9s ressemblent aux points d'apprentissage (indice de dissimilarit\u00e9 sous ",
                                            .fr(settings$aoa_threshold, 2), "). Un pixel dedans peut \u00eatre faux : lire aussi la confiance.")))
  }
  if (length(merges)) reg <- rbind(reg, data.frame(r = paste("Regroupement", seq_along(merges)), v = merges))
  if (!is.null(prod$date_prediction)) reg <- rbind(reg, data.frame(r = "Date de pr\u00e9diction", v = .date_fr(prod$date_prediction)))
  masque <- .tags(carte)$MASQUE_FORET %||% "aucun"
  if (!is.null(.tags(carte)$PRIOR)) {
    reg <- rbind(reg, data.frame(r = "Pond\u00e9ration par la fr\u00e9quence locale des essences",
                                 v = "oui : probabilit\u00e9s multipli\u00e9es par la part de surface de chaque essence dans la BD For\u00eat V2 autour de la zone, adoucie (puissance inf\u00e9rieure \u00e0 1), puis renormalis\u00e9es"))
  }
  if (!is.null(.tags(carte)$PRIOR_CODE_V2)) {
    reg <- rbind(reg, data.frame(r = "Pond\u00e9ration par le code BD For\u00eat V2 du pixel",
                                 v = paste0("oui : probabilit\u00e9s multipli\u00e9es par ce que le code V2 du pixel dit de chaque essence, appris sur les points de la BD For\u00eat v3 (",
                                            .tags(carte)$PRIOR_CODE_V2, ")")))
  }
  if (!is.null(lidar) || !is.null(.tags(carte)$LIDAR)) {
    reg <- rbind(reg, data.frame(r = "Pixels class\u00e9s avec le LiDAR HD", v = .tags(carte)$LIDAR %||% "aucun"))
  }
  reg <- rbind(reg, data.frame(r = c("Masque for\u00eat", "Lissage de la carte"),
                               v = c(masque, sprintf("filtre majoritaire %d x %d pixels, taches de moins de %s ha fusionn\u00e9es",
                                                     prod$fenetre, prod$fenetre, .fr(prod$surface_min_ha, 2)))))
  H <- c(H, .ty_table(reg, c("R\u00e9glage", "Valeur"), gauche = 1:2, largeurs = c(1.2, 2.6)))

  # 2. Etiquettes
  H <- c(H, .ty_h1("2. \u00c9tiquettes d'apprentissage"))
  if (!is.null(training)) {
    tr <- if (inherits(training, "sf")) sf::st_drop_geometry(training) else training
    cl_tr <- as.character(tr$class)
    eff <- data.frame(essence = sort(unique(cl_tr)))
    if ("conifer" %in% names(tr)) {
      eff$groupe <- ifelse(tapply(tr$conifer, cl_tr, `[`, 1)[eff$essence], "conif\u00e8res", "feuillus")
    }
    if ("split" %in% names(tr) && length(unique(tr$split)) > 1) {
      for (s in intersect(c("train", "val", "test"), unique(tr$split))) {
        eff[[c(train = "apprentissage", val = "validation", test = "test")[[s]]]] <-
          as.vector(table(factor(cl_tr[tr$split == s], levels = eff$essence)))
      }
    } else {
      eff$points <- as.vector(table(factor(cl_tr, levels = eff$essence)))
      if ("polygon" %in% names(tr)) eff$polygones <- as.vector(tapply(tr$polygon, factor(cl_tr, levels = eff$essence), function(z) length(unique(z))))
      if ("carre" %in% names(tr)) eff[["carr\u00e9s"]] <- as.vector(tapply(tr$carre, factor(cl_tr, levels = eff$essence), function(z) length(unique(z))))
      if ("block" %in% names(tr)) eff$blocs <- as.vector(tapply(tr$block, factor(cl_tr, levels = eff$essence), function(z) length(unique(z))))
    }
    num <- setdiff(names(eff), c("essence", "groupe"))
    eff <- eff[order(-eff[[num[1]]]), ]
    for (n in num) eff[[n]] <- .fr(eff[[n]], 0)
    H <- c(H, .ty_p(sprintf("%s %s et %d essences entrent dans le mod\u00e8le.", .fr(nrow(tr), 0),
                            if (bdf) "points" else "placettes", nrow(eff))),
           .ty_table(eff, c("Essence", setdiff(names(eff), "essence")),
                     gauche = if ("groupe" %in% names(eff)) 1:2 else 1,
                     largeurs = c(2.2, rep(1, ncol(eff) - 1))))
  } else {
    manque <- c(manque, "le tableau d'apprentissage")
  }
  if (!is.null(labels) && !is.null(attr(labels, "classes"))) {
    s <- attr(labels, "classes")
    d <- data.frame(s$class, .fr(s$polygons, 0), .fr(s$points_drawn, 0), .fr(s$points_after_oso, 0),
                    .fr(s$blocks, 0), ifelse(s$kept, "oui", "non"))
    H <- c(H, .ty_h2("D\u00e9tail du tirage"),
           .ty_table(d, c("Essence", "Polygones", "Points tir\u00e9s", "Apr\u00e8s filtre OSO", "Blocs", "Retenue"),
                     gauche = c(1, 6), largeurs = c(2.2, 1, 1, 1.2, 0.8, 0.8)),
           .ty_note("Une essence est abandonn\u00e9e si elle compte trop peu de polygones ou un seul bloc spatial."))
  }
  if (!is.null(labels) && nrow(labels)) {
    f <- .fig_etiquettes(tmp, labels, parcelles)
    H <- c(H, .ty_image(f), .ty_note("R\u00e9partition des points d'apprentissage. Le contour noir est la zone \u00e0 cartographier, tenue \u00e0 l'\u00e9cart de l'apprentissage."))
  }

  # 3. Validation
  H <- c(H, .ty_h1("3. Validation du mod\u00e8le"))
  if (length(confusions)) {
    for (i in seq_along(confusions)) {
      g <- .metriques(confusions[[i]])
      H <- c(H, .ty_h2(.ty(names(confusions)[i])),
             .ty_table(data.frame(.fr(g$global$n, 0), .pct(g$global$oa, 1), .pct(g$global$bacc, 1),
                                  .fr(g$global$f1_macro, 3), .fr(g$global$f1_pondere, 3)),
                       c("Lignes \u00e9valu\u00e9es", "Pr\u00e9cision globale", "Pr\u00e9cision \u00e9quilibr\u00e9e", "F1 macro", "F1 pond\u00e9r\u00e9"),
                       gauche = integer()))
      pc <- g$par[order(-g$par$effectif), ]
      H <- c(H, .ty_table(data.frame(pc$essence, .fr(pc$precision, 2), .fr(pc$rappel, 2), .fr(pc$f1, 2), .fr(pc$effectif, 0)),
                          c("Essence", "Pr\u00e9cision", "Rappel", "F1", "Effectif"), largeurs = c(2.4, 1, 1, 1, 1)),
             .ty_image(.fig_confusion(tmp, confusions[[i]], paste0("confusion_", i)), "85%"),
             .ty_note("Matrice de confusion, en pourcentage de chaque essence de r\u00e9f\u00e9rence (lignes). La diagonale donne le rappel."))
    }
    faibles <- glob$par$essence[glob$par$rappel < 0.5]
    if (length(faibles)) {
      H <- c(H, .ty_p("*Essences mal reconnues* (rappel inf\u00e9rieur \u00e0 0,5) : ", .ty(paste(faibles, collapse = ", ")),
                      ". Leur absence sur la carte ne prouve pas leur absence sur le terrain."))
    }
    if (bdf) H <- c(H, .ty_note("La validation mesure l'accord avec la BD For\u00eat sur des blocs que le mod\u00e8le n'a pas appris. Elle ne mesure pas l'accord avec le terrain."))
  } else {
    manque <- c(manque, "les matrices de confusion")
  }
  if (!is.null(lidar)) {
    r <- lidar$summary
    g <- lidar$gain
    H <- c(H, .ty_h2("Apport du LiDAR HD"),
           .ty_p(sprintf("Validation crois\u00e9e par carr\u00e9s sur les %s points couverts par le LiDAR HD : les deux mod\u00e8les sont jug\u00e9s sur les m\u00eames points. Le LiDAR ajoute %s points de pr\u00e9cision \u00e9quilibr\u00e9e (intervalle \u00e0 95 %% : %s \u00e0 %s).",
                         .fr(r$n_patches[1], 0), .fr(100 * g$gain, 1), .fr(100 * g$gain_low, 1), .fr(100 * g$gain_high, 1))),
           .ty_table(data.frame(r$model, .pct(r$bacc, 1), sprintf("%s \u00e0 %s", .pct(r$bacc_low, 1), .pct(r$bacc_high, 1)), .pct(r$oa, 1)),
                     c("Mod\u00e8le", "Pr\u00e9cision \u00e9quilibr\u00e9e", "Intervalle \u00e0 95 %", "Pr\u00e9cision globale"),
                     largeurs = c(2, 1.3, 1.5, 1.3)))
    bc <- lidar$by_class
    a <- bc[bc$model == "AlphaEarth", ]
    b <- bc[bc$model != "AlphaEarth", ]
    b <- b[match(a$class, b$class), ]
    o <- order(-(b$recall - a$recall))
    H <- c(H, .ty_table(data.frame(a$class[o], .fr(a$recall[o], 2), .fr(b$recall[o], 2),
                                   sub("\\.", ",", sprintf("%+.0f", 100 * (b$recall[o] - a$recall[o]))), .fr(a$n_patches[o], 0)),
                        c("Essence", "Rappel AlphaEarth", "Rappel avec LiDAR", "Gain (points)", "Points"),
                        largeurs = c(2.4, 1.1, 1.1, 1, 0.8)),
           .ty_note("Le gain porte surtout sur les essences dont la structure du couvert diff\u00e8re : il est \u00e0 lire essence par essence."))
  }

  # 4. Dimensions
  if (!is.null(importance)) {
    t <- importance
    H <- c(H, .ty_h1("4. Dimensions AlphaEarth les plus utiles"),
           .ty_p("Les dimensions n'ont pas de signification physique publi\u00e9e. Ce classement dit seulement lesquelles servent au mod\u00e8le : part dans la for\u00eat al\u00e9atoire, perte de pr\u00e9cision quand la dimension est m\u00e9lang\u00e9e, et \u00e9cart entre une essence et les autres, en \u00e9carts-types."),
           .ty_image(.fig_importance(tmp, t), "72%"))
    cumul <- cumsum(sort(t$rf, decreasing = TRUE))
    H <- c(H, .ty_note(sprintf("%d dimensions portent la moiti\u00e9 de l'importance du mod\u00e8le et %d en portent 90 %%. M\u00e9langer une seule dimension co\u00fbte plus de 0,5 point de pr\u00e9cision \u00e9quilibr\u00e9e pour %d d'entre elles.",
                                sum(cumul < 0.5) + 1L, sum(cumul < 0.9) + 1L, sum(t$loss > 0.005))))
    ess <- sub("^gap_", "", grep("^gap_", names(t), value = TRUE))
    noms <- stats::setNames(model$classes %||% classes, .nom_colonne(model$classes %||% classes))
    lig <- do.call(rbind, lapply(ess, function(n) {
      e <- t[[paste0("gap_", n)]]
      o <- order(-abs(e))[1:4]
      p <- t[[paste0("loss_", n)]]
      op <- order(-p)[1:3]
      op <- op[p[op] >= 0.005]
      data.frame(noms[[n]] %||% n,
                 paste(sprintf("%s (%s)", t$dimension[o], sub("\\.", ",", sprintf("%+.1f", e[o]))), collapse = ", "),
                 if (length(op)) paste(sprintf("%s (%s)", t$dimension[op], .fr(p[op], 2)), collapse = ", ") else "aucune \u00e0 elle seule")
    }))
    H <- c(H, .ty_table(lig, c("Essence", "Dimensions les plus distinctives (\u00e9cart en \u00e9carts-types)", "Perte de rappel au m\u00e9lange"),
                        gauche = 1:3, largeurs = c(1.5, 2.6, 1.9)))
  }

  # 5. Carte
  H <- c(H, .ty_saut(), .ty_h1("5. Carte des essences"),
         .ty_image(.fig_carte(tmp, lisse, parcelles, classes, s_lisse, "carte_lissee", "Essence (carte liss\u00e9e)")),
         .ty_note(sprintf("Carte liss\u00e9e, en Lambert-93. Le lissage a chang\u00e9 l'essence de %s des pixels class\u00e9s. Les zones blanches sont hors du masque for\u00eat ou hors de la zone.",
                          .pct(prod$part_pixels_modifies_par_lissage, 1))),
         .ty_image(.fig_brute_confiance(tmp, carte, parcelles, classes)))
  tot <- sum(s_brut)
  ordre <- names(classes)[order(-s_brut)]
  ordre <- ordre[s_brut[ordre] > 0 | s_lisse[ordre] > 0]
  lig <- do.call(rbind, lapply(ordre, function(k) {
    c0 <- conf[!is.na(cl) & cl == as.integer(k)]
    data.frame(classes[[k]], .fr(s_brut[[k]], 1), .pct(s_brut[[k]] / tot, 1), .fr(s_lisse[[k]], 1),
               if (length(c0)) .fr(mean(c0, na.rm = TRUE), 0) else "-",
               if (length(c0)) .pct(mean(c0 < .SEUIL_CONF, na.rm = TRUE)) else "-")
  }))
  c0 <- conf[!is.na(cl)]
  lig <- rbind(lig, stats::setNames(data.frame("Total", .fr(tot, 1), "100\u00a0%", .fr(sum(s_lisse), 1),
                                               .fr(mean(c0, na.rm = TRUE), 0), .pct(mean(c0 < .SEUIL_CONF, na.rm = TRUE))), names(lig)))
  H <- c(H, .ty_h2("Surfaces et confiance par essence"),
         .ty_table(lig, c("Essence", "Surface (ha)", "Part", "Surface liss\u00e9e (ha)", "Confiance moyenne",
                          sprintf("Pixels peu s\u00fbrs (confiance < %d)", .SEUIL_CONF)),
                   largeurs = c(2.2, 1, 0.8, 1.2, 1.1, 1.5), total = TRUE))

  # 6. Parcelles
  dom <- if ("essence_dominante_aef" %in% names(parcelles)) "essence_dominante_aef" else "essence_dominante"
  p <- sf::st_drop_geometry(parcelles)
  ident <- names(p)[tolower(names(p)) %in% c("id", "identifiant", "nom", "name", "numero", "num", "code",
                                             "parcelle", "idu", "ug", "ugf", "label")][1]
  p$id_ <- if (is.na(ident)) as.character(seq_len(nrow(p))) else as.character(p[[ident]])
  p <- p[order(-p$surface_classee_ha), ]
  n_for <- sum(p$surface_classee_ha > 0)
  H <- c(H, .ty_h1("6. Synth\u00e8se par parcelle"),
         .ty_p(sprintf("%d parcelle%s, dont %d avec de la for\u00eat class\u00e9e. Les surfaces sont calcul\u00e9es sur la carte non liss\u00e9e.",
                       nrow(p), if (nrow(p) > 1) "s" else "", n_for),
               if (nrow(p) > 30) sprintf(" Le tableau montre les 30 plus \u00e9tendues ; le fichier %s les contient toutes, avec la surface par essence.", .ty(fichiers$parcelles))
               else sprintf(" Le fichier %s ajoute la surface par essence.", .ty(fichiers$parcelles))),
         .ty_table(data.frame(p$id_, .fr(p$surface_parcelle_ha, 2), .fr(p$surface_classee_ha, 2),
                              ifelse(is.na(p[[dom]]), "-", p[[dom]]),
                              ifelse(is.na(p$part_dominante_pct), "-", paste0(.fr(p$part_dominante_pct, 0), "\u00a0%")),
                              ifelse(is.na(p$part_feuillus_pct), "-", paste0(.fr(p$part_feuillus_pct, 0), "\u00a0%")),
                              .fr(p$confiance_moyenne, 0))[seq_len(min(30, nrow(p))), ],
                   c("Parcelle", "Surface (ha)", "Class\u00e9e (ha)", "Essence dominante", "Part", "Feuillus", "Confiance"),
                   gauche = c(1, 4), largeurs = c(1.6, 1, 1, 2, 0.7, 0.8, 0.9)))

  # 7. Controles
  H <- c(H, .ty_h1("7. Contr\u00f4les sur la zone"))
  if (!is.null(purs)) {
    c0 <- purs[purs$connu, ]
    if (nrow(c0)) {
      c0 <- c0[order(-c0$surface), ]
      d <- data.frame(c0$type, .fr(c0$surface, 1), .fr(c0$juste, 1), .pct(ifelse(c0$surface > 0, c0$juste / c0$surface, NA)))
      d <- rbind(d, stats::setNames(data.frame("Ensemble", .fr(sum(c0$surface), 1), .fr(sum(c0$juste), 1),
                                               .pct(sum(c0$juste) / sum(c0$surface))), names(d)))
      H <- c(H, .ty_h2("Accord avec les peuplements purs de la BD For\u00eat"),
             .ty_table(d, c("Poste BD For\u00eat", "Surface class\u00e9e (ha)", "Dans la bonne essence (ha)", "Accord"),
                       largeurs = c(3, 1.2, 1.4, 0.8), total = TRUE))
    }
    inc <- purs[!purs$connu, ]
    if (nrow(inc)) {
      H <- c(H, .ty_note("Postes purs pr\u00e9sents sur la zone mais absents du mod\u00e8le : ",
                         .ty(paste(sprintf("%s (%s ha)", inc$essence, .fr(inc$surface, 1)), collapse = ", ")), "."))
    }
    if (length(a_priori)) {
      H <- c(H, .ty_p("*Contr\u00f4le non ind\u00e9pendant.* La BD For\u00eat V2 sert aussi \u00e0 faire la carte : ",
                      paste(a_priori, collapse = " et "), if (length(a_priori) > 1) " p\u00e8sent" else " p\u00e8se",
                      " sur les probabilit\u00e9s. L'accord ci-dessus est donc flatteur et ne mesure pas l'exactitude de la carte."))
    }
    if (bdf) H <- c(H, .ty_note("La zone n'a pas servi \u00e0 l'apprentissage. Ce contr\u00f4le reste fait contre la BD For\u00eat, r\u00e9f\u00e9rence ancienne (2007 \u00e0 2018) o\u00f9 \u00ab pur \u00bb tol\u00e8re un quart d'autres essences."))
  }
  if (!is.null(check$bdforet)) {
    t <- .reduire_colonnes(check$bdforet)
    H <- c(H, .ty_h2("Surface par poste BD For\u00eat et par essence pr\u00e9dite (ha)"),
           .ty_table(.formater_croise(t), c("Poste BD For\u00eat", names(t)[-1]),
                     largeurs = c(3, rep(1, ncol(t) - 1)), total = TRUE, serre = TRUE))
  } else {
    manque <- c(manque, "le croisement avec la BD For\u00eat (aef_check_species_map)")
  }
  if (!is.null(check$oso)) {
    t <- .reduire_colonnes(check$oso)
    H <- c(H, .ty_h2("Surface par classe OSO et par essence pr\u00e9dite (ha)"),
           .ty_table(.formater_croise(t), c("Classe OSO", names(t)[-1]),
                     largeurs = c(2.4, rep(1, ncol(t) - 1)), total = TRUE, serre = TRUE))
  }
  if (!is.null(check$oso_agreement)) {
    a <- check$oso_agreement
    accord <- attr(a, "agreement_in_forest")
    H <- c(H, .ty_h2("Accord feuillus / r\u00e9sineux avec OSO"),
           .ty_table(data.frame(a$case, .fr(a$surface_ha, 1), .pct(a$share)), c("Cas", "Surface (ha)", "Part"),
                     largeurs = c(3, 1, 0.8)),
           .ty_note(if (!is.null(accord) && !is.na(accord)) sprintf("Sur les pixels que OSO classe en for\u00eat, la carte s'accorde avec OSO \u00e0 %s. ", .pct(accord)) else "",
                    "OSO ne distingue que feuillus et conif\u00e8res : ce contr\u00f4le ne dit rien de l'essence."))
  }

  # 8. Limites
  lim <- c(
    "*Peuplements m\u00e9lang\u00e9s.* Le mod\u00e8le n'a appris que des peuplements purs. Dans un m\u00e9lange, il donne une seule essence par pixel, \u00e0 lire comme l'essence dominante probable.",
    "*Essences absentes ou rares.* Une essence sans \u00e9tiquettes ne peut pas \u00eatre pr\u00e9dite ; une essence peu repr\u00e9sent\u00e9e est souvent rang\u00e9e dans une essence voisine.",
    "*Confiance.* Elle mesure l'accord entre les arbres du mod\u00e8le, pas la probabilit\u00e9 d'avoir raison sur le terrain.",
    "*Embeddings annuels.* Chaque vecteur r\u00e9sume une ann\u00e9e enti\u00e8re ; la carte ne date aucun \u00e9v\u00e9nement.")
  if (!is.null(lidar)) lim <- c(lim, "*LiDAR HD.* Les vols datent de 2021 \u00e0 2026 et pas de l'ann\u00e9e des embeddings : une coupe ou une plantation faite entre-temps brouille la pr\u00e9diction. Les vols ont lieu avec ou sans feuilles selon les r\u00e9gions ; le mod\u00e8le l'a appris, mais un vol d'hiver distingue moins bien certains feuillus.")
  if (nat) lim <- c("*Transposition.* Le mod\u00e8le national reconna\u00eet mieux une essence dans une r\u00e9gion o\u00f9 il en a vu : sur une grande r\u00e9gion absente de l'apprentissage, la pr\u00e9cision \u00e9quilibr\u00e9e baisse d'environ 20 points.", lim)
  lim <- c(if (bdf && v3) "*R\u00e9f\u00e9rences li\u00e9es.* \u00c9tiquettes, validation et contr\u00f4le viennent tous de la BD For\u00eat, V2 (photo-interpr\u00e9tation de 2007 \u00e0 2018) ou v3 (produite avec de l'IA). Des placettes de terrain restent n\u00e9cessaires pour juger la carte."
           else if (bdf) "*R\u00e9f\u00e9rence unique.* \u00c9tiquettes, validation et contr\u00f4le viennent tous de la BD For\u00eat V2 (photo-interpr\u00e9tation de 2007 \u00e0 2018). Des placettes de terrain restent n\u00e9cessaires pour juger la carte."
           else "*Effet de r\u00e9gion.* PureForest couvre surtout le sud de la France. Les embeddings d\u00e9crivent aussi le climat et la station : un bon score de validation ne garantit pas une bonne carte ailleurs.", lim)
  H <- c(H, .ty_h1("8. Limites"), .ty_puces(lim))
  if (length(manque)) H <- c(H, .ty_note("\u00c9l\u00e9ments absents de ce rapport : ", .ty(paste(manque, collapse = " ; ")), "."))

  # 9. Fichiers
  H <- c(H, .ty_h1("9. Fichiers produits"),
         .ty_table(data.frame(
           c(fichiers$essences, fichiers$confiance, fichiers$essences_lissee, fichiers$polygones, fichiers$parcelles, "*.qml"),
           c("Essence par pixel, Lambert-93, 10 m (255 = non class\u00e9)",
             "Confiance du mod\u00e8le de 0 \u00e0 100 (0 = non class\u00e9)",
             "Carte liss\u00e9e : filtre majoritaire et surface minimale",
             sprintf("%s polygones de la carte liss\u00e9e, avec essence, surface et confiance", .fr(prod$nombre_polygones, 0)),
             "Parcelles avec essence dominante, part de feuillus, confiance et surface par essence",
             "Styles QGIS, charg\u00e9s automatiquement avec la couche du m\u00eame nom")),
           c("Fichier", "Contenu"), gauche = 1:2, largeurs = c(1.6, 2.6)),
         .ty_note("Dossier : ", .ty(normalizePath(products))),
         .ty_note(.ty(aef_info()$attribution), " Licence CC-BY 4.0. BD For\u00eat V2 et PureForest : IGN, Licence Ouverte 2.0. OSO : CESBIO, Theia."))

  .ecrire_rapport(H, tmp, file, sprintf("Carte des essences \u00b7 %s \u00b7 %s", zone_name, annee))
}

.ecrire_rapport <- function(H, tmp, file, pied, paysage = FALSE) {
  typ <- file.path(tmp, "rapport.typ")
  writeLines(enc2utf8(.ty_document(H, pied, pied, paysage)), typ, useBytes = TRUE)
  dir.create(dirname(normalizePath(file, mustWork = FALSE)), recursive = TRUE, showWarnings = FALSE)
  out <- file.path(tmp, "rapport.pdf")
  .ty_compiler(typ, out)
  file.copy(out, file, overwrite = TRUE)
  cli::cli_alert_success("Written: {.file {file}}")
  invisible(file)
}

# Mesures globales et par essence d'une matrice de confusion (lignes = reference).
.metriques <- function(m) {
  m <- as.matrix(m)
  vrai <- rowSums(m)
  pred <- colSums(m)
  juste <- diag(m)
  rappel <- ifelse(vrai > 0, juste / vrai, NA)
  prec <- ifelse(pred > 0, juste / pred, 0)
  f1 <- ifelse(!is.na(rappel) & prec + rappel > 0, 2 * prec * rappel / (prec + rappel), 0)
  pr <- vrai > 0
  list(global = list(oa = sum(juste) / sum(m), bacc = mean(rappel[pr]), f1_macro = mean(f1[pr]),
                     f1_pondere = sum(f1[pr] * vrai[pr]) / sum(vrai[pr]), n = sum(m)),
       par = data.frame(essence = rownames(m), precision = prec, rappel = rappel, f1 = f1,
                        effectif = vrai)[pr, ])
}

# Postes mono-essence de la BD Foret : surface classee et surface dans la bonne essence.
.accord_purs <- function(croise, merges, du_modele) {
  fus <- list()
  for (r in merges) {
    m <- regmatches(r, regexec("^(.+?)\\s*->\\s*(.+)$", r))[[1]]
    if (length(m) == 3) for (a in strsplit(m[2], "\\s*\\+\\s*")[[1]]) fus[[tolower(trimws(a))]] <- trimws(m[3])
  }
  cols <- setdiff(names(croise), c(names(croise)[1], "TOTAL"))
  croise <- croise[croise[[1]] != "TOTAL", ]
  du_modele <- tolower(du_modele)
  lig <- lapply(seq_len(nrow(croise)), function(i) {
    tfv <- croise[[1]][i]
    s <- trimws(gsub("[\u2018\u2019\u00b4`]", "'", tfv))
    if (!grepl("^For[\u00eae]t\\s+ferm[\u00e9e]e", s, ignore.case = TRUE, perl = TRUE) ||
        grepl("m[\u00e9e]lange", s, ignore.case = TRUE, perl = TRUE) ||
        !grepl("\\bpurs?\\b", s, ignore.case = TRUE, perl = TRUE)) return(NULL)
    nom <- .nettoyer_nom(gsub("\\bpurs?\\b", "", sub("^For[\u00eae]t\\s+ferm[\u00e9e]e\\s+(de\\s+|d'\\s*|\u00e0\\s+)?", "", s,
                                                    ignore.case = TRUE, perl = TRUE), ignore.case = TRUE, perl = TRUE))
    att <- unique(tolower(c(nom, fus[[tolower(nom)]], .PUREFOREST_NOMS[[tolower(nom)]])))
    cibles <- cols[tolower(cols) %in% att]
    data.frame(type = tfv, essence = nom, surface = sum(unlist(croise[i, cols])),
               juste = if (length(cibles)) sum(unlist(croise[i, cibles])) else 0,
               connu = any(att %in% du_modele))
  })
  lig <- do.call(rbind, lig)
  if (is.null(lig) || !nrow(lig)) NULL else lig
}

# Garde les `maxi` colonnes les plus etendues d'un tableau croise, regroupe les autres.
.reduire_colonnes <- function(t, maxi = 5) {
  corps <- t[, setdiff(names(t), c(names(t)[1], "TOTAL")), drop = FALSE]
  if (ncol(corps) <= maxi) return(t)
  hors_total <- t[[1]] != "TOTAL"
  ordre <- names(sort(colSums(corps[hors_total, , drop = FALSE]), decreasing = TRUE))
  out <- data.frame(t[[1]], corps[, ordre[1:maxi]], check.names = FALSE)
  names(out)[1] <- names(t)[1]
  out[["Autres essences"]] <- rowSums(corps[, ordre[-(1:maxi)], drop = FALSE])
  out$TOTAL <- rowSums(corps)
  out
}

.formater_croise <- function(t) {
  d <- t
  for (j in seq_along(d)[-1]) d[[j]] <- .fr(d[[j]], 1)
  d
}

# --------------------------------------------------------------- figures ---

.fig_etiquettes <- function(tmp, labels, zone) {
  pts <- sf::st_transform(labels, 2154)
  z <- sf::st_transform(zone, 2154)
  xy <- sf::st_coordinates(pts)
  .figure(tmp, "etiquettes", 6.3, 4.6, {
    graphics::par(mar = c(1.5, 0.5, 0.5, 9))
    plot(sf::st_geometry(z), border = NA, xlim = range(xy[, 1]), ylim = range(xy[, 2]))
    k <- as.integer(pts$class) - 1L
    graphics::points(xy, pch = 16, cex = 0.25, col = .couleur(k))
    plot(sf::st_geometry(z), border = .ENCRE, lwd = 0.9, add = TRUE)
    graphics::box(col = .AXE)
    .echelle(graphics::par("usr"))
    graphics::legend("left", inset = c(1.01, 0), xpd = NA, bty = "n", pch = 16, pt.cex = 1.2,
                     col = .couleur(seq_len(nlevels(pts$class)) - 1L), legend = levels(pts$class),
                     title = "Essence de l'\u00e9tiquette", title.col = .GRIS, text.col = .ENCRE, cex = 0.85)
  })
}

.fig_confusion <- function(tmp, m, nom) {
  m <- as.matrix(m)
  garde <- rowSums(m) > 0
  cols <- colnames(m)[colnames(m) %in% rownames(m)[garde] | colSums(m) > 0]
  part <- m[garde, cols, drop = FALSE]
  part <- part / rowSums(part)
  n <- nrow(part)
  k <- ncol(part)
  rampe <- grDevices::colorRampPalette(.BLEUS)(101)
  .figure(tmp, nom, min(6.6, 1.9 + 0.42 * k) + 1.2, min(6, 1.3 + 0.36 * n) + 1, {
    # Noms longs sur deux lignes, marges a la mesure des etiquettes.
    coupe <- function(x) vapply(x, function(z) paste(strwrap(z, 16), collapse = "\n"), "")
    et_x <- coupe(cols)
    et_y <- coupe(rev(rownames(part)))
    marge <- function(e) max(graphics::strwidth(e, units = "inches", cex = 0.85)) / graphics::par("csi")
    mb <- max(5, marge(et_x) + 2.8)
    mg <- max(6, marge(et_y) + 2.8)
    graphics::par(mar = c(mb, mg, 0.5, 0.5))
    graphics::image(seq_len(k), seq_len(n), t(part[n:1, , drop = FALSE]), col = rampe, zlim = c(0, 1),
                    axes = FALSE, xlab = "", ylab = "")
    graphics::abline(v = seq_len(k + 1) - 0.5, h = seq_len(n + 1) - 0.5, col = "white", lwd = 1.2)
    for (i in seq_len(n)) for (j in seq_len(k)) {
      v <- part[i, j]
      if (v >= 0.005) graphics::text(j, n + 1 - i, round(100 * v), cex = 0.75,
                                     col = if (v > 0.55) "white" else .ENCRE)
    }
    graphics::axis(1, seq_len(k), et_x, las = 2, tick = FALSE, cex.axis = 0.85, padj = 0.5)
    graphics::axis(2, seq_len(n), et_y, las = 1, tick = FALSE, cex.axis = 0.85)
    graphics::mtext("Essence pr\u00e9dite", 1, mb - 1, col = .GRIS, cex = 0.8)
    graphics::mtext("Essence de r\u00e9f\u00e9rence", 2, mg - 1, col = .GRIS, cex = 0.8)
  })
}

.fig_importance <- function(tmp, t) {
  d <- utils::head(t[order(-t$rf), ], 15)
  d <- d[nrow(d):1, ]
  .figure(tmp, "importance", 5.2, 3.3, {
    graphics::par(mar = c(2, if (any(nchar(d$dimension) > 3)) 5.5 else 3, 0.5, 0.5))
    b <- graphics::barplot(d$rf, horiz = TRUE, names.arg = d$dimension, las = 1, border = NA,
                           col = .couleur(0), xlim = c(0, max(d$rf) * 1.18), axes = FALSE,
                           cex.names = 0.85, space = 0.45)
    graphics::text(d$rf, b, paste0(" ", .fr(100 * d$rf, 1), " %"), adj = 0, cex = 0.75)
    graphics::mtext("Part de l'importance dans la for\u00eat al\u00e9atoire", 1, 0.5, col = .GRIS, cex = 0.8)
  })
}

.rgb_carte <- function(r, classes, replier = character()) {
  v <- terra::values(r, mat = FALSE)
  col <- rep(NA_character_, length(v))
  for (k in names(classes)) col[!is.na(v) & v == as.integer(k)] <- if (k %in% replier) "#9e9e9e" else .couleur(k)
  col
}

.trace_carte <- function(r, couleurs) {
  e <- as.vector(terra::ext(r))
  m <- matrix(couleurs, terra::nrow(r), terra::ncol(r), byrow = TRUE)
  m[is.na(m)] <- "#ffffff00"
  plot(NA, xlim = e[1:2], ylim = e[3:4], asp = 1, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  graphics::rasterImage(grDevices::as.raster(m), e[1], e[3], e[2], e[4], interpolate = FALSE)
  e
}

.fig_carte <- function(tmp, r, zone, classes, surfaces, nom, titre) {
  pres <- names(classes)[surfaces > 0]
  replier <- if (length(pres) > 8) pres[order(-surfaces[pres])][-(1:8)] else character()
  rap <- terra::nrow(r) / terra::ncol(r)
  .figure(tmp, nom, 6.3, min(6.6, max(2.6, 6.3 * 0.72 * rap)), {
    g <- setdiff(pres, replier)
    lab <- sprintf("%s  (%s ha)", classes[g], .fr(surfaces[g], 1))
    col <- .couleur(g)
    if (length(replier)) {
      lab <- c(lab, sprintf("Autres essences  (%s ha)", .fr(sum(surfaces[replier]), 1)))
      col <- c(col, "#9e9e9e")
    }
    # Marge a la mesure de la legende : les noms longs etaient coupes.
    large <- max(graphics::strwidth(c(lab, titre), units = "inches", cex = 0.85)) + 0.45
    graphics::par(mar = c(1.5, 0.3, 0.3, 0.3))
    graphics::par(mai = replace(graphics::par("mai"), 4, large))
    e <- .trace_carte(r, .rgb_carte(r, classes, replier))
    plot(sf::st_geometry(sf::st_transform(zone, terra::crs(r))), border = .ENCRE, lwd = 0.5, add = TRUE)
    graphics::box(col = .AXE)
    .echelle(e)
    graphics::legend("left", inset = c(1.01, 0), xpd = NA, bty = "n", fill = col, border = NA,
                     legend = lab, title = titre, title.col = .GRIS, text.col = .ENCRE, cex = 0.85)
  })
}

.fig_brute_confiance <- function(tmp, carte, zone, classes) {
  rap <- terra::nrow(carte) / terra::ncol(carte)
  z <- sf::st_geometry(sf::st_transform(zone, terra::crs(carte)))
  rampe <- grDevices::colorRampPalette(.BLEUS[-1])(101)
  .figure(tmp, "brute_confiance", 6.6, min(4.6, max(2.2, 3.1 * rap + 0.5)), {
    graphics::layout(matrix(1:3, 1), widths = c(1, 1, 0.12))
    graphics::par(mar = c(0.3, 0.3, 1.4, 0.3))
    .trace_carte(carte[["class"]], .rgb_carte(carte[["class"]], classes))
    plot(z, border = .ENCRE, lwd = 0.4, add = TRUE)
    graphics::box(col = .AXE)
    graphics::title("Carte avant lissage", adj = 0, cex.main = 0.9, font.main = 1, col.main = .ENCRE)
    v <- terra::values(carte[["confidence"]], mat = FALSE)
    .trace_carte(carte[["confidence"]], ifelse(is.na(v), NA, rampe[pmin(pmax(round(v), 0), 100) + 1]))
    plot(z, border = .ENCRE, lwd = 0.4, add = TRUE)
    graphics::box(col = .AXE)
    graphics::title("Confiance du mod\u00e8le (0 \u00e0 100)", adj = 0, cex.main = 0.9, font.main = 1, col.main = .ENCRE)
    graphics::par(mar = c(2, 0.3, 2, 2.5))
    graphics::image(1, 0:100, matrix(0:100, 1), col = rampe, axes = FALSE, xlab = "", ylab = "")
    graphics::axis(4, seq(0, 100, 20), las = 1, tick = FALSE, cex.axis = 0.8)
  })
}
