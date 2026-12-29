# Modele national des essences livre avec la version publiee (voir aef_event_map()).
# Reglages de la carte de Couchey : annees 2020 a 2024, 500 arbres, reseaux=3,
# BD Foret V2 et V3, sans les classes « Autre ... » ni les codes LA4 et LA6.
# Aucun point n'est ecarte pres d'une zone : un controle local sur ce modele
# n'est donc pas independant de son apprentissage.
#
#   Rscript data-raw/modele_essences_national.R <data/national> <data/v3> <sortie>
pkgload::load_all(quiet = TRUE)
a <- commandArgs(trailingOnly = TRUE)
annees <- 2020:2024
lire <- function(dossier, prefixe) {
  t <- lapply(file.path(dossier, sprintf("%s%s.rds", prefixe, annees)), readRDS)
  aef_bind_years(stats::setNames(t, annees))
}
donnees <- lire(a[1], "embeddings_")
v3 <- lire(a[2], "embeddings_v3_")
for (n in setdiff(names(v3), names(donnees))) donnees[[n]] <- NA
donnees$class <- as.character(donnees$class)
v3$class <- as.character(v3$class)
donnees <- rbind(donnees, v3[, names(donnees)])
donnees <- donnees[!donnees$code_tfv %in% c("LA4", "LA6"), ]
donnees <- donnees[!grepl("^Autre", donnees$class), ]
donnees$class <- droplevels(as.factor(donnees$class))
message(nrow(donnees), " points d'apprentissage")

m <- aef_species_model(donnees, trees = 500, networks = 3)
# Ce qui ne sert pas a predire est retire : la carte est la meme.
m$model$predictions <- NULL
m$ids <- NULL
v3_ici <- !is.na(donnees$code_v3)
livre <- list(
  format = 1L, date = format(Sys.Date()), annee = 2024L, model = m,
  code_prior = aef_code_prior(donnees, m$classes, alpha = 0.5),
  neutral = setdiff(unique(as.character(donnees$class[v3_ici])),
                    unique(as.character(donnees$class[!v3_ici]))),
  points = nrow(donnees),
  sources = data.frame(
    nom = c("AlphaEarth Foundations Satellite Embedding (signatures 2020 a 2024)",
            "BD For\u00eat V2 (IGN)", "BD For\u00eat V3 (IGN)"),
    licence = c("CC BY 4.0", "Licence Ouverte Etalab 2.0", "Licence Ouverte Etalab 2.0"),
    attribution = c(aef_info()$attribution, "IGN, BD For\u00eat V2", "IGN, BD For\u00eat V3")))
saveRDS(livre, a[3])
message("md5 : ", tools::md5sum(a[3]), " ; ", round(file.size(a[3]) / 1e6), " Mo")
for (n in names(m$model$forest)) message(n, " : ", round(as.numeric(utils::object.size(m$model$forest[[n]])) / 1e6), " Mo")
