# Met un modele appris au format livre, sans le reapprendre : appel et chemins
# retires, foret compacte, sources et licences, controle de ce qui part.
#   Rscript data-raw/modele_finaliser.R <entree.rds> <sortie.rds>
# (appele aussi par modele_essences_national.R).

finaliser <- function(livre, sortie) {
  livre$format <- 2L
  livre$model$model$call <- NULL
  livre$model$ids <- NULL
  rf <- livre$model$model
  compacte <- .compacter_foret(rf)
  for (i in seq_along(rf$forest$terminal.class.counts)) {
    stopifnot(identical(.developper(compacte$forest$feuilles[[i]]), rf$forest$terminal.class.counts[[i]]))
  }
  livre$model$model <- compacte
  # Licences lues le 29/12/2026 aux adresses donnees ; « non verifie » sinon.
  livre$sources <- data.frame(
    nom = c("AlphaEarth Foundations Satellite Embedding (signatures 2020 \u00e0 2024)",
            "BD For\u00eat V2 (IGN), couverture d\u00e9clar\u00e9e 2006 \u00e0 2022",
            "BD For\u00eat V3 (IGN), archives de test, d\u00e9partements pilotes, \u00e9dition 2026-01-01",
            "OSO 2023 (CESBIO / Theia), filtre des points d'apprentissage"),
    licence = c("CC BY 4.0", "Licence Ouverte 2.0",
                "non v\u00e9rifi\u00e9 pour l'\u00e9dition 2026-01-01 (le jeu de test de juin 2026 est en Licence Ouverte 2.0)",
                "ODbL 1.0 \u00e0 la diffusion d'origine, redistribu\u00e9e en Licence Ouverte 2.0 ; non v\u00e9rifi\u00e9 chez Theia"),
    attribution = c(aef_info()$attribution, "IGN, BD For\u00eat V2", "IGN, BD For\u00eat V3 (test)",
                    "OSO - THEIA / CES OSO"),
    adresse = c("https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_SATELLITE_EMBEDDING_V1_ANNUAL",
                "https://www.data.gouv.fr (BD For\u00eat)",
                "https://www.data.gouv.fr/datasets/jeu-de-donnees-test-bd-foret-v3-juin-2026-beta",
                "doi:10.57745/UZ2NJ7"))
  .controler_modele(livre)
  saveRDS(livre, sortie)
  message("md5 : ", tools::md5sum(sortie), " ; ", round(file.size(sortie) / 1e6), " Mo")
}

if (any(grepl("modele_finaliser", commandArgs()))) {
  pkgload::load_all(quiet = TRUE)
  a <- commandArgs(trailingOnly = TRUE)
  finaliser(readRDS(a[1]), a[2])
}
