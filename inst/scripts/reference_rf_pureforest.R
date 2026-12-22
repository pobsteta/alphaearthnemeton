#!/usr/bin/env Rscript
# Reference RF + AlphaEarth sur PureForest : le score que MAESTRO doit battre.
#
#   Rscript reference_rf_pureforest.R sortie=data/rf_pureforest essai=TRUE
#   Rscript reference_rf_pureforest.R sortie=data/rf_pureforest annee=2023
#
# essai=TRUE : 3 forets par essence et par jeu, pour verifier la chaine.
# Relancer la meme commande apres une coupure reprend grace au cache.

library(alphaearthnemeton)

args <- list(sortie = "data/rf_pureforest", annee = "2023", essai = "FALSE",
             plis = "5", arbres = "500")
recus <- strsplit(commandArgs(trailingOnly = TRUE), "=", fixed = TRUE)
for (a in recus) {
  if (length(a) != 2 || !a[1] %in% names(args)) {
    stop("Argument inconnu : ", paste(a, collapse = "="), ". Attendus : ",
         paste0(names(args), "=", collapse = " "))
  }
  args[[a[1]]] <- a[2]
}
annee <- as.integer(args$annee)
essai <- as.logical(args$essai)
dossier <- args$sortie
dir.create(dossier, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(600, getOption("timeout")))

telecharger <- function(nom) {
  f <- file.path(dossier, nom)
  if (!file.exists(f)) {
    tmp <- paste0(f, ".part")
    url <- paste0("https://huggingface.co/datasets/IGNF/PureForest/resolve/main/metadata/", nom)
    if (utils::download.file(url, tmp, mode = "wb") != 0) stop("Echec : ", url)
    file.rename(tmp, f)
  }
  f
}
patchs <- pureforest_patches(telecharger("PureForest-patches.gpkg"),
                             telecharger("PureForest-patches.csv"))
message(nrow(patchs), " patchs, ", length(unique(patchs$forest)), " forets")

if (essai) {
  set.seed(1)
  forets <- unique(sf::st_drop_geometry(patchs)[, c("forest", "class", "split")])
  forets <- forets[sample.int(nrow(forets)), ]
  rang <- stats::ave(seq_len(nrow(forets)), forets$class, forets$split, FUN = seq_along)
  patchs <- patchs[patchs$forest %in% forets$forest[rang <= 3], ]
  message("Essai : ", nrow(patchs), " patchs")
}

emb <- aef_extract(patchs, year = annee)
donnees <- cbind(sf::st_drop_geometry(patchs), emb)
suffixe <- paste0(annee, if (essai) "_essai")
saveRDS(donnees, file.path(dossier, sprintf("embeddings_%s.rds", suffixe)))

res <- aef_rf_benchmark(donnees, folds = as.integer(args$plis),
                        trees = as.integer(args$arbres))
for (n in names(res)) {
  utils::write.csv(res[[n]], file.path(dossier, sprintf("%s_%s.csv", n, suffixe)),
                   row.names = FALSE)
}

arrondir <- function(d) {
  num <- vapply(d, is.double, logical(1))
  d[num] <- lapply(d[num], round, 3)
  d
}
print(arrondir(res$summary), row.names = FALSE)
print(arrondir(res$by_class), row.names = FALSE)
message("Hasard (bacc) : ", round(1 / nlevels(donnees$class), 3))
message("Resultats : ", normalizePath(dossier))
message(aef_info()$attribution)
