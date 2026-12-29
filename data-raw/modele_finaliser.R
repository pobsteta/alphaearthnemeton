# Convertit un modele deja appris au format livre (voir R/modele_finaliser.R).
#   Rscript data-raw/modele_finaliser.R <entree.rds> <sortie.rds>
pkgload::load_all(quiet = TRUE)
a <- commandArgs(trailingOnly = TRUE)
.finaliser_modele(readRDS(a[1]), a[2])
