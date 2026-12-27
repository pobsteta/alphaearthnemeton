#!/usr/bin/env Rscript
# Jeu de controle BD Foret v3 : points purs des 67 zones du jeu de test beta de
# l'IGN (juin 2026, WMS, IA brute), avec leurs embeddings AlphaEarth 2020 a
# 2024. Il sert a controler un modele ; l'apprentissage sur la v3 prend les
# cinq departements de reference_bdforet_v3.R.
#
#   Rscript reference_bdforet_v3_zones_test.R donnees=donnees_v3 sortie=data/v3_zones_test
#   Rscript reference_bdforet_v3_zones_test.R donnees=donnees_v3 sortie=data/v3_zones_test \
#     national_npz=essences_suite_national national=data/national
#
# donnees= : clone de la branche donnees/essences-suite du depot
#   (v3_points.csv.gz : points tires a 40 m dans les polygones v3, a plus de
#   20 m des bords, code v3 et code V2 du point ; v3_<annee>.npz : AlphaEarth
#   brut, int8, 64 bandes, -128 = absent).
# Resultat : <sortie>/embeddings_v3_<annee>.rds, au format du jeu national,
#   peuplements purs seulement, plus les colonnes code_v3 et code_v2.
# national_npz= (facultatif) : dossier de national_<annee>.npz (meme ordre que
#   <national>/embeddings_2022.rds) ; ecrit les embeddings_<annee>.rds
#   nationaux qui manquent, pour annees_modele=2020,...,2024.

suppressPackageStartupMessages(library(alphaearthnemeton))

args <- list(donnees = "donnees_v3", sortie = "data/v3_zones_test", national_npz = "",
             national = "data/national", ecart_km = "10")
for (a in strsplit(commandArgs(trailingOnly = TRUE), "=", fixed = TRUE)) {
  if (length(a) != 2 || !a[1] %in% names(args)) {
    stop("Argument inconnu : ", paste(a, collapse = "="), ". Attendus : ",
         paste0(names(args), "=", collapse = " "))
  }
  args[[a[1]]] <- a[2]
}
dir.create(args$sortie, recursive = TRUE, showWarnings = FALSE)
ANS <- 2020:2024

# Lecture d'un tableau .npy (int8, ordre C ou Fortran) dans une archive .npz.
lire_npz <- function(f, nom = "e") {
  d <- tempfile()
  on.exit(unlink(d, recursive = TRUE))
  utils::unzip(f, files = paste0(nom, ".npy"), exdir = d)
  con <- file(file.path(d, paste0(nom, ".npy")), "rb")
  on.exit(close(con), add = TRUE)
  magic <- readBin(con, "raw", 6)
  if (!identical(magic[2:6], charToRaw("NUMPY"))) stop(f, " : pas un tableau numpy.")
  ver <- as.integer(readBin(con, "raw", 2))
  lh <- if (ver[1] == 1) readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little")
        else readBin(con, "integer", 1, size = 4, endian = "little")
  h <- rawToChar(readBin(con, "raw", lh))
  if (!grepl("'descr': '\\|i1'", h)) stop(f, " : int8 attendu.")
  dims <- as.integer(strsplit(sub(".*'shape': \\(([0-9, ]+)\\).*", "\\1", h), ",\\s*")[[1]])
  x <- readBin(con, "integer", prod(dims), size = 1, signed = TRUE)
  matrix(x, nrow = dims[1], ncol = dims[2], byrow = !grepl("'fortran_order': True", h))
}
dims <- function(m) {
  m <- aef_dequantize(m)
  colnames(m) <- sprintf("A%02d", seq_len(ncol(m)) - 1L)
  as.data.frame(m)
}

# Codes v3 des peuplements purs -> classes du jeu national (+ bouleau, saule).
CLASSES <- c("01" = "Ch\u00eanes d\u00e9cidus", "06" = "Ch\u00eanes sempervirents", "09" = "H\u00eatre",
             "10" = "Ch\u00e2taignier", "14" = "Robinier", "19" = "Peupleraie", "12" = "Bouleau",
             "25" = "Saule", "51" = "Pin maritime", "52" = "Pin sylvestre",
             "53" = "Pin laricio ou pin noir", "57" = "Pin d'Alep",
             "58" = "Pin \u00e0 crochets ou pin cembro", "61" = "Sapin ou \u00e9pic\u00e9a",
             "62" = "Sapin ou \u00e9pic\u00e9a", "61-62" = "Sapin ou \u00e9pic\u00e9a",
             "63" = "M\u00e9l\u00e8ze", "64" = "Douglas")
CONIF <- c("51", "52", "53", "57", "58", "61", "62", "61-62", "63", "64")

p <- utils::read.csv(file.path(args$donnees, "v3_points.csv.gz"), colClasses = c(code = "character"))
message(nrow(p), " points v3 dans ", length(unique(p$zone)), " zones")
# Groupes : zones a moins de ecart_km l'une de l'autre (validation croisee par groupe).
b <- do.call(rbind, lapply(split(p, p$zone), function(q) data.frame(zone = q$zone[1],
  x0 = min(q$x), x1 = max(q$x), y0 = min(q$y), y1 = max(q$y))))
e <- 1000 * as.numeric(args$ecart_km)
ecart <- function(a0, a1) pmax(outer(a0, a1, "-"), t(outer(a0, a1, "-")), 0)
proche <- ecart(b$x0, b$x1) < e & ecart(b$y0, b$y1) < e
grp <- seq_len(nrow(b))
repeat {
  g2 <- apply(proche, 1, function(r) min(grp[r]))
  g2 <- g2[g2]
  if (identical(g2, grp)) break
  grp <- g2
}
b$grp <- match(grp, unique(grp))
message(length(unique(b$grp)), " groupes de zones distants de ", args$ecart_km, " km au moins")

garde <- p$code %in% names(CLASSES)
meta <- data.frame(patch_id = sprintf("V3%07d", seq_len(nrow(p))), code_tfv = NA_character_,
                   class = unname(CLASSES[p$code]), conifer = p$code %in% CONIF,
                   carre = sprintf("V3G%02d", b$grp[match(p$zone, b$zone)]),
                   greco = NA_character_, ser = NA_character_, x = p$x, y = p$y,
                   code_v3 = p$code, code_v2 = p$v2code, millesime_v3 = p$mill,
                   stringsAsFactors = FALSE)
meta$forest <- meta$carre
meta <- meta[, c("patch_id", "code_tfv", "class", "conifer", "carre", "forest", "greco", "ser",
                 "x", "y", "code_v3", "code_v2", "millesime_v3")]
for (an in ANS) {
  f <- file.path(args$donnees, sprintf("v3_%d.npz", an))
  m <- lire_npz(f)
  if (nrow(m) != nrow(p)) stop(f, " : ", nrow(m), " lignes pour ", nrow(p), " points.")
  ok <- garde & rowSums(m == -128L) == 0
  t <- cbind(meta[ok, ], dims(m[ok, , drop = FALSE]))
  t$class <- factor(t$class)
  rownames(t) <- NULL
  saveRDS(t, file.path(args$sortie, sprintf("embeddings_v3_%d.rds", an)))
  message(an, " : ", nrow(t), " points purs, ", nlevels(t$class), " classes")
}
print(table(t$class))

if (nzchar(args$national_npz)) {
  ref <- readRDS(file.path(args$national, "embeddings_2022.rds"))
  meta_n <- ref[, !grepl("^A[0-9]{2}$", names(ref))]
  for (an in setdiff(ANS, 2022)) {
    f_out <- file.path(args$national, sprintf("embeddings_%d.rds", an))
    if (file.exists(f_out)) next
    m <- lire_npz(file.path(args$national_npz, sprintf("national_%d.npz", an)))
    if (nrow(m) != nrow(meta_n)) stop("national_", an, ".npz : nombre de lignes different du jeu 2022.")
    ok <- rowSums(m == -128L) == 0
    t <- cbind(meta_n[ok, ], dims(m[ok, , drop = FALSE]))
    rownames(t) <- NULL
    saveRDS(t, f_out)
    message("national ", an, " : ", nrow(t), " points -> ", f_out)
  }
}
