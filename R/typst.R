# Petit generateur de documents Typst, compiles en PDF par le Typst de Quarto
# (ou un typst installe). Sert aux rapports : aucune dependance LaTeX.

.ENCRE <- "#191919"
.GRIS <- "#666666"
.FILET <- "#e7e7e7"
.AXE <- "#c2c2c2"
.BLEUS <- c("#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e")

# Texte de donnees -> texte Typst sur (aucun balisage interprete).
.ty <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "-"
  gsub("([\\\\#$*_@<>\\[\\]`~=/+-])", "\\\\\\1", x, perl = TRUE)
}

# Nombres a la francaise.
.fr <- function(v, d = 1, vide = "-") {
  out <- formatC(round(as.numeric(v), d), format = "f", digits = d, big.mark = "\u202f",
                 decimal.mark = ",")
  out[is.na(v) | !is.finite(as.numeric(v))] <- vide
  out
}
.pct <- function(v, d = 0) ifelse(is.na(v), "-", paste0(.fr(100 * v, d), "\u00a0%"))
.date_fr <- function(d) format(as.Date(d), "%d/%m/%Y")

.ty_h1 <- function(x) paste0("\n= ", x, "\n")
.ty_h2 <- function(x) paste0("\n== ", x, "\n")
.ty_p <- function(...) paste0("\n", paste0(...), "\n")
.ty_note <- function(...) paste0("\n#note[", paste0(...), "]\n")
.ty_puces <- function(x) paste0("\n", paste0("- ", x, collapse = "\n"), "\n")
.ty_saut <- function() "\n#pagebreak()\n"

# Tableau : `cols` noms des colonnes, `d` data.frame de textes deja formates
# (echappes par .ty sauf si brut = TRUE), `gauche` index des colonnes alignees
# a gauche, `largeurs` fractions, `total` derniere ligne en gras.
.ty_table <- function(d, cols = names(d), gauche = 1, largeurs = NULL, total = FALSE,
                      brut = FALSE, serre = FALSE, pastilles = NULL) {
  n <- length(cols)
  if (is.null(largeurs)) largeurs <- rep(1, n)
  al <- ifelse(seq_len(n) %in% gauche, "left", "right")
  cell <- function(v) if (brut) v else .ty(v)
  entete <- paste0("table.header(", paste0("[*", .ty(cols), "*]", collapse = ", "), "),")
  lignes <- vapply(seq_len(nrow(d)), function(i) {
    v <- vapply(seq_len(n), function(j) cell(d[[j]][i]), "")
    if (!is.null(pastilles) && !is.na(pastilles[i])) {
      v[1] <- sprintf('#box(width: 7pt, height: 7pt, fill: rgb("%s"), baseline: 1pt) %s', pastilles[i], v[1])
    }
    if (total && i == nrow(d)) v <- paste0("*", v, "*")
    paste0(paste0("[", v, "]", collapse = ", "), ",")
  }, "")
  paste0(
    "\n#block(breakable: true)[#set text(size: ", if (serre) "6.8pt" else "7.5pt", ")\n",
    "#table(columns: (", paste0(largeurs, "fr", collapse = ", "), "), align: (",
    paste(al, collapse = ", "), "),\n",
    "stroke: (x, y) => if y == 0 { (bottom: 0.8pt + rgb(\"", .AXE, "\")) } else { (bottom: 0.4pt + rgb(\"", .FILET, "\")) },\n",
    "inset: (x: 4pt, y: 3pt),\n",
    entete, "\n", paste(lignes, collapse = "\n"), "\n)]\n"
  )
}

# Bandeau de chiffres cles : liste de c(valeur, libelle).
.ty_cles <- function(cles) {
  if (!length(cles)) return("")
  cel <- vapply(cles, function(k) sprintf("[#text(size: 15pt, weight: \"bold\")[%s] \\ #text(size: 7.5pt, fill: rgb(\"%s\"))[%s]]",
                                          .ty(k[1]), .GRIS, .ty(k[2])), "")
  paste0("\n#block(stroke: (top: 0.8pt + rgb(\"", .AXE, "\"), bottom: 0.8pt + rgb(\"", .AXE,
         "\")), inset: (y: 8pt), width: 100%)[#grid(columns: ", length(cles), ", gutter: 10pt, ",
         paste(cel, collapse = ", "), ")]\n")
}

.ty_image <- function(f, largeur = "100%") sprintf('\n#align(center)[#image("%s", width: %s)]\n', basename(f), largeur)

# Document complet.
.ty_document <- function(corps, titre_court, pied, paysage = FALSE) {
  paste0(
    '#set document(title: "', .ty(titre_court), '")\n',
    '#set page(paper: "a4", flipped: ', tolower(paysage), ', margin: (x: 1.8cm, top: 1.7cm, bottom: 1.8cm),\n',
    '  footer: context [#set text(size: 7pt, fill: rgb("', .GRIS, '")); ', .ty(pied),
    ' #h(1fr) Page #counter(page).display()])\n',
    '#set text(font: ("DejaVu Sans", "Liberation Sans", "Arial"), size: 9pt, fill: rgb("', .ENCRE, '"), lang: "fr")\n',
    '#set par(leading: 0.55em, justify: false)\n',
    '#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em)[#text(size: 13pt, weight: "bold")[#it.body]]\n',
    '#show heading.where(level: 2): it => block(above: 1em, below: 0.5em)[#text(size: 10pt, weight: "bold")[#it.body]]\n',
    '#let note(body) = block(above: 0.4em, below: 0.8em)[#text(size: 7.5pt, fill: rgb("', .GRIS, '"))[#body]]\n',
    '#let titre(t, s) = block(below: 1em)[#text(size: 19pt, weight: "bold")[#t] \\ #text(size: 10pt, fill: rgb("', .GRIS, '"))[#s]]\n',
    paste(corps, collapse = "")
  )
}

# Compile un .typ en PDF. Les images sont cherchees a cote du .typ.
.ty_compiler <- function(typ, pdf) {
  typst <- Sys.which("typst")
  if (nzchar(typst)) {
    args <- c("compile", shQuote(typ), shQuote(pdf))
    prog <- typst
  } else {
    quarto <- Sys.getenv("QUARTO_PATH", Sys.which("quarto"))
    if (!nzchar(quarto)) {
      cli::cli_abort("Neither {.code typst} nor {.code quarto} was found: install Quarto (it ships Typst) to write PDF reports.")
    }
    prog <- quarto
    args <- c("typst", "compile", shQuote(typ), shQuote(pdf))
  }
  sortie <- suppressWarnings(system2(prog, args, stdout = TRUE, stderr = TRUE))
  if (!file.exists(pdf) || !is.null(attr(sortie, "status"))) {
    cli::cli_abort(c("Typst could not compile the report.", "x" = paste(utils::tail(sortie, 15), collapse = "\n")))
  }
  invisible(pdf)
}

# Figure PNG dans le dossier de travail.
.figure <- function(dossier, nom, largeur, hauteur, code, res = 200) {
  f <- file.path(dossier, paste0(nom, ".png"))
  grDevices::png(f, width = largeur, height = hauteur, units = "in", res = res)
  op <- graphics::par(family = "sans", col = .ENCRE, col.axis = .GRIS, col.lab = .GRIS, fg = .AXE,
                      cex = 0.8)
  tryCatch(code, finally = {
    graphics::par(op)
    grDevices::dev.off()
  })
  f
}

# Barre d'echelle sous le cadre, en bas a gauche.
.echelle <- function(e) {
  cible <- (e[2] - e[1]) / 5
  pas <- c(100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000)
  pas <- pas[which.min(abs(pas - cible))]
  y <- e[3] - 0.035 * (e[4] - e[3])
  graphics::segments(e[1], y, e[1] + pas, y, lwd = 1.5, lend = 1, col = .ENCRE, xpd = NA)
  graphics::text(e[1] + pas + 0.012 * (e[2] - e[1]), y,
                 if (pas >= 1000) paste(pas / 1000, "km") else paste(pas, "m"),
                 adj = c(0, 0.5), cex = 0.75, col = .ENCRE, xpd = NA)
}
