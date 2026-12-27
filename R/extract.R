#' Mean embedding of each polygon
#'
#' Reads the AlphaEarth pixels that fall inside each polygon and averages
#' them. Polygons are processed by square blocks, so scattered plots (such as
#' the PureForest patches, spread over 40 departments) never require one large
#' mosaic. Every block goes through [aef_fetch()] and its cache: after an
#' interruption, a second call resumes where the first one stopped.
#'
#' @param units sf polygons or points, any CRS. A point takes the value of
#'   the pixel it falls in.
#' @param year One year, or several: the dimensions are then named
#'   `A00_2020`... for each year, as in [aef_bind_years()], and `n_pixels` is
#'   the smallest count over the years.
#' @param inner_buffer Metres removed from the edge of each polygon before
#'   selecting pixels, to limit the influence of the neighbourhood. A polygon
#'   too small to be shrunk is used as is.
#' @param block Side of the processing blocks, in metres.
#' @param cache_dir,index See [aef_fetch()]. Without `index`, the published
#'   index is read once for all the blocks.
#' @return A data frame with one row per polygon, in the order of `units`:
#'   the embedding dimensions (`A00`, `A01`...) and `n_pixels`. A polygon
#'   without any valid pixel, or whose block could not be read, has `NA`
#'   dimensions and `n_pixels = 0`; blocks in error are reported by a warning.
#' @export
aef_extract <- function(units, year, inner_buffer = 10, block = 5000,
                        cache_dir = aef_cache_dir(), index = NULL) {
  if (!inherits(units, "sf")) cli::cli_abort("{.arg units} must be an sf object.")
  if (!length(year) || anyDuplicated(year)) cli::cli_abort("{.arg year} must hold distinct years.")
  if (!nrow(units)) cli::cli_abort("{.arg units} is empty.")
  if (length(year) > 1L) {
    year <- sort(year)
    l <- lapply(year, function(a) {
      e <- aef_extract(units, a, inner_buffer, block, cache_dir, index)
      e$n_pixels[is.na(e$n_pixels)] <- 0
      e
    })
    dims <- lapply(seq_along(year), function(i) {
      d <- l[[i]][names(l[[i]]) != "n_pixels"]
      stats::setNames(d, paste0(names(d), "_", year[i]))
    })
    return(cbind(do.call(cbind, dims), n_pixels = do.call(pmin, lapply(l, `[[`, "n_pixels"))))
  }
  geom <- sf::st_transform(sf::st_geometry(units), 2154)
  dims <- unique(sf::st_dimension(geom))
  if (length(dims) != 1L || !dims %in% c(0L, 2L)) {
    cli::cli_abort("{.arg units} must contain polygons only, or points only.")
  }

  if (is.null(index)) index <- aef_index(sf::st_bbox(geom), years = year)

  coeur <- geom
  if (dims == 2L && inner_buffer > 0) {
    coeur <- sf::st_buffer(geom, -inner_buffer)
    vide <- sf::st_is_empty(coeur)
    coeur[vide] <- geom[vide]
  }

  xy <- sf::st_coordinates(sf::st_centroid(geom))
  blocs <- split(seq_along(geom),
                 paste(floor(xy[, 1] / block), floor(xy[, 2] / block)))

  nature <- if (dims == 0L) "point" else "polygon"
  morceaux <- vector("list", length(blocs))
  erreurs <- character()
  for (b in seq_along(blocs)) {
    i <- blocs[[b]]
    cli::cli_alert_info("Block {b}/{length(blocs)}: {length(i)} {nature}{ifelse(length(i) > 1, 's', '')}")
    morceaux[[b]] <- tryCatch(
      .aef_moyennes(aef_fetch(geom[i], years = year, cache_dir = cache_dir,
                              index = index, buffer = if (dims == 0L) 10 else 0),
                    coeur[i]),
      error = function(e) {
        erreurs <<- c(erreurs, conditionMessage(e))
        NULL
      }
    )
  }

  lus <- !vapply(morceaux, is.null, logical(1))
  if (!any(lus)) {
    cli::cli_abort(c("No block could be read.", "x" = erreurs[1]))
  }
  if (length(erreurs)) {
    cli::cli_warn(c(
      "{length(erreurs)} block{?s} out of {length(blocs)} could not be read; call again to retry.",
      "x" = "First error: {erreurs[1]}"
    ))
  }

  bandes <- colnames(morceaux[[which(lus)[1]]])
  out <- matrix(NA_real_, length(geom), length(bandes),
                dimnames = list(NULL, bandes))
  out[, "n_pixels"] <- 0
  for (b in which(lus)) out[blocs[[b]], ] <- morceaux[[b]]
  as.data.frame(out)
}

# Moyenne des pixels dont le centre tombe dans chaque polygone.
.aef_moyennes <- function(r, polygones) {
  # Lecture en une fois : terra::extract() relirait le COG a chaque polygone
  ic <- terra::cells(r[[1]], terra::vect(polygones))
  id <- factor(ic[, 1], levels = seq_along(polygones))
  m <- terra::values(r)[ic[, 2], , drop = FALSE]
  ok <- stats::complete.cases(m)
  n <- as.vector(table(id[ok]))
  somme <- rowsum(m[ok, , drop = FALSE], id[ok])
  out <- matrix(NA_real_, length(polygones), ncol(m),
                dimnames = list(NULL, colnames(m)))
  pos <- as.integer(rownames(somme))
  out[pos, ] <- somme / n[pos]
  cbind(out, n_pixels = n)
}
