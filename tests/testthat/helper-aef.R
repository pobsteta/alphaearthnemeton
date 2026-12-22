# Tuiles AlphaEarth simulees : COG locaux int8 (NoData -128) en UTM 32N et un
# index sf au format publie. Aucun reseau.

.vecteurs_unitaires <- function(n, d, seed = 1) {
  set.seed(seed)
  m <- matrix(stats::rnorm(n * d), n, d)
  m / sqrt(rowSums(m^2))
}

# Quantification inverse de la de-quantification du README.
.quantifier <- function(v) {
  q <- round(sign(v) * sqrt(abs(v)) * 127.5)
  q[q > 127] <- 127
  q[q < -127] <- -127
  q
}

# Une tuile UTM 32N de 40 x 40 pixels de 10 m, d bandes, NoData en (1, 1).
.tuile <- function(dossier, nom, xmin, ymin, d = 4, seed = 1) {
  r <- terra::rast(xmin = xmin, xmax = xmin + 400, ymin = ymin, ymax = ymin + 400,
                   resolution = 10, nlyrs = d, crs = "EPSG:32632")
  v <- .quantifier(.vecteurs_unitaires(terra::ncell(r), d, seed))
  v[1, ] <- -128
  terra::values(r) <- v
  names(r) <- sprintf("A%02d", seq_len(d) - 1L)
  f <- file.path(dossier, nom)
  terra::writeRaster(r, f, datatype = "INT1S", NAflag = -128, overwrite = TRUE)
  f
}

.index <- function(fichiers, annees) {
  geoms <- lapply(fichiers, function(f) {
    sf::st_transform(sf::st_as_sfc(sf::st_bbox(terra::rast(f))), 4326)[[1]]
  })
  # `crs` est aussi un argument de st_sf() : on passe par un data.frame.
  df <- data.frame(path = fichiers, crs = "EPSG:32632", year = annees,
                   utm_zone = "32N")
  sf::st_sf(df, geometry = sf::st_sfc(geoms, crs = 4326))
}

# Emprise dans la premiere tuile, en Lambert-93.
.aoi_dans <- function(x0, y0, cote = 200) {
  sf::st_transform(sf::st_as_sfc(sf::st_bbox(
    c(xmin = x0, ymin = y0, xmax = x0 + cote, ymax = y0 + cote),
    crs = sf::st_crs(32632)
  )), 2154)
}
