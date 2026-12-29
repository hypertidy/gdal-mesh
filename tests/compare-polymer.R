# Compare --triangulate with the polymer R package (0.4.0 or later).
# Usage: Rscript compare-polymer.R WORKDIR [CASE]   (gdal with the plugin on
# the PATH and GDAL_DRIVER_PATH). Needs polymer, sf, wk, wkpool, nanoparquet;
# silicate for one case.
suppressPackageStartupMessages({library(polymer); library(sf)})
stopifnot(packageVersion("polymer") >= "0.4.0")
args <- commandArgs(TRUE)
dir.create(args[1], showWarnings = FALSE, recursive = TRUE)
only <- if (length(args) > 1) args[2]
poly <- function(x) st_sf(id = seq_along(st_geometry(x)),
                          geometry = st_set_crs(st_cast(st_geometry(st_as_sf(x)), "MULTIPOLYGON"), NA))
buffers <- function() {
  set.seed(1)
  l <- lapply(1:100, function(i) st_linestring(cbind(runif(2), runif(2))))
  poly(st_buffer(st_sfc(l), 0.02))
}
cases <- list(
  ABC = function() list(poly(A), poly(B), poly(C)),
  soil_field = function() list(poly(soil), poly(field)),
  buffers = function() list(buffers()),
  grid_buffers = function() list(
    poly(st_make_grid(st_as_sfc(st_bbox(c(xmin = 0, ymin = 0, xmax = 1, ymax = 1))), n = 40)), buffers()),
  inlandwaters = function() list(poly(silicate::inlandwaters)))
compare <- function(name, layers, rule) {
  w <- file.path(args[1], paste0(name, "-", rule))
  dir.create(w, showWarnings = FALSE)
  f <- file.path(w, paste0("layer", seq_along(layers), ".gpkg"))
  for (i in seq_along(f)) write_sf(layers[[i]], f[i], delete_dsn = TRUE)
  mesh <- file.path(w, "o.mesh")
  t1 <- system.time(rc <- system2("gdal", c("driver", "mesh", "create", "-q", "--triangulate",
    "--rule", rule, "--overwrite", f, mesh)))[["elapsed"]]
  stopifnot(rc == 0, system2("gdal", c("driver", "mesh", "info", "--check", mesh), stdout = FALSE) == 0)
  tab <- function(n) as.data.frame(nanoparquet::read_parquet(file.path(mesh, paste0(n, ".parquet"))))
  v <- tab("vertices"); t <- tab("triangles"); sf <- tab("set_features")
  t2 <- system.time(p <- do.call(polymer, c(layers, rule = rule)))[["elapsed"]]
  pv <- wkpool::pool_vertices(p$mesh); pt <- wkpool::pool_triangles(p$mesh)
  offset <- cumsum(c(0, vapply(layers, nrow, 1L)))
  # a triangle as its three corners in hex floats, a cover as its features
  corners <- function(x, y, a, b, c) {
    k <- sprintf("%a,%a", x, y)
    m <- cbind(k[a], k[b], k[c])
    r <- max.col(-matrix(match(m, sort(unique(k))), ncol = 3), "first") - 1L  # rotate, keep winding
    n <- seq_len(nrow(m))
    paste(m[cbind(n, r + 1L)], m[cbind(n, (r + 1L) %% 3L + 1L)], m[cbind(n, (r + 2L) %% 3L + 1L)])
  }
  area <- function(x, y, a, b, c) abs((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2
  keep <- !is.na(t$set_id)
  cover <- vapply(split(sf$feature, sf$set_id), function(i) paste(sort(i), collapse = " "), "")
  mine <- data.frame(tri = corners(v$x, v$y, t$v0 + 1, t$v1 + 1, t$v2 + 1),
    cover = unname(cover[as.character(t$set_id)]),
    area = area(v$x, v$y, t$v0 + 1, t$v1 + 1, t$v2 + 1))[keep, ]
  id <- offset[p$index$layer] + p$index$feature - 1
  pc <- tapply(id, factor(p$index$triangle, seq_len(nrow(pt))), function(i) paste(sort(i), collapse = " "))
  a <- match(pt$.vx0, pv$.vx); b <- match(pt$.vx1, pv$.vx); c <- match(pt$.vx2, pv$.vx)
  theirs <- data.frame(tri = corners(pv$x, pv$y, a, b, c), cover = as.vector(pc), area = area(pv$x, pv$y, a, b, c))
  same <- setequal(paste(mine$tri, mine$cover), paste(theirs$tri, theirs$cover)) && nrow(mine) == nrow(theirs)
  by <- function(d) { x <- tapply(d$area, d$cover, sum); x[order(names(x))] }
  m <- by(mine); q <- by(theirs)
  # Pieces met in one mesh only, and the largest area difference in the rest,
  # both as a share of the whole.
  one <- c(m[setdiff(names(m), names(q))], q[setdiff(names(q), names(m))])
  both <- intersect(names(m), names(q)); total <- sum(q)
  data.frame(case = name, rule = rule, triangles = nrow(mine), polymer = nrow(theirs), gaps = sum(!keep),
    crossings = sum(v$origin == "crossing"), polymer_crossings = sum(pv$origin == "crossing"),
    identical = same, sets = length(m), sets_in_one = length(one),
    area_in_one = signif(sum(one) / total, 2), max_area_diff = signif(max(abs(m[both] - q[both])) / total, 2),
    s = t1, polymer_s = t2)
}
out <- NULL
for (n in if (is.null(only)) names(cases) else only) {
  layers <- cases[[n]]()
  for (r in if (n == "inlandwaters") "nonzero" else c("nonzero", "evenodd", "positive"))
    out <- rbind(out, compare(n, layers, r))
}
print(out, row.names = FALSE, width = 250)
stopifnot(out$area_in_one < 1e-9, out$max_area_diff < 1e-9)
