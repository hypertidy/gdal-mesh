# An overlay of two layers, from polygons to a table of areas and a plot.
# Usage: Rscript overlay.R [WORKDIR]
# Needs `gdal` with the plugin (see "Build" in the README), and the R packages
# arrow, dplyr, sf, silicate and jsonlite.
suppressPackageStartupMessages({library(dplyr); library(sf)})
args <- commandArgs(TRUE)
work <- if (length(args)) args[1] else file.path(tempdir(), "overlay")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
path <- function(x) file.path(work, x)
mesh <- function(...) {
  stopifnot(system2("gdal", c("driver", "mesh", ...)) == 0)
}

## 1. Two layers: Australian provinces, and squares of 500 km ---------------
inlandwaters <- silicate::inlandwaters
crs <- unclass(attr(inlandwaters$geom, "crs"))$proj4string  # stored in an old form
attr(inlandwaters$geom, "crs") <- st_crs(crs)
provinces <- st_as_sf(inlandwaters)
cells <- st_sf(geometry = st_make_grid(provinces, cellsize = 5e5))
cells$cell <- seq_len(nrow(cells))
write_sf(provinces, path("provinces.gpkg"), delete_dsn = TRUE)
write_sf(cells, path("cells.gpkg"), delete_dsn = TRUE)

## 2. One mesh of both, and a refined copy -----------------------------------
mesh("create", "-q", "--triangulate", "--overwrite",
     path("provinces.gpkg"), path("cells.gpkg"), path("overlay.mesh"))
mesh("refine", "-q", "--overwrite", path("overlay.mesh"), path("fine.mesh"))

## 3. Read it: each table is a Parquet file, references count from 0 ---------
read_mesh <- function(dir) {
  manifest <- jsonlite::read_json(file.path(dir, "manifest.json"))
  tables <- lapply(manifest$tables,
                   \(f) as_tibble(arrow::read_parquet(file.path(dir, f))))
  c(tables, list(manifest = manifest))
}
m <- read_mesh(path("overlay.mesh"))

# Corners of triangles as 3-column matrices, and the area of each triangle.
corners <- function(m) {
  i <- as.matrix(m$triangles[c("v0", "v1", "v2")]) + 1L
  list(x = matrix(m$vertices$x[i], ncol = 3),
       y = matrix(m$vertices$y[i], ncol = 3))
}
area <- function(m) with(corners(m),
  ((x[, 2] - x[, 1]) * (y[, 3] - y[, 1]) -
     (x[, 3] - x[, 1]) * (y[, 2] - y[, 1])) / 2)

## 4. Which province and cell is each set of triangles in? -------------------
# A set lists the features that cover its triangles. `layer` says which input a
# feature is from, so with one feature per layer a set becomes one row.
layers <- unlist(m$manifest$layers)
label_sets <- function(m) {
  m$set_features |>
    left_join(m$features, by = "feature") |>
    group_by(set_id) |>
    summarise(province = Province[layers[layer + 1] == "provinces"][1],
              cell = cell[layers[layer + 1] == "cells"][1])
}
sets <- label_sets(m)
overlay <- m$triangles |>
  mutate(area = area(m)) |>
  filter(!is.na(set_id)) |>
  summarise(area = sum(area), triangles = n(), .by = set_id) |>
  left_join(sets, by = "set_id")

land <- overlay |> filter(!is.na(province)) |> arrange(province, cell)
cat("\nArea of each province, and cells it is in:\n")
land |>
  summarise(km2 = round(sum(area) / 1e6), cells = n(), .by = province) |>
  as.data.frame() |> print()

# The same with sf, which cuts every pair of polygons.
check <- suppressWarnings(st_intersection(provinces, cells))
check <- tibble(province = check$Province, cell = check$cell,
                sf = as.numeric(st_area(check))) |> filter(sf > 0)
both <- full_join(land, check, by = c("province", "cell"))
cat("\n", nrow(both), " pieces; largest difference from sf: ",
    signif(max(abs(both$area - both$sf)) / sum(both$sf), 2),
    " of the total area\n", sep = "")
stopifnot(!anyNA(both$area), !anyNA(both$sf))

## 5. Which provinces are neighbours? ----------------------------------------
# An edge with segments of two provinces is a boundary between them.
owners <- m$segments |>
  left_join(m$paths |> select(path, feature), by = "path") |>
  left_join(m$features |> select(feature, province = Province), by = "feature") |>
  filter(!is.na(province)) |>
  distinct(edge, province)
length_of <- with(m$edges, sqrt((m$vertices$x[e0 + 1] - m$vertices$x[e1 + 1])^2 +
                                (m$vertices$y[e0 + 1] - m$vertices$y[e1 + 1])^2))
cat("\nShared boundaries:\n")
inner_join(owners, owners, by = "edge", relationship = "many-to-many") |>
  filter(province.x < province.y) |>
  summarise(km = round(sum(length_of[edge + 1]) / 1000),
            .by = c(province.x, province.y)) |>
  arrange(desc(km)) |> as.data.frame() |> print()

## 6. Plot the refined mesh ---------------------------------------------------
# Refining keeps set_id, so the labels above hold here too.
fine <- read_mesh(path("fine.mesh"))
at <- match(fine$triangles$set_id, sets$set_id)
province <- sets$province[at]
cell <- sets$cell[at]
names <- sort(unique(provinces$Province))
base <- hcl.colors(length(names), "Set 2")[match(province, names)]
# Every other cell a little darker.
bb <- st_bbox(provinces)
columns <- ceiling((bb[["xmax"]] - bb[["xmin"]]) / 5e5)
odd <- ((cell - 1) %% columns + (cell - 1) %/% columns) %% 2 == 1
fill <- ifelse(is.na(base), "white",
               ifelse(odd, adjustcolor(base, 1, 0.85, 0.85, 0.85), base))
# polygon() takes many at once, with NA between them.
rings <- function(a) as.vector(t(cbind(a, NA)))
draw <- function(xlim, ylim, border, title) {
  p <- corners(fine)
  keep <- !is.na(province) &
    pmax(p$x[, 1], p$x[, 2], p$x[, 3]) > xlim[1] &
    pmin(p$x[, 1], p$x[, 2], p$x[, 3]) < xlim[2] &
    pmax(p$y[, 1], p$y[, 2], p$y[, 3]) > ylim[1] &
    pmin(p$y[, 1], p$y[, 2], p$y[, 3]) < ylim[2]
  plot(NA, xlim = xlim, ylim = ylim, asp = 1, axes = FALSE, xlab = "", ylab = "",
       main = title)
  polygon(rings(p$x[keep, ]), rings(p$y[keep, ]), col = fill[keep],
          border = if (is.na(border)) fill[keep] else border, lwd = 0.25)
}
# Frame the largest part of each province, not the far islands.
largest <- suppressWarnings(st_cast(provinces, "POLYGON")) |>
  mutate(size = as.numeric(st_area(geom))) |>
  slice_max(size, n = 1, by = Province) |>
  filter(size > 1e9)
main <- st_bbox(largest)
tas <- st_bbox(largest[largest$Province == "Tasmania", ])
png(path("overlay.png"), 1800, 900, res = 130)
par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
draw(main[c(1, 3)], main[c(2, 4)], NA, "Provinces by 500 km cell")
legend("bottomleft", names, fill = hcl.colors(length(names), "Set 2"),
       bty = "n", cex = 0.7)
draw(tas[c(1, 3)], tas[c(2, 4)], "grey30", "Tasmania, refined triangles")
invisible(dev.off())
cat("\nPlot:", path("overlay.png"), "\n")
