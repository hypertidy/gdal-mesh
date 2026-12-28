# Compare a pool written by the plugin with the R packages on a real layer.
# Usage: Rscript compare-wkpool.R WORKDIR   (gdal with the plugin on the PATH
# and GDAL_DRIVER_PATH). Needs silicate, sf, wk, wkpool, nanoparquet.
w <- commandArgs(TRUE)[1]
dir.create(w, showWarnings = FALSE, recursive = TRUE)
geom <- wk::as_wkb(sf::st_geometry(silicate::inlandwaters))
gpkg <- file.path(w, "iw.gpkg"); mesh <- file.path(w, "iw.mesh")
sf::write_sf(sf::st_as_sf(silicate::inlandwaters), gpkg, delete_dsn = TRUE)
run <- function(...) stopifnot(system2("gdal", c("driver", "mesh", ...)) == 0)
print(system.time(run("create", gpkg, mesh, "--overwrite", "-q")))
run("info", "--check", mesh)
tab <- function(n) as.data.frame(nanoparquet::read_parquet(file.path(mesh, paste0(n, ".parquet"))))
v <- tab("vertices"); s <- tab("segments"); e <- tab("edges"); p <- tab("paths")

print(system.time(pool <- wkpool::merge_coincident(wkpool::establish_topology(geom))))
pv <- wkpool::pool_vertices(pool); ps <- wkpool::pool_segments(pool)
a <- match(ps$.vx0, pv$.vx); b <- match(ps$.vx1, pv$.vx)
i <- s$s0 + 1L; j <- s$s1 + 1L
wk_edges <- vctrs::vec_group_id(data.frame(pmin(a, b), pmax(a, b)))
stopifnot(
  nrow(v) == nrow(pv), nrow(s) == nrow(ps),
  # the same segments, in the same order, with bit-identical coordinates
  identical(v$x[i], pv$x[a]), identical(v$y[i], pv$y[a]),
  identical(v$x[j], pv$x[b]), identical(v$y[j], pv$y[b]),
  identical(p$feature[s$path + 1L] + 1L, as.integer(ps$.feature)),
  identical(as.integer(s$edge) + 1L, as.integer(wk_edges)),
  nrow(e) == max(wk_edges), identical(e$count, tabulate(wk_edges)))
cat("identical to wkpool:", nrow(v), "vertices,", nrow(s), "segments,", nrow(e),
    "edges,", sum(e$count > 1L), "shared,", nrow(p), "paths\n")
print(table(p$role))
