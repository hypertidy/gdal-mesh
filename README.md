# gdal-mesh

A GDAL plugin that writes vector layers as a pool of shared vertices, with
segments, edges and paths that refer to them by row number. Shared boundaries
become shared edges, and any tool that reads Parquet can use the result.

Meant as one of the
[gdal-plugins](https://github.com/mdsumner/osgeo-upstream/tree/main/gdal-plugins)
family.

Status: first slice of a draft. The format ([FORMAT.md](FORMAT.md)) will
change. There is no triangulation yet.

## What works

- `gdal driver mesh create`: any OGR vector layer to a mesh directory.
  Options: `--layer`, `--where`, `--table-format Parquet|Arrow|CSV`,
  `--overwrite`.
- `gdal driver mesh info`: the manifest as JSON, with counts of vertices,
  edges and shared edges. `--check` reads the tables and tests every rule of
  the format, and fails when one is broken.
- The `MESH` driver opens a mesh directory as a vector dataset with one layer
  per table, so Python and R get each as an Arrow stream through OGR.
  `vertices` is a point layer, so QGIS can draw it; the others have no
  geometry.

```sh
gdal driver mesh create polygons.gpkg polygons.mesh
gdal driver mesh info --check polygons.mesh
ogrinfo polygons.mesh
```

Which features share a boundary, with GDAL's SQL over the tables:

```sh
ogrinfo -ro -q -dialect SQLITE polygons.mesh -sql "
  WITH p AS MATERIALIZED (SELECT path, feature FROM paths),
       s AS MATERIALIZED (SELECT DISTINCT edge, feature
                          FROM segments JOIN p USING (path))
  SELECT DISTINCT a.feature AS f0, b.feature AS f1
  FROM s a JOIN s b USING (edge) WHERE a.feature < b.feature"
```

`MATERIALIZED` matters: without it SQLite rescans the files for every row.

## Build

Needs GDAL 3.12 or later and a C++17 compiler.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
export GDAL_DRIVER_PATH=$PWD/build:$(gdal-config --plugindir)
gdal driver mesh --help
```

Setting `GDAL_DRIVER_PATH` replaces GDAL's default plugin directory, so keep
that directory in the list (as above) or drivers such as Parquet can
disappear.

`tests/compare-wkpool.R` checks a real layer against the
[wkpool](https://github.com/hypertidy/wkpool) R package: on
`silicate::inlandwaters` the segments, edges and coordinates are identical. It
needs R packages, so `ctest` does not run it.

## Layout

- `src/pool.hpp`: the worker. Coordinates in, tables out; no GDAL.
- `src/meshio.*`: the directory, its tables and manifest.
- `src/meshalg_*.cpp`, `src/meshdriver.cpp`: the commands and the driver.

## Next

- `create --triangulate`: constrained triangulation with
  [CDT](https://github.com/artem-ogre/CDT), several layers at once, and
  triangles labelled by feature with polymer's `overlay.hpp`.
- `refine`, `dissolve`, and `export` to `geoarrow.triangles`.

## Provenance

This repository was written with Claude (an LLM), directed by Michael Sumner.
It is not part of GDAL. GDAL's policy on AI tools (RFC 111) means that nothing
here is submitted to GDAL as it stands; any upstream work is written
separately by a person.

Apache License 2.0; see `LICENSE` and `NOTICE`.
