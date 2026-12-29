# gdal-mesh

A GDAL plugin that writes vector layers as a pool of shared vertices, with
segments, edges and paths that refer to them by row number. Shared boundaries
become shared edges, and any tool that reads Parquet can use the result. It
can also triangulate the polygons of several layers together, and record which
features cover each triangle.

Meant as one of the
[gdal-plugins](https://github.com/mdsumner/osgeo-upstream/tree/main/gdal-plugins)
family.

Status: working draft. The format ([FORMAT.md](FORMAT.md)) will change.

## What works

- `gdal driver mesh create`: any OGR vector layers to a mesh directory.
  Options: `--layer`, `--where`, `--table-format Parquet|Arrow|CSV`,
  `--overwrite`.
- `create --triangulate`: a constrained Delaunay triangulation of all the
  layers at once. Crossings become vertices, and every triangle has the set of
  features that cover it, so an overlay of any number of layers is a lookup.
  `--rule nonzero|evenodd|positive` says what counts as covered.
- `gdal driver mesh info`: the manifest as JSON, with counts of vertices,
  edges and shared edges. `--check` reads the tables and tests every rule of
  the format, and fails when one is broken.
- The `MESH` driver opens a mesh directory as a vector dataset with one layer
  per table, so Python and R get each as an Arrow stream through OGR.
  `vertices` is a point layer, so QGIS can draw it; the others have no
  geometry.

```sh
gdal driver mesh create polygons.gpkg polygons.mesh
gdal driver mesh create soil.gpkg field.gpkg overlay.mesh --triangulate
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

## Known limits

- **Edges that nearly coincide** can stop `--triangulate` with an error. A
  crossing has to be rounded to doubles, and when two edges run almost along
  each other, or a vertex lies almost on an edge, CDT may find no valid place
  for it. Layers digitized separately along the same boundary are the likely
  case. No mesh is written then. polymer has the same limit.
- `--triangulate` needs polygons. Lines in the input become constraints but
  are not covered area; points become vertices.
- Crossing vertices have no z or m.
- Everything is held in memory. 360,000 squares make 720,000 triangles in
  about 6 s and 600 MB.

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

Two scripts compare with R packages, so `ctest` does not run them:

- `tests/compare-wkpool.R`: on `silicate::inlandwaters` the segments, edges and
  coordinates are identical to [wkpool](https://github.com/hypertidy/wkpool)'s.
- `tests/compare-polymer.R`: on five overlays, up to 50,000 triangles, the
  triangles and the features covering them are identical to
  [polymer](https://github.com/hypertidy/polymer) 0.4.0's. Both use the same
  CDT and labelling code, so this checks how it is used, not that code itself.

## Layout

- `src/pool.hpp`: the worker. Coordinates in, tables out; no GDAL.
- `src/triangulate.hpp`: the pool to labelled triangles; no GDAL.
- `third_party/`: the CDT library and polymer's `overlay.hpp`.
- `src/meshio.*`: the directory, its tables and manifest.
- `src/meshalg_*.cpp`, `src/meshdriver.cpp`: the commands and the driver.

## Next

- A way through edges that nearly coincide: snapping as an explicit option, or
  exact crossings from [laridae](https://github.com/hypertidy/laridae).
- `refine`, `dissolve`, and `export` to `geoarrow.triangles`.

## Provenance

This repository was written with Claude (an LLM), directed by Michael Sumner.
It is not part of GDAL. GDAL's policy on AI tools (RFC 111) means that nothing
here is submitted to GDAL as it stands; any upstream work is written
separately by a person.

Apache License 2.0; see `LICENSE` and `NOTICE`. `third_party/` has its own
licences, MPL 2.0 and MIT among them.
