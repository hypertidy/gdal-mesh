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
- `create --snap STEP`: rounds vertices, and crossings when triangulating, to a
  square grid, in the units of the CRS. Triangulation cannot fail on edges
  that nearly coincide then. See "Snapping" below.
- `gdal driver mesh refine`: adds vertices to a triangulated mesh, until no
  triangle is too sharp (`--min-angle`) or too large (`--max-area`). See
  "Refine" below.
- `gdal driver mesh dissolve`: the triangles merged back into polygons, in any
  format that OGR writes. With `create --triangulate` before it, that is an
  overlay of any number of layers. See "Dissolve" below.
- `gdal driver mesh export`: the triangles as one `geoarrow.triangles` column,
  the draft GeoArrow type, in an Arrow or Parquet file. See "Export" below.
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
gdal driver mesh refine overlay.mesh fine.mesh --max-area 1000
gdal driver mesh dissolve overlay.mesh overlay.gpkg
gdal driver mesh export overlay.mesh overlay.arrow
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

## Dissolve

One output feature, a multipolygon, for each:

- set of covering features (`--by set`, the default): the overlay. It has
  `set_id`, `n_features`, `features` (row numbers in the mesh's `features`
  table; JSON text where the format has no lists), and the fields of the input.
  With several layers those are named `<layer>_<field>`, and the source FID is
  `<layer>_fid`; with one, `source_fid`.
- input feature (`--by feature`), with its own fields.
- value of a field (`--field NAME`), with `n_features`, the number merged.

Nothing is computed on coordinates: rings are walked along the mesh, and keep
every vertex on them, except those that `refine` added. So polygons on either side of a boundary have the same
vertices, and the sets make a valid coverage.

- When a set has several features of one layer, that layer's fields are null
  there, with a warning. `features` still lists them all.
- Input fields of the same name share a type, chosen by `create`: a number in
  one layer and text in another is text in both columns.
- `--by feature` and `--field` keep a row, without geometry, for a feature that
  covers nothing, such as a line or a polygon that `--snap` collapsed.
- Enclosed gaps are not written. The polygons are 2D.

## Refine

`refine IN OUT` writes a new mesh with the same features, sets (`set_id`
included) and input vertices, and more triangles. The method is Ruppert's
Delaunay refinement, from the CDT library.

- `--min-angle` (default 20 degrees, at most 33, 0 for no limit) and
  `--max-area` (square units of the CRS, no default) apply to the triangles
  that a feature covers. Enclosed gaps are left alone, but for cuts in their
  sides.
- Input vertices and crossings keep their rows and places. Input edges are only
  cut, at points on them, rounded to doubles. `dissolve` leaves those points
  out again, so it gives the same polygons as before.
- A corner of the input that is sharper than the limit stays. Edges of
  different layers that almost coincide make many of those, and beside them
  some triangles stay too sharp as well: about 0.1% of all triangles on two
  overlays of buffers. A warning gives the number.
- Such corners can also be cut without end, so sides shorter than
  `--min-length` are not cut. The default is 1e-7 of the longer side of the
  extent. `--max-added` (default 10 million) is an error, not a limit to aim
  for.
- An angle of 30 costs much more than 20: `inlandwaters` goes from 42,000
  triangles to 118,000 with 20, and to 344,000 with 30.
- Added vertices are not on the `--snap` grid. Their z is on the surface that
  `IN` makes; see "Heights" below.

## Heights

z is carried, and takes no part in where triangles go.

- A crossing gets the mean z of the input edges through it, each taken along
  the edge. When two of them have another z where they cross, `create` warns
  with the number of such crossings and the largest difference, and the manifest
  has `crossing_z_conflicts`. With `--snap` that is judged before the point
  moves, and edges that only the grid brought together do not count.
- A vertex that `refine` adds on an input edge gets z along that edge. One
  inside a triangle gets it from the plane through that triangle's corners, in
  the mesh before refining. The refined triangles are others, so between
  vertices the surface can differ a little from the one before.
- Edges and triangles with a corner that has no z give none. So a layer without
  z in an overlay leaves its own vertices, and those refined beside them,
  without.
- m is not interpolated.

## Export

`export` takes the form from the ending of the output: `.arrow` (IPC file),
`.arrows` (IPC stream) or `.parquet`. The columns, one row per triangle:

| column | type | |
|---|---|---|
| triangles | `FixedSizeList<Dictionary<int32, Struct<x, y>>>[3]` | the vertices are the dictionary, sent once |
| set_id | int32 | null where nothing covers the triangle |
| features | `List<int32>` | the features covering it, by row number in the mesh's `features` table |
| constrained | `FixedSizeList<bool>[3]` | whether side k, from vertex k to the next, lies on the input |

- Parquet cannot hold a dictionary in a list, so there each vertex is written
  out (`FixedSizeList<Struct<x, y>>[3]`), as the proposal says. Matching equal
  coordinates in order gives back the same vertex numbers.
- Vertices are numbered by first appearance in the triangles, which differs
  from the mesh. Vertices of no triangle, `origin`, the paths and the feature
  attributes are left out: the mesh directory stays the complete form.
- z and m go in the coordinates when the mesh has them, with NaN for vertices
  that have none.
- The field's metadata has the CRS as PROJJSON, and `vertex_identity`.
- pyarrow and R's arrow and nanoarrow read all of it as plain nested columns.
  GDAL reads the Parquet file with the triangles as JSON text, and skips that
  column in the Arrow file. No released reader knows the type yet.

## Snapping

`--snap 0.001` is for making a triangulation robust. It is iterated snap
rounding: every vertex and crossing goes to the nearest multiple of the step,
and every edge bends through each one whose grid cell it enters. All layers go
through it together, in exact integer arithmetic. After it edges meet only at
vertices, and no vertex is within half a step of an edge that it is not on.

- Vertices move up to 0.71 steps. Edges can move further, since a bent edge
  may be bent again: up to 2.8 steps in random tests made to be bad. There is
  no fixed limit.
- It is not a cleaning tool. Two points closer than the step can still land on
  neighbouring grid points, so slivers about a step wide can remain.
- Polygons that are smaller than the grid collapse. `create` warns with the
  number of features that cover nothing.
- The step must be at least 1/2^40 of the largest coordinate: about 5e-6 for
  UTM northings. Smaller is an error.
- Without `--triangulate` only the vertices are rounded; edges are not bent.

## Known limits

- **Edges that nearly coincide** can stop `--triangulate` with an error,
  unless `--snap` is given. A
  crossing has to be rounded to doubles, and when two edges run almost along
  each other, or a vertex lies almost on an edge, CDT may find no valid place
  for it. Layers digitized separately along the same boundary are the likely
  case. No mesh is written then. polymer has the same limit.
- `--triangulate` needs polygons. Lines in the input become constraints but
  are not covered area; points become vertices.
- Crossings, and vertices added by `refine`, have no m.
- Everything is held in memory. 360,000 squares make 720,000 triangles in
  about 6 s and 600 MB, or 7.6 s with `--snap`.

## Build

Needs GDAL 3.12 or later and GCC or Clang with C++17. The `export` command is
built when CMake finds Arrow C++ and Parquet (`libarrow-dev` and
`libparquet-dev`); they must be the versions that GDAL itself uses, and recent
ones need C++20. `-DGDAL_MESH_ARROW=OFF` leaves it out.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
export GDAL_DRIVER_PATH=$PWD/build:$(gdal-config --plugindir)
gdal driver mesh --help
```

`tests/docker.sh` builds and tests in the
[gdal-r-ci](https://github.com/hypertidy/gdal-r-ci) images, by default with
GDAL 3.12, 3.13 and the development version. Last run: 3.12.4, 3.13.4 and
3.14.0beta1, all passing.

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

`tests/compare-geos.py` compares `dissolve` with GEOS through shapely. On the
same five overlays every polygon and coverage is valid. Features, and up to 400
sets of each overlay, differ from GEOS's by at most 1e-15 of the total area.

## Layout

- `src/pool.hpp`: the worker. Coordinates in, tables out; no GDAL.
- `src/snap.hpp`: snap rounding; no GDAL. Needs `__int128`, so GCC or Clang.
- `src/triangulate.hpp`: the pool to labelled triangles; no GDAL.
- `src/height.hpp`: z for new vertices; no GDAL.
- `src/refine.hpp`: more vertices for better triangles; no GDAL.
- `src/dissolve.hpp`: triangles to polygons; no GDAL.
- `third_party/`: the CDT library and polymer's `overlay.hpp`.
- `src/meshio.*`: the directory, its tables and manifest.
- `src/meshalg_*.cpp`, `src/meshdriver.cpp`: the commands and the driver.

## Next

- Perhaps exact crossings from [laridae](https://github.com/hypertidy/laridae),
  for overlays that must not move a vertex.
- z for vertices of a layer that has none, from the other layers.

## Provenance

This repository was written with Claude (an LLM), directed by Michael Sumner.
It is not part of GDAL. GDAL's policy on AI tools (RFC 111) means that nothing
here is submitted to GDAL as it stands; any upstream work is written
separately by a person.

Apache License 2.0; see `LICENSE` and `NOTICE`. `third_party/` has its own
licences, MPL 2.0 and MIT among them.
