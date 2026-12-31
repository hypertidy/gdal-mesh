# Mesh format 0.1 (draft)

A mesh is a directory of tables that share vertices by row number, plus a
manifest that says how to read them. It is a container for the
[hypertidy mesh spec](https://github.com/hypertidy/meshcore/blob/main/docs/mesh-spec-v0.2.md);
where this page and that spec differ, the difference is listed below.

This is a draft. It will change before 1.0, and readers check `mesh_format`.

```
example.mesh/
  manifest.json
  vertices.parquet  segments.parquet  edges.parquet
  paths.parquet     features.parquet
  triangles.parquet     constraints.parquet     (form triangles only)
  edge_sources.parquet  set_features.parquet
```

Tables are Parquet by default. Arrow IPC and CSV are also allowed; CSV
coordinates are written with 17 significant digits, so that they read back as
the same doubles.

## Forms

`form` in the manifest says what the directory holds:

- `pool`: vertices, and the paths of the input as segments between them.
  Nothing is triangulated or intersected, or moved unless `snap` is given.
- `triangles`: the same pool, and a constrained Delaunay triangulation of the
  area its segments enclose. The pool's tables are as they would be without it,
  apart from an extra column, and rows for crossings, in `vertices`.

## References

A column that points at another table holds a **0-based row number**, int32.
`refs` in the manifest names the target table of each such column. Row order
therefore matters: a tool that filters or sorts a table must rewrite the
columns that point at it.

## Tables of the pool form

`vertices`: one row per distinct vertex, by first appearance in the input

| column | type | |
|---|---|---|
| x, y | float64 | |
| z, m | float64, optional | present when any input coordinate has one; null where none does |
| origin | string | form `triangles` only: `input`, `crossing` or `added` |

`segments`: one row per input segment, in path order

| column | type | |
|---|---|---|
| s0, s1 | int32 | vertices, in the direction of the input |
| path | int32 | |
| edge | int32 | |

`edges`: one row per distinct undirected segment, by first appearance

| column | type | |
|---|---|---|
| e0, e1 | int32 | vertices, `e0 < e1` |
| count | int32 | segments on the edge; 2 or more is a shared boundary |

`paths`: one row per ring, line or point

| column | type | |
|---|---|---|
| path | int32 | row number |
| feature | int32 | |
| part, ring | int32 | from 0 within the feature, and within the part |
| role | string | `shell`, `hole`, `line` or `point` |
| n | int32 | coordinates, without a ring's closing one |
| start | int32 | vertex of the first coordinate |

`features`: one row per input feature, with or without geometry

| column | type | |
|---|---|---|
| feature | int32 | row number |
| layer | int32 | position in the manifest's `layers`, from 0 |
| fid | int64 | the source FID |
| others | any | the fields of the input layers |

Coordinates are plain columns, not a geometry column, so any table reader can
use them. The `MESH` driver presents `vertices` as points in the mesh's CRS.
Where z or m is null the point has 0; the field is null.

Fields with the same name in several layers, ignoring case, become one column:
int64 or float64 if that holds them all, else string. An input field that is
itself called `feature`, `layer` or `fid` gets the prefix `src_`, and the
manifest lists it in `renamed_fields`.

## Tables of the triangles form

In `vertices` the crossings come after all the input vertices, which keep
their row numbers. With `snap`, a crossing that lands on a vertex is not
repeated. Vertices that `refine` added come last, and the manifest has their
number (`added`, absent before refining). A reader can leave out those on a
constraint without changing any boundary, but for rounding to doubles.

`triangles`: one row per triangle, counter-clockwise

| column | type | |
|---|---|---|
| v0, v1, v2 | int32 | vertices |
| set_id | int32 | the set of features covering it; null where none does |

`set_features`: one row per set and feature in it, by set, then feature

| column | type | |
|---|---|---|
| set_id | int32 | from 0, with none left out |
| feature | int32 | |

No two sets have the same features. `create` numbers them by first appearance
in `triangles`, and `refine` keeps those numbers.

`constraints`: one row per triangle edge that lies on an input segment

| column | type | |
|---|---|---|
| v0, v1 | int32 | vertices, `v0 < v1`; rows are sorted |

`edge_sources`: one row per constraint and input segment on it, by constraint,
then segment

| column | type | |
|---|---|---|
| constraint | int32 | |
| segment | int32 | |
| forward | bool | the segment runs from the constraint's v0 to its v1 |

A side belongs to at most two triangles. Triangles outside everything are left
out; gaps that the input encloses are kept, with a null `set_id`.

A feature covers a triangle when its winding number there is not 0
(`fill_rule: "nonzero"`), odd (`"evenodd"`) or above 0 (`"positive"`). Shells
count as counter-clockwise and holes as clockwise, whatever way the input ran.
Lines cover nothing. This is Annex A of the mesh spec, and `inconsistent_edges`
in the manifest is its self-check: anything but 0 means that some sets may be
wrong.

## Rules

- **Vertex identity** (`vertex_identity: "exact_float"`): two coordinates are
  one vertex when x and y are equal as doubles; -0 equals 0. Nothing is
  snapped unless the manifest has `snap`. z and m take no part: a vertex keeps the first value seen, and the
  manifest counts the coordinates that had another (`z_conflicts`,
  `m_conflicts`).
  In the triangles form the identity is `"noded"`: crossings are vertices too,
  rounded to doubles, and one may have the same coordinates as another vertex.
- **Snapping** (`snap`, a number, only when used): all x and y, crossings
  included but not `added` vertices, are the doubles nearest to multiples of
  this step, and the source coordinates are not kept. In the triangles form no two vertices are then the
  same, and a segment may bend: its constraints run through vertices that were
  near it, joined end to end from `s0` to `s1`.
- **z of new vertices**: a crossing has the mean z of the input edges through
  it that have one at both ends. `crossing_z_conflicts` in the manifest's counts
  is the number of crossings with two edges that differ in z where they cross,
  before any snapping of the crossing. A vertex that refining added has z from the constraint or
  triangle that it was put on. m is null at both.
- **Refining** (`refine`, an object, only when used): the limits of the last
  run, `min_angle` in degrees, `max_area` and `min_length`, each absent when
  there was none. They are what was asked for: triangles in sharp corners may
  not meet them. `segments` and `edges` still refer to input vertices only.
- **Crossings are not vertices** in the pool form. Paths that cross without a common vertex
  stay unconnected, and so does a vertex lying on another path's segment.
- **Rings** lose their closing coordinate and gain a closing segment. The
  first ring of a polygon is its shell, whatever its orientation.
- **Repeated consecutive coordinates** make no segment. They still count in
  `paths.n`, and the manifest has their number (`zero_length_segments`).
- A path's segments are contiguous and joined end to end, and the first starts
  at `paths.start`. A path with one distinct vertex has no segments; `start`
  is the only way to find it.
- Curves are linearized. Members of collections are parts.

`gdal driver mesh info --check` tests these rules on the tables.

## Manifest

```json
{
  "mesh_format": "0.1.0-draft",
  "form": "pool",
  "engine": "gdal-mesh",
  "vertex_identity": "exact_float",
  "index_base": 0,
  "index_type": "int32",
  "table_format": "Parquet",
  "layers": ["inlandwaters"],
  "layer_fields": [["ID", "Province"]],
  "crs": "<WKT2, or null>",
  "extent": [0, 0, 6, 3],
  "counts": { "vertices": 12, "shared_edges": 1, "...": 0 },
  "tables": { "vertices": "vertices.parquet", "...": "..." },
  "refs": { "segments": { "s0": "vertices", "...": "..." } }
}
```

The manifest is written last, so a directory without one is not a mesh. Table
names are plain file names in the directory.

`layer_fields` lists, for each of `layers`, the columns of `features` that hold
its fields, in its order.

The manifest is needed because the table files cannot carry this: GDAL (3.14.0beta2)
does not expose the key-value metadata of a Parquet or Arrow file with no
geometry, and drops a layer's metadata when it writes one.

## Differences from the mesh spec

| here | mesh spec | why |
|---|---|---|
| `paths.start` | none | a point has no segments, so nothing else leads to its vertex |
| no `triangles.depth` | required | `set_id` says what is inside |
| no `constraints.segment`, `count` | optional | they follow from `edge_sources` |
| `edge_sources.constraint` | `edge` | it is a row of `constraints`; `edge` is a row of `edges`, as in `segments` |
| `features.layer` | none | several inputs |
| z at crossings is the mean | interpolated | the segments may not agree; `crossing_z_conflicts` counts them |
| `m` | an ordinary attribute | OGR geometries carry it |
| `part`, `ring` numbering | not stated | |
| `meshspec:*` keys | table metadata | in the manifest, see above |

## GeoArrow

The tables hold plain integer indices because those survive every step tried:
Parquet, Arrow IPC, and OGR in both directions. The storage of the draft
[`geoarrow.triangles`](https://mdsumner.github.io/trianglewins/dev-drafts/geoarrow-triangles-proposal/)
type, a dictionary nested in a fixed-size list, does not: pyarrow 24 will not
write it to Parquet, and OGR cannot read it from Arrow IPC. So `gdal
driver mesh export` writes that type to a file of its own, from the triangles
form. The dictionary is `vertices`, and its indices are the columns of
`triangles`, renumbered by first appearance.

## Open questions

1. int64 references. The writer stops at 2^31 - 1 rows.
2. Tiling or sorting, so that part of a large mesh can be read alone.
3. Where grids and discrete global grids fit, whose vertices can be computed
   from a cell number.
