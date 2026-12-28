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
```

Tables are Parquet by default. Arrow IPC and CSV are also allowed; CSV
coordinates are written with 17 significant digits, so that they read back as
the same doubles.

## Forms

`form` in the manifest says what the directory holds. Version 0.1 defines one:

- `pool`: vertices, and the paths of the input as segments between them.
  Nothing is triangulated, moved or intersected.

`triangles` is planned: a pool plus `triangles`, `constraints`,
`edge_sources` and `set_features`, as in the mesh spec. Readers refuse a form
they do not know, unless they only need the tables it shares with one they do.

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
| fid | int64 | the source FID |
| others | any | the fields of the input layer |

Coordinates are plain columns, not a geometry column, so any table reader can
use them. The `MESH` driver presents `vertices` as points in the mesh's CRS. Where z or m is
null the point has 0, as OGR points cannot leave one out; the field is null.

An input field that is itself called `feature` or `fid` gets the prefix
`src_`, and the manifest lists it in `renamed_fields`.

## Rules

- **Vertex identity** (`vertex_identity: "exact_float"`): two coordinates are
  one vertex when x and y are equal as doubles; -0 equals 0. Nothing is
  snapped. z and m take no part: a vertex keeps the first value seen, and the
  manifest counts the coordinates that had another (`z_conflicts`,
  `m_conflicts`).
- **Crossings are not vertices.** Paths that cross without a common vertex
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
  "source_layer": "inlandwaters",
  "crs": "<WKT2, or null>",
  "extent": [0, 0, 6, 3],
  "counts": { "vertices": 12, "shared_edges": 1, "...": 0 },
  "tables": { "vertices": "vertices.parquet", "...": "..." },
  "refs": { "segments": { "s0": "vertices", "...": "..." } }
}
```

The manifest is written last, so a directory without one is not a mesh. Table
names are plain file names in the directory.

It is needed because the table files cannot carry this: GDAL (3.14.0beta2)
does not expose the key-value metadata of a Parquet or Arrow file with no
geometry, and drops a layer's metadata when it writes one.

## Differences from the mesh spec

| here | mesh spec | why |
|---|---|---|
| `paths.start` | none | a point has no segments, so nothing else leads to its vertex |
| `m` | an ordinary attribute | OGR geometries carry it |
| `part`, `ring` numbering | not stated | |
| `meshspec:*` keys | table metadata | in the manifest, see above |

## GeoArrow

The tables hold plain integer indices because those survive every step tried:
Parquet, Arrow IPC, and OGR in both directions. The storage of the draft
[`geoarrow.triangles`](https://mdsumner.github.io/trianglewins/dev-drafts/geoarrow-triangles-proposal/)
type, a dictionary nested in a fixed-size list, does not: pyarrow 24 will not
write it to Parquet, and OGR cannot read it from Arrow IPC. So that type is
planned as an export from the triangle form. The two hold the same thing: the
dictionary is `vertices`, and its indices are the columns of `triangles`,
renumbered by first appearance.

## Open questions

1. int64 references. The writer stops at 2^31 - 1 rows.
2. Tiling or sorting, so that part of a large mesh can be read alone.
3. Where grids and discrete global grids fit, whose vertices can be computed
   from a cell number.
