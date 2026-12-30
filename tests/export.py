"""gdal driver mesh export, read back with pyarrow and compared with the mesh.

Usage: export.py WORKDIR [MESH]   (GDAL_DRIVER_PATH must hold the plugin)
Without MESH, small ones are made, and errors are tested too. A mesh must have
Parquet tables.
"""
import json
import os
import shutil
import subprocess
import sys

try:
    import numpy as np
    import pyarrow as pa
    import pyarrow.ipc as ipc
    import pyarrow.parquet as pq
except ImportError as e:
    print("skipped:", e)
    sys.exit(77)


def gdal(*args, fails=None):
    r = subprocess.run(["gdal", "driver", "mesh", *args], capture_output=True, text=True)
    if fails is None:
        assert r.returncode == 0, r.stderr
    else:
        assert r.returncode != 0 and fails in r.stderr, (args, r.stderr)
    return r.stderr


def bits(a):
    return np.asarray(a, "f8").view("u8")


def check(mesh, work):
    """Every column of every export, against the tables of the mesh."""
    t = {n: pq.read_table(f"{mesh}/{n}.parquet")
         for n in ("vertices", "triangles", "constraints", "set_features")}
    manifest = json.load(open(f"{mesh}/manifest.json"))
    dims = [d for d in "xyzm" if d in t["vertices"].column_names]
    xy = np.column_stack([t["vertices"][d].to_numpy() for d in dims])
    tri = np.column_stack([t["triangles"][c].to_numpy() for c in ("v0", "v1", "v2")])
    constraints = set(zip(t["constraints"]["v0"].to_pylist(), t["constraints"]["v1"].to_pylist()))
    features = {}
    for s, f in zip(t["set_features"]["set_id"].to_pylist(), t["set_features"]["feature"].to_pylist()):
        features.setdefault(s, []).append(f)
    sets = t["triangles"]["set_id"].to_pylist()
    for ext in ("arrow", "arrows", "parquet"):
        f = f"{work}/out.{ext}"
        gdal("export", mesh, f, "--overwrite")
        if ext == "parquet":
            tab = pq.read_table(f)
        else:
            tab = (ipc.open_file if ext == "arrow" else ipc.open_stream)(f).read_all()
        tab.validate(full=True)
        field = tab.schema.field("triangles")
        assert not field.nullable and field.type.list_size == 3
        # Parquet has its own name for what a list holds.
        assert field.type.value_field.name == ("element" if ext == "parquet" else "vertices")
        assert not field.type.value_field.nullable
        assert field.metadata[b"ARROW:extension:name"] == b"geoarrow.triangles"
        meta = json.loads(field.metadata[b"ARROW:extension:metadata"])
        assert meta["vertex_identity"] == "noded"
        assert ("crs" in meta) == (manifest["crs"] is not None)
        if "crs" in meta:
            assert meta["crs_type"] == "projjson" and meta["crs"]["type"].endswith("CRS")

        flat = pa.concat_arrays([c.flatten() for c in tab["triangles"].chunks]) if len(tab) else None
        if flat is not None:
            if ext == "parquet":
                assert pa.types.is_struct(field.type.value_type)
                pool, ids = flat, np.arange(len(flat))
            else:
                assert field.type.value_type.index_type == pa.int32()
                pool, ids = flat.dictionary, flat.indices.to_numpy()
                # Vertices are numbered by first appearance, and all are used.
                _, first = np.unique(ids, return_index=True)
                assert len(first) == len(pool) and (np.diff(first) > 0).all()
                # Two triangles share an id exactly when they share a vertex.
                pairs = np.unique(np.column_stack([ids, tri.ravel()]), axis=0)
                assert len(pairs) == len(pool) == len(np.unique(tri))
            assert [c.name for c in pool.type] == dims and pool.null_count == 0
            got = np.column_stack([pool.field(i).to_numpy() for i in range(len(dims))])[ids]
            want = xy[tri.ravel()]
            assert (np.isnan(got) == np.isnan(want)).all()
            assert (bits(np.nan_to_num(got)) == bits(np.nan_to_num(want))).all()
        assert tab["set_id"].to_pylist() == sets
        assert tab["features"].to_pylist() == [features.get(s, []) for s in sets]
        assert tab["constrained"].to_pylist() == [
            [(min(a, b), max(a, b)) in constraints for a, b in ((p, q), (q, r), (r, p))]
            for p, q, r in tri.tolist()]
    return len(tri)


def messages(f):
    """Kinds of message in a stream."""
    r, out = ipc.MessageReader.open_stream(f), []
    while True:
        try:
            out.append(r.read_next_message().type)
        except StopIteration:
            return out


def small(work):
    def write(name, *features, crs=None):
        fc = {"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": {}, "geometry": g} for g in features]}
        json.dump(fc, open(f"{work}/{name}.geojson", "w"))
        return f"{work}/{name}.geojson"

    def square(x, y, s, *z):
        r = [[x, y, *z], [x + s, y, *z], [x + s, y + s, *z], [x, y + s, *z], [x, y, *z]]
        return {"type": "Polygon", "coordinates": [r]}

    hole = square(0, 0, 3)
    hole["coordinates"] += square(1, 1, 1)["coordinates"]
    point = {"type": "Point", "coordinates": [0.5, 0.5]}
    a = write("a", hole, square(2, 2, 3), point)
    gdal("create", "-q", "--triangulate", "--table-format", "Parquet", a, f"{work}/a.mesh")
    assert check(f"{work}/a.mesh", work) > 0
    meta = pq.read_schema(f"{work}/out.parquet").field("triangles").metadata
    assert json.loads(meta[b"ARROW:extension:metadata"])["crs"]["id"]["code"] in (4326, "CRS84")

    # z, which crossings do not have, and no CRS.
    with open(f"{work}/z.csv", "w") as f:
        f.write('WKT\n"POLYGON Z ((0 0 1,2 0 1,2 2 1,0 2 1,0 0 1))"\n'
                '"POLYGON Z ((1 1 5,3 1 5,3 3 5,1 3 5,1 1 5))"\n')
    gdal("create", "-q", "--triangulate", "--table-format", "Parquet", f"{work}/z.csv", f"{work}/z.mesh")
    check(f"{work}/z.mesh", work)
    assert "2 vertices" in gdal("export", f"{work}/z.mesh", f"{work}/z.arrow")

    # No triangles at all.
    gdal("create", "-q", "--triangulate", "--table-format", "Parquet", write("none"), f"{work}/none.mesh")
    assert check(f"{work}/none.mesh", work) == 0

    # More than one batch, and one dictionary for them all.
    n = 190
    big = write("big", *(square(i, j, 1) for i in range(n) for j in range(n)))
    gdal("create", "-q", "--triangulate", "--table-format", "Parquet", big, f"{work}/big.mesh")
    assert check(f"{work}/big.mesh", work) == 2 * n * n
    assert messages(f"{work}/out.arrows") == ["schema", "dictionary", "record batch", "record batch"]

    # Refusals.
    gdal("create", "-q", "--table-format", "Parquet", a, f"{work}/pool.mesh")
    gdal("export", f"{work}/pool.mesh", f"{work}/p.arrow", fails="--triangulate")
    gdal("export", f"{work}/a.mesh", f"{work}/p.json", fails="must end in")
    gdal("export", f"{work}/a.mesh", f"{work}/z.arrow", fails="--overwrite")
    gdal("export", f"{work}/a.mesh", f"{work}/no/such.arrow", fails="Cannot create")
    assert not os.path.exists(f"{work}/p.arrow") and not os.path.exists(f"{work}/p.json")
    if os.path.exists("/dev/full"):
        os.symlink("/dev/full", f"{work}/full.arrow")
        gdal("export", f"{work}/a.mesh", f"{work}/full.arrow", "--overwrite", fails="cannot")


work = sys.argv[1]
if len(sys.argv) > 2:
    os.makedirs(work, exist_ok=True)
    print("export OK:", check(sys.argv[2], work), "triangles")
else:
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    small(work)
    print("export OK")
