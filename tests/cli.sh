#!/bin/sh
# create, info and the MESH driver on small inputs.
# Usage: cli.sh WORKDIR TABLE_FORMAT   (GDAL_DRIVER_PATH must hold the plugin)
set -eu
W=$1
F=$2
gdal --formats | grep -q "^ *$F " || exit 77
rm -rf "$W" && mkdir -p "$W"
fail() { echo "FAIL: $1"; exit 1; }
has() { grep -q "$2" "$1" || { cat "$1"; fail "$1 lacks $2"; }; }

# Two squares sharing a side, the first with a hole; a line that crosses them;
# a point on a corner; a feature with no geometry. A field is called fid.
cat > "$W/in.geojson" <<'J'
{"type":"FeatureCollection","features":[
{"type":"Feature","properties":{"name":"a","fid":7},"geometry":{"type":"Polygon","coordinates":
 [[[0,0],[3,0],[3,3],[0,3],[0,0]],[[1,1],[1,2],[2,2],[2,1],[1,1]]]}},
{"type":"Feature","properties":{"name":"b","fid":8},"geometry":{"type":"MultiPolygon","coordinates":
 [[[[3,0],[6,0],[6,3],[3,3],[3,0]]]]}},
{"type":"Feature","properties":{"name":"c","fid":9},"geometry":{"type":"LineString","coordinates":
 [[0,0],[0.30000000000000004,0.3],[0.3,0.3],[0.3,0.3],[6,3]]}},
{"type":"Feature","properties":{"name":"d","fid":10},"geometry":{"type":"Point","coordinates":[6,3]}},
{"type":"Feature","properties":{"name":"e","fid":11},"geometry":null}]}
J
gdal driver mesh create "$W/in.geojson" "$W/o.mesh" --table-format "$F"
gdal driver mesh info --check "$W/o.mesh" > "$W/info.json"
for want in '"vertices": *12' '"segments": *15' '"edges": *14' \
    '"shared_edges": *1,' '"paths": *5' '"features": *5' \
    '"zero_length_segments": *1' '"ok": *true' '"form": *"pool"' 'WGS 84'; do
    has "$W/info.json" "$want"
done

# The driver: five layers, and neighbouring doubles kept apart by the tables.
ogrinfo -ro "$W/o.mesh" > "$W/layers.txt"
has "$W/layers.txt" "MESH"
for l in vertices segments edges paths features; do has "$W/layers.txt" "$l"; done
ogrinfo -ro -al "$W/o.mesh" features > "$W/features.txt"
has "$W/features.txt" 'src_fid (.*) = 11'
ogrinfo -ro -al -where "role = 'point'" "$W/o.mesh" paths > "$W/point.txt"
has "$W/point.txt" 'Feature Count: 1'
has "$W/point.txt" 'start (Integer) = 9'

# Vertices are points in the CRS of the input, x first; the rest are tables.
ogrinfo -ro -al -so "$W/o.mesh" vertices > "$W/v.txt"
has "$W/v.txt" 'Geometry: Point'
has "$W/v.txt" 'WGS 84'
has "$W/v.txt" 'Extent: (0.000000, 0.000000) - (6.000000, 3.000000)'
has "$W/v.txt" '^x: Real'
ogrinfo -ro -al -spat 5 -1 7 1 "$W/o.mesh" vertices > "$W/spat.txt"
has "$W/spat.txt" 'Feature Count: 1'
has "$W/spat.txt" 'POINT (6 0)'
ogrinfo -ro -al -so "$W/o.mesh" segments > "$W/s.txt"
has "$W/s.txt" 'Geometry: None'

# Existing output: refused, then replaced; a directory that is not a mesh is
# never touched.
if gdal driver mesh create "$W/in.geojson" "$W/o.mesh" 2>/dev/null; then
    fail "wrote over a mesh without --overwrite"
fi
gdal driver mesh create "$W/in.geojson" "$W/o.mesh" --overwrite \
    --table-format "$F" --where "name = 'b'"
gdal driver mesh info --check "$W/o.mesh" > "$W/info2.json"
has "$W/info2.json" '"vertices": *4'
mkdir "$W/other" && echo keep > "$W/other/manifest.json"
if gdal driver mesh create "$W/in.geojson" "$W/other" --overwrite 2>/dev/null; then
    fail "wrote into a directory that is not a mesh"
fi
[ "$(cat "$W/other/manifest.json")" = keep ] || fail "changed another manifest"

# A broken table is caught.
if [ "$F" = CSV ]; then
    cp -r "$W/o.mesh" "$W/bad.mesh"
    sed '2s/^0,1/0,99/' "$W/o.mesh/segments.csv" > "$W/bad.mesh/segments.csv"
    cmp -s "$W/o.mesh/segments.csv" "$W/bad.mesh/segments.csv" && fail "sed did nothing"
    if gdal driver mesh info --check "$W/bad.mesh" > /dev/null 2>&1; then
        fail "--check passed a broken mesh"
    fi
fi

# Other geometry types: a TIN with z, a curve, a nested collection with m.
cat > "$W/types.csv" <<'C'
id,WKT
1,"TIN Z (((0 0 1,1 0 2,0 1 3,0 0 1)),((1 0 2,1 1 4,0 1 9,1 0 2)))"
2,"COMPOUNDCURVE (CIRCULARSTRING (10 0,11 1,12 0),(12 0,13 0))"
3,"GEOMETRYCOLLECTION M (POINT M (20 0 5),MULTILINESTRING M ((20 0 5,21 0 6)))"
C
gdal driver mesh create "$W/types.csv" "$W/types.mesh" --table-format "$F" \
    2> "$W/types.err"
has "$W/types.err" 'another z or m'
gdal driver mesh info --check "$W/types.mesh" > "$W/types.json"
has "$W/types.json" '"z_conflicts": *1'
has "$W/types.json" '"shared_edges": *1,'
has "$W/types.json" '"paths": *5'

ogrinfo -ro -al "$W/types.mesh" vertices > "$W/zm.txt"
has "$W/zm.txt" 'POINT ZM (0 0 1'
has "$W/zm.txt" 'POINT ZM (20 0 .* 5)'
grep POINT "$W/zm.txt"

# No features at all.
echo '{"type":"FeatureCollection","features":[]}' > "$W/none.geojson"
gdal driver mesh create "$W/none.geojson" "$W/none.mesh" --table-format "$F"
gdal driver mesh info --check "$W/none.mesh" > /dev/null
ogrinfo -ro -al "$W/none.mesh" vertices > /dev/null
echo "cli $F OK"
