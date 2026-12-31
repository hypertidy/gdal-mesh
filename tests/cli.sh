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

# Triangles from two layers. "size" is a number in one and text in the other.
sq() { echo "\"POLYGON (($1 $2,$(($1+$3)) $2,$(($1+$3)) $(($2+$3)),$1 $(($2+$3)),$1 $2))\""; }
printf 'WKT,size,layer\n%s,1,p\n%s,2,q\n' "$(sq 0 0 4)" "$(sq 4 0 4)" > "$W/one.csv"
printf 'WKT,size\n%s,big\n%s,small\n' "$(sq 2 2 4)" "$(sq 20 20 1)" > "$W/two.csv"
printf '"WKT","Integer","String"' > "$W/one.csvt"
T="gdal driver mesh create -q --triangulate --table-format $F"
$T "$W/one.csv" "$W/two.csv" "$W/tri.mesh"
gdal driver mesh info --check "$W/tri.mesh" > "$W/tri.json"
for want in '"form": *"triangles"' '"noded"' '"features": *4' '"sets": *6' \
    '"max_cover": *2' '"inconsistent_edges": *0' '"uncovered_triangles": *0' \
    '"layer": *"src_layer"' '"ok": *true'; do has "$W/tri.json" "$want"; done
ogrinfo -ro -al "$W/tri.mesh" features > "$W/tf.txt"
has "$W/tf.txt" 'size (String) = 2'
has "$W/tf.txt" 'size (String) = small'
has "$W/tf.txt" 'layer (Integer) = 1'
has "$W/tf.txt" 'src_layer (String) = q'
# The same layer cannot be given twice.
if $T "$W/one.csv" "$W/x.mesh" -l one -l one 2>/dev/null; then fail "one layer twice"; fi
# A crossing that cannot be placed in doubles is an error, not a bad mesh: a
# corner of the first square is almost on a side of the second.
cat > "$W/near.csv" <<'C'
WKT
"POLYGON ((500050 5200050,500060 5200050,500060 5200060,500050 5200060,500050 5200050))"
"POLYGON ((500049.49747468304 5200049.497474683,500056.5685424949 5200056.568542495,500049.49747468304 5200063.639610306,500042.4264068712 5200056.568542495,500049.49747468304 5200049.497474683))"
C
if $T "$W/near.csv" "$W/near.mesh" 2> "$W/near.err"; then
    fail "the near-coincident case now works: update the test and README"
fi
has "$W/near.err" 'nearly coincide'
[ ! -e "$W/near.mesh" ] || fail "a failed triangulation left files"
has "$W/near.err" 'with --snap'
# On a grid it works. A step finer than doubles allow is refused.
$T "$W/near.csv" "$W/snap.mesh" --snap 0.001
gdal driver mesh info --check "$W/snap.mesh" > "$W/snap.json"
for want in '"snap": *0.001' '"sets": *3' '"max_cover": *2' '"ok": *true'; do
    has "$W/snap.json" "$want"; done
ogrinfo -ro -al "$W/snap.mesh" vertices > "$W/snapv.txt"
has "$W/snapv.txt" 'x (Real) = 500049.497$'
if $T "$W/near.csv" "$W/x.mesh" --snap 1e-9 2> "$W/fine.err"; then fail "too fine"; fi
has "$W/fine.err" 'too small'
if $T "$W/near.csv" "$W/x.mesh" --snap 0 2>/dev/null; then fail "--snap 0"; fi
# Polygons smaller than the grid vanish, with a warning.
$T "$W/near.csv" "$W/coarse.mesh" --snap 1000 2> "$W/coarse.err"
has "$W/coarse.err" '2 polygon features cover no triangle'
gdal driver mesh info --check "$W/coarse.mesh" > /dev/null
# The pool form can be snapped too: the squares now share a side.
printf 'WKT\n%s\n"POLYGON ((4.01 0,8 0,8 4,3.99 4,4.01 0))"\n' "$(sq 0 0 4)" > "$W/gap.csv"
gdal driver mesh create -q "$W/gap.csv" "$W/gap.mesh" --table-format "$F" --snap 0.1
gdal driver mesh info --check "$W/gap.mesh" > "$W/gap.json"
has "$W/gap.json" '"shared_edges": *1,'
if [ "$F" = CSV ]; then
    cp -r "$W/gap.mesh" "$W/off.mesh"
    sed '2s/^[^,]*/0.05/' "$W/gap.mesh/vertices.csv" > "$W/off.mesh/vertices.csv"
    if gdal driver mesh info --check "$W/off.mesh" 2> "$W/off.err" >/dev/null; then
        fail "--check passed a vertex off the grid"
    fi
    has "$W/off.err" 'not on the snapping grid'
fi
# Different CRS, and only lines: refused, and nothing is left behind.
if $T "$W/one.csv" "$W/in.geojson" "$W/x.mesh" 2>/dev/null; then fail "mixed CRS"; fi
printf 'WKT\n"LINESTRING (0 0,1 1)"\n' > "$W/line.csv"
if $T "$W/line.csv" "$W/x.mesh" 2>"$W/line.err"; then fail "meshed a line"; fi
has "$W/line.err" 'needs polygons'
[ ! -e "$W/x.mesh" ] || fail "a failed create left $W/x.mesh"
if gdal driver mesh create "$W/one.csv" "$W/x.mesh" --rule evenodd 2>/dev/null; then
    fail "--rule without --triangulate"
fi
if [ "$F" = CSV ]; then
    # A wrong covering set is caught.
    cp -r "$W/tri.mesh" "$W/bad2.mesh"
    sed '2s/,0$/,1/' "$W/tri.mesh/triangles.csv" > "$W/bad2.mesh/triangles.csv"
    cmp -s "$W/tri.mesh/triangles.csv" "$W/bad2.mesh/triangles.csv" && fail "sed did nothing"
    if gdal driver mesh info --check "$W/bad2.mesh" 2>"$W/bad2.err" >/dev/null; then
        fail "--check passed a wrong covering set"
    fi
    has "$W/bad2.err" 'covering sets are not'
fi

# Back to polygons: the 6 sets, with the fields of both layers.
D="gdal driver mesh dissolve -q"
$D "$W/tri.mesh" "$W/sets.geojson"
ogrinfo -ro -al "$W/sets.geojson" > "$W/sets.txt"
for want in 'Feature Count: 6' 'one_size (String) = 1' 'two_size (String) = big' \
    'one_src_layer (String) = q' 'two_fid (Integer) = 2' 'n_features (Integer) = 2'; do
    has "$W/sets.txt" "$want"; done
grep -q two_src_layer "$W/sets.txt" && fail "a field in a layer that lacks it"
# Per feature, then per value of a field: 4 squares, and the two layers' names.
$D "$W/tri.mesh" "$W/each.geojson" --by feature
ogrinfo -ro -al "$W/each.geojson" > "$W/each.txt"
has "$W/each.txt" 'Feature Count: 4'
has "$W/each.txt" 'layer (String) = two'
$D "$W/tri.mesh" "$W/field.geojson" --field layer
ogrinfo -ro -al "$W/field.geojson" > "$W/field.txt"
has "$W/field.txt" 'Feature Count: 2'
has "$W/field.txt" 'n_features (Integer) = 2'
# Refusals.
if $D "$W/tri.mesh" "$W/each.geojson" 2>/dev/null; then fail "wrote over a file"; fi
$D "$W/tri.mesh" "$W/each.geojson" --overwrite
if $D "$W/tri.mesh" "$W/tri.mesh" --overwrite 2>/dev/null; then fail "wrote over the mesh"; fi
if $D "$W/o.mesh" "$W/x.geojson" 2>/dev/null; then fail "dissolved a pool"; fi
if $D "$W/tri.mesh" "$W/x.geojson" --field nope 2>/dev/null; then fail "no such field"; fi
if $D "$W/tri.mesh" "$W/x.geojson" --field size --by set 2>/dev/null; then fail "--by and --field"; fi
[ ! -e "$W/x.geojson" ] || fail "a failed dissolve left a file"

# Refined: the same sets, and dissolved the same polygons as before.
R="gdal driver mesh refine -q"
$R "$W/tri.mesh" "$W/fine.mesh" --max-area 0.1
gdal driver mesh info --check "$W/fine.mesh" > "$W/fine.json"
for want in '"sets": *6' '"max_cover": *2' '"ok": *true' '"max_area": *0.1' \
    '"min_angle": *20' '"crossings": *[1-9]' '"added": *[1-9]'; do
    has "$W/fine.json" "$want"; done
ogrinfo -ro -al "$W/fine.mesh" vertices > "$W/finev.txt"
has "$W/finev.txt" 'origin (String) = added'
# Rings may start elsewhere, so of coordinates only the number is compared.
for m in tri fine; do
    $D "$W/$m.mesh" "$W/$m.geojson" --by feature
    ogrinfo -ro -al -so "$W/$m.geojson" | grep -E 'Count|Extent' > "$W/$m.txt"
    ogrinfo -ro -q "$W/$m.geojson" -sql "SELECT layer, source_fid, \
        CAST(OGR_GEOM_AREA AS numeric(20,9)) AS area FROM dissolved" |
        sed "/POLYGON/s/[^,]//g" >> "$W/$m.txt"
done
[ "$(grep -c 'area (Real) = [1-9]' "$W/tri.txt")" = 4 ] || fail "no areas in $W/tri.txt"
cmp "$W/tri.txt" "$W/fine.txt" || fail "refining changed the polygons"
# Again, on a snapped mesh, and with input vertices that keep their rows.
$R "$W/fine.mesh" "$W/finer.mesh" --max-area 0.02 --min-angle 25
gdal driver mesh info --check "$W/finer.mesh" > /dev/null
$R "$W/snap.mesh" "$W/snapfine.mesh"
gdal driver mesh info --check "$W/snapfine.mesh" > "$W/snapfine.json"
has "$W/snapfine.json" '"snap": *0.001'
if [ "$F" = CSV ]; then
    n=$(grep -c input "$W/tri.mesh/vertices.csv")
    head -"$n" "$W/tri.mesh/vertices.csv" > "$W/v1.csv"
    head -"$n" "$W/fine.mesh/vertices.csv" | cmp - "$W/v1.csv" || fail "input vertices changed"
    head -1 "$W/tri.mesh/edge_sources.csv" | grep -q '^"*constraint' || fail "edge_sources"
    for m in fine finer; do
        cmp "$W/tri.mesh/set_features.csv" "$W/$m.mesh/set_features.csv" || fail "sets renumbered"
    done
    # Sets may be in any order, but each is listed once.
    cp -r "$W/tri.mesh" "$W/twice.mesh"
    echo 6,0 >> "$W/twice.mesh/set_features.csv"
    if gdal driver mesh info --check "$W/twice.mesh" 2>"$W/twice.err" >/dev/null; then
        fail "--check passed a set listed twice"
    fi
    has "$W/twice.err" 'covering sets are not'
fi
# Refusals leave nothing behind.
if $R "$W/tri.mesh" "$W/x.mesh" --min-angle 0 2>/dev/null; then fail "nothing to refine"; fi
if $R "$W/tri.mesh" "$W/x.mesh" --max-area 1e-3 --max-added 10 2> "$W/many.err"; then
    fail "--max-added"; fi
has "$W/many.err" 'min-length'
if $R "$W/o.mesh" "$W/x.mesh" 2>/dev/null; then fail "refined a pool"; fi
if $R "$W/tri.mesh" "$W/tri.mesh" --overwrite 2>/dev/null; then fail "refined in place"; fi
if $R "$W/tri.mesh" "$W/fine.mesh" 2>/dev/null; then fail "refine overwrote"; fi
[ ! -e "$W/x.mesh" ] || fail "a failed refine left $W/x.mesh"
gdal driver mesh info --check "$W/tri.mesh" > /dev/null

# z: crossings get the mean of the edges, and refined vertices are between.
printf 'WKT\n"POLYGON Z ((0 0 1,4 0 1,4 4 1,0 4 1,0 0 1))"\n"POLYGON Z ((2 2 5,6 2 5,6 6 5,2 6 5,2 2 5))"\n' > "$W/z.csv"
$T "$W/z.csv" "$W/z.mesh" 2> "$W/z.err"
has "$W/z.err" '2 crossings are of edges at different heights, up to 4 apart'
gdal driver mesh info --check "$W/z.mesh" > "$W/z.json"
has "$W/z.json" '"crossing_z_conflicts": *2'
$R "$W/z.mesh" "$W/zfine.mesh" --max-area 0.5
gdal driver mesh info --check "$W/zfine.mesh" > "$W/zfine.json"
has "$W/zfine.json" '"crossing_z_conflicts": *2'
for q in "z origin = 'crossing' AND z = 3" "zfine origin = 'crossing' AND z = 3"; do
    ogrinfo -ro -al -so -where "${q#* }" "$W/${q%% *}.mesh" vertices > "$W/zq.txt"
    has "$W/zq.txt" 'Feature Count: 2'
done
ogrinfo -ro -al -so -where "z IS NULL OR z < 1 OR z > 5" "$W/zfine.mesh" vertices > "$W/zq.txt"
has "$W/zq.txt" 'Feature Count: 0'
ogrinfo -ro -al -so -where "origin = 'added' AND z > 1 AND z < 5" "$W/zfine.mesh" vertices > "$W/zq.txt"
has "$W/zq.txt" 'Feature Count: [1-9]'

# No features at all.
echo '{"type":"FeatureCollection","features":[]}' > "$W/none.geojson"
gdal driver mesh create "$W/none.geojson" "$W/none.mesh" --table-format "$F"
gdal driver mesh info --check "$W/none.mesh" > /dev/null
ogrinfo -ro -al "$W/none.mesh" vertices > /dev/null
$T "$W/none.geojson" "$W/none2.mesh"
gdal driver mesh info --check "$W/none2.mesh" > /dev/null
$D "$W/none2.mesh" "$W/none.csv"
$R "$W/none2.mesh" "$W/none3.mesh"
gdal driver mesh info --check "$W/none3.mesh" > /dev/null
echo "cli $F OK"
