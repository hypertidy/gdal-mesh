"""Compare dissolve with GEOS, through shapely 2.1 or later.

Usage: compare-geos.py WORKDIR MESH LAYER...
MESH was made with create --triangulate from the files LAYER..., in that order,
with the nonzero rule. Checks that the polygons of sets are valid, form a valid
coverage, and equal the overlay of the input; and the same per input feature.
"""
import os
import subprocess
import sys

import numpy as np
import shapely
from osgeo import ogr

ogr.UseExceptions()
work, mesh, files = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(work, exist_ok=True)


def read(f, *fields):
    ds = ogr.Open(f)
    rows = [(None if g.GetGeometryRef() is None else bytes(g.GetGeometryRef().ExportToWkb()),
             *(g.GetField(n) for n in fields)) for g in ds.GetLayer(0)]
    return [np.array(shapely.from_wkb([r[0] for r in rows])), *([r[i + 1] for r in rows] for i in range(len(fields)))]


def dissolve(name, *args):
    f = f"{work}/{name}.gpkg"
    subprocess.run(["gdal", "driver", "mesh", "dissolve", "-q", "--overwrite", mesh, f, *args],
                   check=True, stderr=subprocess.DEVNULL)
    return f


source = shapely.make_valid(np.concatenate([read(f)[0] for f in files]))
total = shapely.area(shapely.union_all(source))
sets, members = read(dissolve("sets"), "features")
members = [tuple(int(i) for i in m.strip("[]").split(",")) for m in members]
print(f"{len(sets)} sets, invalid {(~shapely.is_valid(sets)).sum()},",
      "coverage valid" if shapely.coverage_is_valid(sets) else "COVERAGE NOT VALID,",
      f"area off by {abs(shapely.area(sets).sum() - total) / total:.1e} of the total")

# Each set again: in all its features, and in none of the others.
tree = shapely.STRtree(source)
pick = np.random.default_rng(1).permutation(len(sets))[:400]
worst = 0
for i in pick:
    want = shapely.intersection_all(source[list(members[i])])
    others = [k for k in tree.query(want) if k not in members[i]]
    if others:
        want = shapely.difference(want, shapely.union_all(source[others]))
    worst = max(worst, shapely.area(shapely.symmetric_difference(want, sets[i])))
print(f"{len(pick)} sets against GEOS: largest difference {worst / total:.1e} of the total")

each = read(dissolve("each", "--by", "feature"))[0]
assert len(each) == len(source)
difference = shapely.area(shapely.symmetric_difference(each, source))
print(f"{len(each)} features, invalid {(~shapely.is_valid(each)).sum()},",
      f"largest difference {difference.max() / total:.1e} of the total")
