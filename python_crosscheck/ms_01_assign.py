"""Multi-scale: assign cells to STATE and NSW CATCHMENT (centroid-in-polygon).
Reuses national_cell_divisions.csv centroids for all 3018 cells.
British/Australian spelling. GDA94 lat/lon throughout — no reprojection."""
import numpy as np, pandas as pd, shapefile
from shapely.geometry import Polygon, MultiPolygon, Point
from shapely.prepared import prep
from shapely.strtree import STRtree

GIS = "/sessions/vibrant-optimistic-tesla/mnt/GIS DATA"
OUT = "."

cells = pd.read_csv("national_cell_divisions.csv")  # cell_id, lon, lat, division
print("cells", cells.shape)

# ---- STATE polygons (StateOutline.shp; field STATE) ----
from shapely.ops import unary_union
r = shapefile.Reader(f"{GIS}/StateOutline")
state_polys = {}
for rec, sh in zip(r.records(), r.shapes()):
    st = rec["STATE"]
    parts = list(sh.parts) + [len(sh.points)]
    rings = [sh.points[parts[i]:parts[i+1]] for i in range(len(parts)-1)]
    polys = [Polygon(ring) for ring in rings if len(ring) >= 4]
    state_polys[st] = unary_union(polys)

# Merge ACT into NSW
state_polys["NSW"] = unary_union([state_polys["NSW"], state_polys["ACT"]])
del state_polys["ACT"]

names = list(state_polys.keys())
geoms = [state_polys[n] for n in names]
prepd = [prep(g) for g in geoms]
tree = STRtree(geoms)
geom_to_name = {id(g): n for g, n in zip(geoms, names)}

def assign(lon, lat, geoms, prepd, tree, names):
    out = []
    for x, y in zip(lon, lat):
        pt = Point(x, y)
        hit = None
        for j in tree.query(pt):
            if prepd[j].contains(pt) or geoms[j].covers(pt):
                hit = names[j]; break
        out.append(hit)
    return out

cells["state"] = assign(cells.lon.values, cells.lat.values, geoms, prepd, tree, names)
print("state counts:\n", cells.state.value_counts(dropna=False))

# ---- NSW CATCHMENTS (Catchments.shp; field TAG) ----
_cb = "/tmp/catch/Catchments"
rc = shapefile.Reader(shp=open(_cb+".shp","rb"), dbf=open(_cb+".dbf","rb"), shx=open(_cb+".shx","rb"))
cat_polys = {}
for rec, sh in zip(rc.records(), rc.shapes()):
    tag = rec["TAG"]
    parts = list(sh.parts) + [len(sh.points)]
    rings = [sh.points[parts[i]:parts[i+1]] for i in range(len(parts)-1)]
    polys = [Polygon(ring) for ring in rings if len(ring) >= 4]
    g = unary_union(polys)
    if tag in cat_polys:
        cat_polys[tag] = unary_union([cat_polys[tag], g])
    else:
        cat_polys[tag] = g
cnames = list(cat_polys.keys())
cgeoms = [cat_polys[n] for n in cnames]
cprep = [prep(g) for g in cgeoms]
ctree = STRtree(cgeoms)

# Only assign catchments to NSW cells (centroid in NSW state)
nsw_mask = cells.state.values == "NSW"
cells["catchment"] = None
sub = cells[nsw_mask]
cat_assign = assign(sub.lon.values, sub.lat.values, cgeoms, cprep, ctree, cnames)
cells.loc[nsw_mask, "catchment"] = cat_assign
print("NSW cells:", nsw_mask.sum(), "assigned to catchment:", sum(c is not None for c in cat_assign))

cells.to_csv("ms_cell_state_catchment.csv", index=False)
print("saved ms_cell_state_catchment.csv")
print(cells.head())
