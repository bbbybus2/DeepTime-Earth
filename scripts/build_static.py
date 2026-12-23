"""Export continental polygons, present-day coastlines and block labels (present-day geometry +
plate ID + valid time) for reconstruction in the browser.

Usage: build_static.py MODEL_DIR LABELS_JSON OUT_JSON
"""
import sys, os, glob, json, math
import pygplates
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import simplify_latlon, encode_polyline, dedupe, clean_time

model_dir, labels_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
R = 6371.0


def export_polys(path, tol, min_area_km2):
    fc = pygplates.FeatureCollection(path)
    names, name_idx = [], {}
    feats = []
    nverts = 0
    for f in fc:
        b, e = f.get_valid_time()
        b, e = clean_time(b), clean_time(e)
        pid = f.get_reconstruction_plate_id()
        nm = (f.get_name() or "").strip()
        if nm not in name_idx:
            name_idx[nm] = len(names); names.append(nm)
        rings = []
        for g in f.get_geometries():
            if isinstance(g, pygplates.PolygonOnSphere):
                if g.get_area() * R * R < min_area_km2:
                    continue
                if g.get_orientation() == pygplates.PolygonOnSphere.Orientation.counter_clockwise:
                    pts = list(reversed(g.to_lat_lon_list()))
                else:
                    pts = g.to_lat_lon_list()
                lats, lons = simplify_latlon([p[0] for p in pts], [p[1] for p in pts], tol, closed=True)
                lats, lons = dedupe(lats, lons)
                if len(lats) >= 3:
                    rings.append(encode_polyline(lats, lons)); nverts += len(lats)
        if rings:
            feats.append([pid, round(b, 2), round(e, 2), name_idx[nm]] + rings)
    print(os.path.basename(path), "features", len(feats), "vertices", nverts)
    return {"names": names, "f": feats}


M = model_dir
continents = export_polys(os.path.join(M, "ContinentalPolygons", "shapes_continents.gpmlz"), 0.09, 300)
coasts = export_polys(os.path.join(M, "Coastlines", "shapes_coasts.gpmlz"), 0.09, 250)

# --- labels: assign plate IDs from static polygons ---
rm = pygplates.RotationModel(sorted(glob.glob(os.path.join(M, "Rotations", "*.rot"))))
static = pygplates.FeatureCollection(os.path.join(M, "StaticPolygons", "static_polygons.gpmlz"))
spolys = []
for f in static:
    b, e = f.get_valid_time()
    for g in f.get_geometries():
        if isinstance(g, pygplates.PolygonOnSphere):
            spolys.append((g, f.get_reconstruction_plate_id(), clean_time(b), clean_time(e), f.get_name()))
labels = json.load(open(labels_path, encoding="utf-8"))
for blk in labels["blocks"]:
    pt = pygplates.PointOnSphere(blk["lat"], blk["lon"])
    hits = [s for s in spolys if s[0].is_point_in_polygon(pt) and s[3] <= 0.0]
    hits.sort(key=lambda s: -s[2])           # longest-lived polygon first
    if not hits:
        print("!! no static polygon for", blk["id"]); continue
    g, pid, b, e, nm = hits[0]
    blk["pid"] = pid; blk["begin"] = b
    print(f'{blk["id"]:13s} pid={pid:6d} begin={b:7.1f} polygon={nm!r}')
json.dump({"continents": continents, "coasts": coasts, "labels": labels}, open(out_path, "w", encoding="utf-8"),
          separators=(",", ":"), ensure_ascii=False)
print("bytes", os.path.getsize(out_path))
