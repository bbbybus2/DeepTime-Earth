"""Build the volcanic layers: large igneous provinces (curated catalogue + published polygons),
other dated volcanic features (seamounts, aseismic ridges, oceanic plateaus, continental volcanics),
mantle-plume hotspots with model-predicted hotspot tracks, and located events.

All present-day geometries are (re)assigned plate IDs from the plate model's static polygons, so they
move consistently with the continents. Hotspot-track seamounts are generated at the (fixed) plume
position every 2 Myr and carried through the resolved plate topologies with pygplates.TopologicalModel,
which also deactivates them when they are subducted.

Usage: build_volcanics.py MODEL_DIR JOHANSSON_GPMLZ WHITTAKER_GPMLZ DATA_DIR OUT_JSON
"""
import sys, os, glob, json, math, re, time
import pygplates
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import simplify_latlon, encode_polyline, dedupe, clean_time

model_dir, johansson_path, whittaker_path, data_dir, out_path = sys.argv[1:6]
R = 6371.0
M = model_dir
rm = pygplates.RotationModel(sorted(glob.glob(os.path.join(M, "Rotations", "*.rot"))))

# ---------- static polygons (present day) ----------
spolys = []
for f in pygplates.FeatureCollection(os.path.join(M, "StaticPolygons", "static_polygons.gpmlz")):
    b, e = f.get_valid_time()
    if clean_time(e) > 0:
        continue
    for g in f.get_geometries():
        if isinstance(g, pygplates.PolygonOnSphere):
            spolys.append((g, f.get_reconstruction_plate_id(), clean_time(b), f.get_name() or ""))
cont = []
for f in pygplates.FeatureCollection(os.path.join(M, "ContinentalPolygons", "shapes_continents.gpmlz")):
    for g in f.get_geometries():
        if isinstance(g, pygplates.PolygonOnSphere):
            cont.append(g)


def plate_at(lat, lon):
    pt = pygplates.PointOnSphere(lat, lon)
    hits = [s for s in spolys if s[0].is_point_in_polygon(pt)]
    if not hits:
        # nearest polygon within 300 km
        best = None
        for s in spolys:
            d = pygplates.GeometryOnSphere.distance(s[0], pt, 300.0 / R, geometry1_is_solid=True)
            if d is not None and (best is None or d < best[0]):
                best = (d, s)
        if best is None:
            return None, None, None
        hits = [best[1]]
    hits.sort(key=lambda s: -s[2])
    return hits[0][1], hits[0][2], hits[0][3]


def on_continent(lat, lon):
    pt = pygplates.PointOnSphere(lat, lon)
    return any(g.is_point_in_polygon(pt) for g in cont)


def ring_of(g, tol):
    pts = g.to_lat_lon_list()
    if g.get_orientation() == pygplates.PolygonOnSphere.Orientation.counter_clockwise:
        pts = pts[::-1]
    lats, lons = simplify_latlon([p[0] for p in pts], [p[1] for p in pts], tol, closed=True)
    lats, lons = dedupe(lats, lons)
    return encode_polyline(lats, lons) if len(lats) >= 3 else None


def circle_ring(lat, lon, radius_km, n=40):
    """Clockwise ring of points at radius_km around (lat, lon)."""
    c = pygplates.PointOnSphere(lat, lon)
    p0 = pygplates.FiniteRotation(pygplates.PointOnSphere(0.0, lon + 90.0), radius_km / R) * c
    pts = [(pygplates.FiniteRotation(c, -2 * math.pi * i / n) * p0).to_lat_lon() for i in range(n)]
    if pygplates.PolygonOnSphere(pts).get_orientation() == pygplates.PolygonOnSphere.Orientation.counter_clockwise:
        pts = pts[::-1]
    return encode_polyline([p[0] for p in pts], [p[1] for p in pts])


def rotation_ok(pid, t_old):
    """True if the plate has a rotation (relative to the anchor) at every time from t_old to 0."""
    ts = [t_old] + [float(x) for x in range(int(t_old) // 10 * 10, -1, -10)]
    return all(rm.get_rotation(t, pid, use_identity_for_missing_plate_ids=False) is not None for t in ts)


def clean_volc_name(n):
    n = (n or "").strip()
    n = re.sub(r"^\s*\d{3,4}\s*(METERS|M)\b\s*", "", n, flags=re.I)
    n = re.sub(r"\s+", " ", n).strip(" ,")
    if n.isupper():
        n = n.title()
    return n


# ---------- load volcanic polygons ----------
def load(path, src):
    out = []
    for f in pygplates.FeatureCollection(path):
        a = f.get_shapefile_attributes() or {}
        nm = a.get("NAME") or f.get_name() or ""
        if nm.strip() in ("", "?"):
            nm = a.get("DESCR") or "?"
        b, e = f.get_valid_time()
        for g in f.get_geometries():
            if isinstance(g, pygplates.PolygonOnSphere):
                out.append({"src": src, "name": nm, "descr": a.get("DESCR") or "", "age": clean_time(b), "g": g})
    return out


jo = load(johansson_path, "J18")
wh = load(whittaker_path, "W15")
print("Johansson polygons", len(jo), "Whittaker polygons", len(wh))

lips = json.load(open(os.path.join(data_dir, "lips.json"), encoding="utf-8"))["lips"]
SRC = {"J": jo, "W": wh}
used = set()
lip_parts = []          # [lipIdx, pid, age, ring]
lip_marks = []          # [lipIdx, pid, lat, lon, isMain]
warnings = []
MIN_PART_KM2 = 50.0
for li, L in enumerate(lips):
    found = []
    for src, rx in L.get("skip", []):
        for k, it in enumerate(SRC[src]):
            if re.search(rx, it["name"], flags=re.I):
                used.add((src, k))
    for src, rx, age in L.get("match", []):
        group = []
        for k, it in enumerate(SRC[src]):
            if (src, k) in used or not re.search(rx, it["name"], flags=re.I):
                continue
            used.add((src, k))
            c = it["g"].get_interior_centroid().to_lat_lon()
            lr = L.get("lonRange")
            if lr and not (lr[0] <= c[1] <= lr[1]):
                continue          # mislabelled polygon outside the province: consumed, not drawn
            group.append((it, age if age is not None else it["age"], it["g"].get_area() * R * R, c))
        if not group:
            warnings.append(f"{L['id']}: pattern {src}:{rx} matched nothing")
            continue
        biggest = max(g[2] for g in group)
        found += [g for g in group if g[2] >= MIN_PART_KM2 or g[2] == biggest]
    groups = {}             # pid -> [area, sum xyz]
    area = 0.0
    for it, age, a, c in found:
        pid, sbeg, sname = plate_at(*c)
        if pid is None:
            warnings.append(f"{L['id']}: no plate for part at {c}"); continue
        if not rotation_ok(pid, age):
            warnings.append(f"{L['id']}: plate {pid} ({sname}) has no rotation back to {age} Ma -> part dropped"); continue
        ring = ring_of(it["g"], 0.04)
        if not ring:
            continue
        area += a
        lip_parts.append([li, pid, round(age, 2), ring])
        v = pygplates.PointOnSphere(*c).to_xyz()
        gr = groups.setdefault(pid, [0.0, [0.0, 0.0, 0.0]])
        gr[0] += a
        for j in range(3):
            gr[1][j] += v[j] * a
    for (la, lo, rad) in L.get("circles", []):
        pid, sbeg, sname = plate_at(la, lo)
        if pid is None or not rotation_ok(pid, L["age"]):
            warnings.append(f"{L['id']}: circle {la},{lo} unusable (plate {pid})"); continue
        lip_parts.append([li, pid, L["age"], circle_ring(la, lo, rad)])
        a = math.pi * rad * rad
        v = pygplates.PointOnSphere(la, lo).to_xyz()
        gr = groups.setdefault(pid, [0.0, [0.0, 0.0, 0.0]])
        gr[0] += a
        for j in range(3):
            gr[1][j] += v[j] * a
    if groups:
        tot = sum(g[0] for g in groups.values())
        main = max(groups, key=lambda k: groups[k][0])
        for pid, (a, v) in groups.items():
            if a >= 0.15 * tot or pid == main:
                n = math.sqrt(sum(x * x for x in v))
                la, lo = pygplates.PointOnSphere(v[0] / n, v[1] / n, v[2] / n).to_lat_lon()
                lip_marks.append([li, pid, round(la, 2), round(lo, 2), 1 if pid == main else 0])
    else:
        warnings.append(f"{L['id']}: NO GEOMETRY")
    L["polyArea"] = round(area / 1e6, 3)
    print(f"{L['id']:12s} parts={sum(1 for p in lip_parts if p[0] == li):3d} marks={sum(1 for m in lip_marks if m[0] == li)} polygon area={area/1e6:6.3f} Mkm2")

# ---------- other dated volcanic features ----------
names, name_idx = [], {}
others = []   # [pid, age, nameIdx, kind(0 ocean,1 continent), ring]
for k, it in enumerate(jo):
    if ("J", k) in used:
        continue
    g = it["g"]
    c = g.get_interior_centroid().to_lat_lon()
    pid, sbeg, sname = plate_at(*c)
    if pid is None or not rotation_ok(pid, it["age"]):
        continue
    ring = ring_of(g, 0.04)
    if not ring:
        continue
    nm = clean_volc_name(it["name"])
    if nm not in name_idx:
        name_idx[nm] = len(names); names.append(nm)
    others.append([pid, round(it["age"], 2), name_idx[nm], 1 if on_continent(*c) else 0, ring])
print("other volcanic features", len(others))

# ---------- plumes and modelled hotspot tracks ----------
plumes = json.load(open(os.path.join(data_dir, "plumes.json"), encoding="utf-8"))["plumes"]
topo = [pygplates.FeatureCollection(f) for f in sorted(glob.glob(os.path.join(M, "Topologies", "*.gpml")))]
tm = pygplates.TopologicalModel(topo, rm)
OFF = 110.0 / R
seeds_by_time = {}
for pi, P in enumerate(plumes):
    if not P.get("start"):
        continue
    c = pygplates.PointOnSphere(P["lat"], P["lon"])
    eastp = pygplates.FiniteRotation(pygplates.PointOnSphere(90, 0), OFF / max(0.2, math.cos(math.radians(P["lat"])))) * c
    westp = pygplates.FiniteRotation(pygplates.PointOnSphere(90, 0), -OFF / max(0.2, math.cos(math.radians(P["lat"])))) * c
    start = int(math.floor(P["start"]))
    for t in range(start - start % 2, -1, -2):
        for sidx, pt in enumerate((c, eastp, westp)):
            seeds_by_time.setdefault(t, []).append((pi, sidx, pt))
seeds = []    # [plumeIdx, sideIdx, birth, death, encoded positions (lat,lon) at times birth, then 5-Myr marks..., 0]
t0 = time.time()
for t in sorted(seeds_by_time, reverse=True):
    lst = seeds_by_time[t]
    pts = [s[2] for s in lst]
    if t == 0:
        for (pi, sidx, pt) in lst:
            la, lo = pt.to_lat_lon()
            seeds.append([pi, sidx, 0, 0, encode_polyline([la], [lo])]);
        continue
    span = tm.reconstruct_geometry(pts, initial_time=float(t), oldest_time=float(t), youngest_time=0.0, time_increment=1.0)
    sample_times = [float(t)] + [float(x) for x in range(t - 1, -1, -1) if x % 5 == 0]
    if sample_times[-1] != 0.0:
        sample_times.append(0.0)
    per_time = {st: span.get_geometry_points(st, return_inactive_points=True) for st in sample_times}
    for j, (pi, sidx, pt) in enumerate(lst):
        lats, lons = [], []
        death = 0.0
        for st in sample_times:
            arr = per_time[st]
            p = arr[j] if arr is not None else None
            if p is None:
                death = st
                break
            la, lo = p.to_lat_lon()
            lats.append(la); lons.append(lo)
        # last active sample before deactivation is kept; death = time it disappears
        seeds.append([pi, sidx, t, death, encode_polyline(lats, lons)])
print(f"hotspot-track seeds {len(seeds)} in {time.time()-t0:.0f}s")

# ---------- plumes: plate under hotspot is not needed (mantle-fixed) ----------
plume_out = [{k: P.get(k) for k in ("id", "zh", "en", "lat", "lon", "start", "cls", "lip", "chain", "note")} for P in plumes]

# ---------- located events ----------
events = json.load(open(os.path.join(data_dir, "events.json"), encoding="utf-8"))["events"]
for ev in events:
    if ev.get("loc"):
        pid, sbeg, sname = plate_at(*ev["loc"])
        ev["pid"] = pid
        if pid is not None and not rotation_ok(pid, ev["age"]):
            warnings.append(f"event {ev['id']}: plate {pid} lacks rotation back to {ev['age']}")
        if sbeg is not None and sbeg + 1e-6 < ev["age"]:
            warnings.append(f"event {ev['id']}: plate {pid} ({sname}) appears {sbeg} Ma < event {ev['age']} Ma")

for w in warnings:
    print("WARN", w)
out = {"lips": [{k: L.get(k) for k in ("id", "zh", "en", "age", "range", "type", "area", "vol", "plume", "env", "note", "refs", "polyArea")} for L in lips],
       "lipParts": lip_parts, "lipMarks": lip_marks, "volcNames": names, "volc": others, "plumes": plume_out, "seeds": seeds, "events": events}
json.dump(out, open(out_path, "w", encoding="utf-8"), separators=(",", ":"), ensure_ascii=False)
print("bytes", os.path.getsize(out_path))
