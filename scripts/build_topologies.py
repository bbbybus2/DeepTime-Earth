"""Resolve the plate-boundary topologies of the plate model at regular time steps and export:

  * boundary segments by type (ridge R, continental rift C, subduction S with teeth side,
    transform T, other O) with the plate IDs that carry them between snapshots;
  * the plates at each step (cleaned name, plate ID, area, label point);
  * plate membership of a fixed global grid (velocity arrows are computed in the browser);
  * global statistics: boundary lengths, ridge crust production and subduction consumption.

Usage: build_topologies.py MODEL_DIR OUT_JSON
"""
import sys, glob, os, json, math, re, time
import numpy as np
import pygplates
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import simplify_latlon, encode_polyline, dedupe, fibonacci_sphere

model_dir, out_path = sys.argv[1], sys.argv[2]
rot_files = sorted(glob.glob(os.path.join(model_dir, "Rotations", "*.rot")))
rm = pygplates.RotationModel(rot_files)
topo = [pygplates.FeatureCollection(f) for f in sorted(glob.glob(os.path.join(model_dir, "Topologies", "*.gpml")))]

STEPS = [float(t) for t in (0, 50, 100, 200, 600, 1500)] if os.environ.get("QUICK") else ([float(t) for t in np.arange(0, 250, 2.5)] + [float(t) for t in range(250, 1801, 5)])
TOL = 0.08          # simplification tolerance, degrees
R_EARTH = 6371.0
TYPE = {"MidOceanRidge": "R", "ContinentalRift": "C", "SubductionZone": "S", "Transform": "T", "FractureZone": "T"}

GRID = fibonacci_sphere(1500)
GRID_PTS = [pygplates.PointOnSphere(la, lo) for la, lo in GRID]


CODES = {"PAC": "Pacific", "EUR": "Eurasia", "AFR": "Africa", "ANT": "Antarctica", "NAM": "North America",
         "SAM": "South America", "AUS": "Australia", "CAR": "Caribbean", "COC": "Cocos", "IZU": "Izu",
         "MAR": "Mariana", "TON": "Tonga", "IZA": "Izanagi", "FAR": "Farallon", "KUL": "Kula", "ARB": "Arabia",
         "PHO": "Phoenix", "IND": "India", "NAZ": "Nazca", "SCO": "Scotia", "PHI": "Philippine Sea"}


def clean_name(n):
    n = (n or "").strip()
    m = re.match(r"^([A-Za-z]{3})(_\d{3}_\d{3})?\b", n)
    if m and m.group(1).upper() in CODES and (m.group(2) or len(n) == 3):
        return CODES[m.group(1).upper()]
    if n.upper().startswith("JUAN_DE_FUCA"):
        return "Juan de Fuca"
    n = re.sub(r"^Eurasia_\d+_\d+$", "Eurasia", n)
    if n.isupper() and len(n) > 3:
        n = n.title()
    n = re.sub(r"\b[A-Za-z]{3}_\d{3}_\d{3}\b", "", n)        # PAC_000_000 style codes
    n = re.sub(r"\b\d{2,3}[-_]\d{2,3}(\.\d+)?\b", "", n)     # 200-196 / 187_184.1
    n = re.sub(r"\bGS\b|\bGs\b|\bAT\b|\(Kremeer et al 2003 AT\)|from PB03|\bPB03\b", "", n)
    n = re.sub(r"_\d+_\d+$", "", n)
    n = re.sub(r"\bPAO\b", "Paleo-Asian Ocean", n)
    n = re.sub(r"^Nam_\d+$", "North America", n)
    n = re.sub(r"^Pac\b", "Pacific", n)
    n = re.sub(r"\b[A-Z]{3,4}_\d+\b|_[A-Z]{3}$|\([A-Z]{3}\)", "", n)          # FAR_043, _AUS, (NAM)
    n = re.sub(r"_\d+(\.\d+)?_\d+(\.\d+)?$", "", n)                          # Eurasia_49_47.1
    n = re.sub(r"\b\d+(\.\d+)?-\d+(\.\d+)?\b", "", n)                       # 79.1-77.2
    n = re.sub(r"^\d+$", "", n)
    n = re.sub(r"\s+based on .*$", "", n)
    n = n.replace("Gondwanna", "Gondwana").replace("Kazakstania", "Kazakhstania").replace("Diniride", "Dinaride")
    n = re.sub(r"\?+", "", n)
    words = n.split()
    if len(words) > 1 and words[-1] in CODES:              # "Eurasia EUR"
        words = words[:-1]
    n = " ".join(words).strip(" _-")
    n = re.sub(r"\s+(Plate|plate)(?=\s+\d|\s+North|$)", "", n)                 # "Izanagi Plate" -> "Izanagi"
    if n and n[0].islower():
        n = n[0].upper() + n[1:]
    return n


def velocity_at(points, pid, t):
    """Absolute plate velocity (cm/yr, xyz) of plate pid at time t for a list of points."""
    t_old = min(t + 1.0, 1800.0)
    stage = rm.get_rotation(t_old - 1.0, pid, t_old)
    vs = pygplates.calculate_velocities(points, stage, 1.0, pygplates.VelocityUnits.cms_per_yr)
    return np.array([v.to_xyz() for v in vs])


def over_sub(ss, polarity):
    tops = ss.get_sharing_resolved_topologies()
    flags = ss.get_sharing_resolved_topology_geometry_reversal_flags()
    if len(tops) != 2:
        return None, None
    over = sub = None
    for top, rev in zip(tops, flags):
        cw = top.get_resolved_boundary().get_orientation() == pygplates.PolygonOnSphere.Orientation.clockwise
        if cw:
            is_over = (polarity == "Left" and rev) or (polarity == "Right" and not rev)
        else:
            is_over = (polarity == "Left" and not rev) or (polarity == "Right" and rev)
        if is_over:
            over = top
        else:
            sub = top
    return over, sub


def left_normal_check(geom, over):
    """True if a point just to the left of the line's middle lies inside the overriding plate."""
    pts = geom.get_points()
    i = len(pts) // 2
    a = np.array(pts[max(0, i - 1)].to_xyz()); b = np.array(pts[min(len(pts) - 1, i)].to_xyz())
    if np.allclose(a, b):
        return None
    m = (a + b); m /= np.linalg.norm(m)
    tng = b - a; tng /= np.linalg.norm(tng)
    nl = np.cross(m, tng)                     # left-pointing normal on the sphere
    p = m + nl * 0.004; p /= np.linalg.norm(p)  # ~25 km
    return over.get_resolved_boundary().is_point_in_polygon(pygplates.PointOnSphere(*p))


out = {"steps": STEPS, "segs": [], "plates": [], "grid": [[round(a, 2), round(b, 2)] for a, b in GRID],
       "gridPlate": [], "stats": [], "tol": TOL}
side_ok = side_bad = 0
t_start = time.time()
for t in STEPS:
    snap = pygplates.TopologicalSnapshot(topo, rm, t)
    tops = snap.get_resolved_topologies()
    segs = []
    lengths = {"R": 0.0, "C": 0.0, "S": 0.0, "T": 0.0, "O": 0.0}
    prod = 0.0   # crust production, km^2/yr
    cons = 0.0   # subduction consumption, km^2/yr
    for sec in snap.get_resolved_topological_sections():
        feat = sec.get_topological_section_feature()
        ftype = TYPE.get(feat.get_feature_type().get_name(), "O")
        polarity = feat.get_enumeration(pygplates.PropertyName.gpml_subduction_polarity, None) if ftype == "S" else None
        for ss in sec.get_shared_sub_segments():
            g = ss.get_resolved_geometry()
            if g is None or len(g.get_points()) < 2:
                continue
            seg_len = g.get_arc_length() * R_EARTH
            lengths[ftype] += seg_len
            sharing = ss.get_sharing_resolved_topologies()
            pids = [s.get_feature().get_reconstruction_plate_id() for s in sharing]
            latlon = g.to_lat_lon_list()
            lats = [p[0] for p in latlon]; lons = [p[1] for p in latlon]
            move = pids[:2] if pids else [feat.get_reconstruction_plate_id()]
            if ftype == "S":
                over, sub = over_sub(ss, polarity) if polarity in ("Left", "Right") else (None, None)
                teeth_left = polarity == "Left"
                if over is not None:
                    chk = left_normal_check(g, over)
                    if chk is not None:
                        if chk == teeth_left:
                            side_ok += 1
                        else:
                            side_bad += 1
                            teeth_left = chk
                    move = [over.get_feature().get_reconstruction_plate_id()]
                    # convergence: subducting minus overriding velocity projected on the left normal
                    if sub is not None and seg_len > 1:
                        tess = g.to_tessellated(math.radians(1.0)).get_points()
                        P = np.array([p.to_xyz() for p in tess])
                        mids = (P[:-1] + P[1:]); mids /= np.linalg.norm(mids, axis=1)[:, None]
                        tng = P[1:] - P[:-1]; seglen = np.linalg.norm(tng, axis=1); tng /= np.maximum(seglen, 1e-12)[:, None]
                        nl = np.cross(mids, tng)
                        mpts = [pygplates.PointOnSphere(*m) for m in mids]
                        dv = velocity_at(mpts, sub.get_feature().get_reconstruction_plate_id(), t) - velocity_at(mpts, over.get_feature().get_reconstruction_plate_id(), t)
                        sign = 1.0 if teeth_left else -1.0
                        rate = np.clip(np.sum(dv * nl, axis=1) * sign, 0, None)        # cm/yr
                        cons += float(np.sum(rate * 1e-5 * seglen * R_EARTH))         # km/yr * km
                if not teeth_left:
                    lats, lons = lats[::-1], lons[::-1]
            elif ftype in ("R", "C") and len(sharing) == 2 and seg_len > 1:
                tess = g.to_tessellated(math.radians(1.0)).get_points()
                P = np.array([p.to_xyz() for p in tess])
                mids = (P[:-1] + P[1:]); mids /= np.linalg.norm(mids, axis=1)[:, None]
                tng = P[1:] - P[:-1]; seglen = np.linalg.norm(tng, axis=1); tng /= np.maximum(seglen, 1e-12)[:, None]
                nl = np.cross(mids, tng)
                mpts = [pygplates.PointOnSphere(*m) for m in mids]
                dv = velocity_at(mpts, pids[0], t) - velocity_at(mpts, pids[1], t)
                rate = np.abs(np.sum(dv * nl, axis=1))
                prod += float(np.sum(rate * 1e-5 * seglen * R_EARTH))
            lats, lons = simplify_latlon(lats, lons, TOL)
            lats, lons = dedupe(lats, lons)
            if len(lats) < 2:
                continue
            segs.append([ftype, move, encode_polyline(lats, lons)])
    # plates, grid membership and label points
    part = pygplates.PlatePartitioner(tops, rm)
    plate_index = {}
    plates = []
    member = []
    for gp in GRID_PTS:
        rt = part.partition_point(gp)
        if rt is None:
            member.append(-1); continue
        key = rt.get_feature().get_feature_id().get_string()
        if key not in plate_index:
            f = rt.get_feature()
            plate_index[key] = len(plates)
            plates.append({"rt": rt, "pid": f.get_reconstruction_plate_id(), "name": clean_name(f.get_name()),
                           "area": rt.get_resolved_boundary().get_area() * R_EARTH ** 2 / 1e6, "pts": []})
        plates[plate_index[key]]["pts"].append(gp)
        member.append(plate_index[key])
    plist = []
    for p in plates:
        best = None
        if p["area"] > 2.0 and p["pts"]:
            ring = pygplates.PolylineOnSphere(p["rt"].get_resolved_boundary())
            for gp in p["pts"]:
                d = pygplates.GeometryOnSphere.distance(ring, gp)
                if best is None or d > best[0]:
                    best = (d, gp)
        lab = [round(x, 2) for x in best[1].to_lat_lon()] if best else None
        plist.append([p["pid"], p["name"], round(p["area"], 2), lab])
    out["segs"].append(segs)
    out["plates"].append(plist)
    # grid membership as a compact string: one char per point, base-64 alphabet, '~' = none
    alpha = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+/"
    if len(plist) > 64:
        raise SystemExit(f"too many plates at {t}: {len(plist)}")
    out["gridPlate"].append("".join("~" if m < 0 else alpha[m] for m in member))
    out["stats"].append([t, round(lengths["R"]), round(lengths["S"]), round(lengths["T"]), round(lengths["C"]), round(prod, 3), round(cons, 3)])
    if int(t) % 100 == 0 and t == int(t):
        print(f"t={t:6.1f} segs={len(segs)} plates={len(plist)} ridge={lengths['R']:.0f}km sz={lengths['S']:.0f}km prod={prod:.2f} cons={cons:.2f} km2/yr  [{time.time()-t_start:.0f}s]", flush=True)

out["statsCols"] = ["t", "ridgeKm", "subductionKm", "transformKm", "riftKm", "productionKm2yr", "consumptionKm2yr"]
print("teeth side check: ok", side_ok, "flipped", side_bad)
json.dump(out, open(out_path, "w"), separators=(",", ":"), ensure_ascii=False)
print("bytes:", os.path.getsize(out_path))
