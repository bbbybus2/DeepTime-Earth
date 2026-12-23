"""LLSVP outline at 2800 km depth from a vote map of six global shear-wave tomography models.

Each model votes for the slowest PCT % of the core-mantle-boundary-region area (area-weighted) at 2800 km.
Cells with >= MIN_VOTES votes form the LLSVP outline (same idea as the vote maps of Lekic et al. 2012).
Outlines are derived twice (longitude seam at 180 and at 0) so that no polygon is cut by a seam.

Usage: build_llsvp.py TOMO_DIR OUT_JSON [PCT] [MIN_VOTES]
"""
import sys, os, glob, json, math, zlib, base64
import numpy as np
import netCDF4
from scipy.interpolate import RegularGridInterpolator
from shapely.geometry import box, Polygon, MultiPolygon
from shapely.ops import unary_union
from shapely.geometry.polygon import orient
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import encode_polyline, dedupe

tomo_dir, out_path = sys.argv[1], sys.argv[2]
PCT = float(sys.argv[3]) if len(sys.argv) > 3 else 25.0
MIN_VOTES = int(sys.argv[4]) if len(sys.argv) > 4 else 4
DEPTH = 2800.0
LAT = np.arange(-89.5, 90, 1.0)
LON = np.arange(-179.5, 180, 1.0)
W = np.cos(np.radians(LAT))[:, None] * np.ones((1, LON.size))

def slice_model(path):
    with netCDF4.Dataset(path) as ds:
        dep = np.array(ds.variables["depth"][:]); la = np.array(ds.variables["latitude"][:]); lo = np.array(ds.variables["longitude"][:])
        k = int(np.argmin(np.abs(dep - DEPTH)))
        v = np.array(ds.variables["v"][k, :, :], dtype=np.float64)
        used = float(dep[k])
    if la[0] > la[-1]:
        la = la[::-1]; v = v[::-1, :]
    lo = np.where(lo > 180, lo - 360, lo)
    order = np.argsort(lo); lo = lo[order]; v = v[:, order]
    if np.isclose(lo[0], -180) and np.isclose(lo[-1], 180):
        lo = lo[:-1]; v = v[:, :-1]
    # periodic padding in longitude
    lo_p = np.concatenate([lo[-2:] - 360, lo, lo[:2] + 360]); v_p = np.concatenate([v[:, -2:], v, v[:, :2]], axis=1)
    # pad poles by edge values
    if la[0] > -90:
        la = np.concatenate([[-90.0], la]); v_p = np.concatenate([v_p[:1], v_p], axis=0)
    if la[-1] < 90:
        la = np.concatenate([la, [90.0]]); v_p = np.concatenate([v_p, v_p[-1:]], axis=0)
    f = RegularGridInterpolator((la, lo_p), v_p, bounds_error=False, fill_value=None)
    G = np.stack(np.meshgrid(LAT, LON, indexing="ij"), axis=-1)
    return f(G), used

votes = np.zeros((LAT.size, LON.size), dtype=int)
models = []
for path in sorted(glob.glob(os.path.join(tomo_dir, "*_dvs.nc"))):
    g, used = slice_model(path)
    order = np.argsort(g, axis=None)
    cw = np.cumsum(W.ravel()[order]); cw /= cw[-1]
    thr = g.ravel()[order][np.searchsorted(cw, PCT / 100.0)]
    slow = g <= thr
    votes += slow
    name = os.path.basename(path).replace("_dvs.nc", "")
    models.append({"name": name, "depth": used, "threshold": round(float(thr), 3)})
    print(f"{name:12s} depth {used:6.0f} km  slowest {PCT:.0f}% threshold dVs <= {thr:+.2f} %")

mask = votes >= MIN_VOTES
print("majority area fraction", float((W * mask).sum() / W.sum()))

def outlines(lon_shift):
    """Union of cells in a longitude window starting at lon_shift-180; returns polygons not touching the seam."""
    lons = ((LON - lon_shift + 180) % 360) - 180 + lon_shift
    cells = [box(lons[j] - 0.5, LAT[i] - 0.5, lons[j] + 0.5, LAT[i] + 0.5) for i in range(LAT.size) for j in range(LON.size) if mask[i, j]]
    u = unary_union(cells)
    u = u.buffer(0.9, join_style=1).buffer(-0.9, join_style=1)      # round off the 1-degree staircase
    polys = list(u.geoms) if isinstance(u, MultiPolygon) else [u]
    seam_w, seam_e = lon_shift - 180, lon_shift + 180
    keep, touch = [], []
    for p in polys:
        minx, miny, maxx, maxy = p.bounds
        (touch if (minx <= seam_w + 0.6 or maxx >= seam_e - 0.6) else keep).append(p)
    return keep, touch

keep0, touch0 = outlines(0.0)
keep180, _ = outlines(180.0)
final = list(keep0)
for p in keep180:            # polygons that crossed the 180 seam in the first pass
    if any(p.intersects(q) or p.distance(q) < 1 for q in [Polygon([(x + 360 if x < 0 else x, y) for x, y in t.exterior.coords]) for t in touch0]):
        final.append(p)
out_polys = []
for p in final:
    area_frac = p.area
    if p.area < 100:         # drop specks (< 100 square degrees)
        continue
    p = orient(p.simplify(0.25), sign=-1.0)     # clockwise exterior
    rings = []
    for ring in [p.exterior] + list(p.interiors):
        xy = list(ring.coords)[:-1]
        lats = [c[1] for c in xy]; lons = [c[0] for c in xy]
        lats, lons = dedupe(lats, lons)
        rings.append(encode_polyline(lats, lons))
    c = p.representative_point()
    out_polys.append({"rings": rings, "centroid": [round(c.y, 2), round(((c.x + 180) % 360) - 180, 2)], "areaDeg2": round(p.area)})
    print("polygon area", round(p.area), "sq deg, centre", round(c.y, 1), round(((c.x + 180) % 360) - 180, 1))
json.dump({"depthKm": DEPTH, "pct": PCT, "minVotes": MIN_VOTES, "models": models, "polys": out_polys,
           "votes": base64.b64encode((lambda c: c.compress(votes.astype(np.uint8).tobytes()) + c.flush())(zlib.compressobj(9, zlib.DEFLATED, -15))).decode("ascii"),
           "votesGrid": {"nx": 360, "ny": 180, "lat0": -89.5, "lon0": -179.5, "step": 1.0}}, open(out_path, "w"), separators=(",", ":"))
print("bytes", os.path.getsize(out_path))
