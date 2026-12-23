"""Shared helpers for the build scripts: geometry simplification and compact polyline encoding."""
import math
import numpy as np
from shapely.geometry import LineString


def unwrap_lons(lats, lons):
    """Make a lon sequence continuous (no jumps > 180 deg) so that planar simplification works."""
    out = [lons[0]]
    for lo in lons[1:]:
        prev = out[-1]
        d = lo - prev
        while d > 180:
            lo -= 360; d -= 360
        while d < -180:
            lo += 360; d += 360
        out.append(lo)
    return list(lats), out


def simplify_latlon(lats, lons, tol_deg, closed=False):
    """Douglas-Peucker in (lon*cos(lat_mean), lat) space. Returns lists (lats, lons)."""
    lats, lons = unwrap_lons(lats, lons)
    n = len(lats)
    if n <= 2 or tol_deg <= 0:
        return lats, lons
    k = math.cos(math.radians(max(-80.0, min(80.0, sum(lats) / n))))
    k = max(k, 0.2)
    coords = [(lo * k, la) for la, lo in zip(lats, lons)]
    if closed and coords[0] != coords[-1]:
        coords.append(coords[0])
    ls = LineString(coords).simplify(tol_deg, preserve_topology=False)
    xy = list(ls.coords)
    if closed and len(xy) > 1 and xy[0] == xy[-1]:
        xy = xy[:-1]
    if len(xy) < (3 if closed else 2):
        return lats, lons
    return [p[1] for p in xy], [p[0] / k for p in xy]


def encode_polyline(lats, lons, precision=100):
    """Google polyline algorithm (lat, lon order) with the given precision (100 -> 0.01 deg)."""
    out = []
    plat = plon = 0
    for la, lo in zip(lats, lons):
        ila = int(round(la * precision)); ilo = int(round(lo * precision))
        for v in (ila - plat, ilo - plon):
            v = ~(v << 1) if v < 0 else (v << 1)
            while v >= 0x20:
                out.append(chr((0x20 | (v & 0x1f)) + 63))
                v >>= 5
            out.append(chr(v + 63))
        plat, plon = ila, ilo
    return "".join(out)


def dedupe(lats, lons, precision=100):
    """Drop consecutive duplicates after quantisation."""
    ol, oo = [], []
    last = None
    for la, lo in zip(lats, lons):
        key = (round(la * precision), round(lo * precision))
        if key != last:
            ol.append(la); oo.append(lo); last = key
    return ol, oo


def fibonacci_sphere(n):
    """n roughly equally spaced points (lat, lon) in degrees."""
    pts = []
    ga = math.pi * (3 - math.sqrt(5))
    for i in range(n):
        z = 1 - 2 * (i + 0.5) / n
        r = math.sqrt(1 - z * z)
        th = ga * i
        pts.append((math.degrees(math.asin(z)), math.degrees(math.atan2(r * math.sin(th), r * math.cos(th)))))
    return pts


def clean_time(v, distant_past=4600.0):
    """Map pygplates valid-time values (inf/-inf) to plain numbers."""
    if v is None:
        return None
    if math.isinf(v):
        return distant_past if v > 0 else 0.0
    return float(v)
