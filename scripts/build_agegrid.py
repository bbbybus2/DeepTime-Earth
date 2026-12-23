"""Pack the model's seafloor-age grids (0.1 deg, mantle reference frame) into a compact
1-degree byte raster per time frame: byte = round(age / 2 Myr), 255 = no ocean crust (continent / no data).
Each frame is deflate-compressed (raw) and base64-encoded.

Usage: build_agegrid.py AGEGRID_DIR OUT_JSON
"""
import sys, os, json, zlib, base64
import numpy as np
import netCDF4

src, out_path = sys.argv[1], sys.argv[2]
TIMES = list(range(0, 251, 5)) + list(range(260, 1801, 10))
frames = []
raw_total = comp_total = 0
for t in TIMES:
    path = os.path.join(src, f"SEAFLOOR_AGE_grid_{t}.00Ma.nc")
    with netCDF4.Dataset(path) as ds:
        z = np.array(ds.variables["z"][:].filled(np.nan) if np.ma.isMaskedArray(ds.variables["z"][:]) else ds.variables["z"][:], dtype=np.float32)
        lat = np.array(ds.variables["lat"][:]); lon = np.array(ds.variables["lon"][:])
    assert abs(lat[0] + 90) < 1e-6 and abs(lon[0] + 180) < 1e-6 and z.shape == (1801, 3601)
    z = z[:1800, :3600].reshape(180, 10, 360, 10)
    valid = np.isfinite(z)
    cnt = valid.sum(axis=(1, 3))
    s = np.where(valid, z, 0).sum(axis=(1, 3))
    mean = np.where(cnt >= 50, s / np.maximum(cnt, 1), np.nan)
    b = np.where(np.isfinite(mean), np.clip(np.round(mean / 2.0), 0, 254), 255).astype(np.uint8)
    rawb = b.tobytes()                       # row 0 = southernmost (lat -89.5), col 0 = lon -179.5
    c = zlib.compressobj(9, zlib.DEFLATED, -15)
    comp = c.compress(rawb) + c.flush()
    raw_total += len(rawb); comp_total += len(comp)
    frames.append(base64.b64encode(comp).decode("ascii"))
    if t % 250 == 0:
        print(t, "ocean cells", int((b < 255).sum()), "max age", float(np.nanmax(mean)), "comp", len(comp), flush=True)
json.dump({"times": TIMES, "nx": 360, "ny": 180, "lat0": -89.5, "lon0": -179.5, "step": 1.0, "unitMyr": 2.0,
           "nodata": 255, "frames": frames}, open(out_path, "w"), separators=(",", ":"))
print("frames", len(frames), "raw", raw_total, "compressed", comp_total, "json bytes", os.path.getsize(out_path))
