"""Export the PLATES4 rotation files of the plate model to compact JSON for the browser,
plus random test vectors computed with pygplates to validate the JavaScript rotation engine.

Output JSON: {"seq": [[moving, fixed, [t0,lat0,lon0,ang0, t1,...]], ...]} in file order.
Lines with moving plate 999 are comments in the PLATES4 format and are skipped.
"""
import sys, json, glob, os, random, math
import pygplates

model_dir, out_json, out_test = sys.argv[1], sys.argv[2], sys.argv[3]
rot_files = sorted(glob.glob(os.path.join(model_dir, "Rotations", "*.rot")))
seqs = []
for fn in rot_files:
    cur = None
    for line in open(fn, encoding="utf-8", errors="replace"):
        parts = line.split("!")[0].split()
        if len(parts) < 6:
            continue
        try:
            m = int(parts[0]); t = float(parts[1]); lat = float(parts[2]); lon = float(parts[3]); ang = float(parts[4]); f = int(parts[5])
        except ValueError:
            continue
        if m == 999:
            continue
        if cur is None or cur[0] != m or cur[1] != f:
            cur = [m, f, []]
            seqs.append(cur)
        cur[2].extend([round(t, 4), round(lat, 4), round(lon, 4), round(ang, 4)])

json.dump({"seq": seqs, "source": [os.path.basename(f) for f in rot_files]}, open(out_json, "w"), separators=(",", ":"))
print("sequences:", len(seqs), "poles:", sum(len(s[2]) // 4 for s in seqs), "bytes:", os.path.getsize(out_json))

# ---- test vectors ----
rm = pygplates.RotationModel(rot_files)
pids = sorted(set(s[0] for s in seqs))
random.seed(1)
tests = []
pole_times = sorted(set(s[2][i] for s in seqs for i in range(0, len(s[2]), 4)))
for k in range(6000):
    p = random.choice(pids)
    t = random.choice(pole_times) if k % 4 == 0 else round(random.uniform(0, 1800), 3)
    r = rm.get_rotation(t, p, anchor_plate_id=0, use_identity_for_missing_plate_ids=False)
    if r is None:
        tests.append([p, t, None])
        continue
    q = r.get_unit_quaternion() if hasattr(r, "get_unit_quaternion") else None
    lat, lon, ang = r.get_lat_lon_euler_pole_and_angle_degrees()
    # Rotate three probe points so the comparison does not depend on quaternion sign conventions.
    probes = []
    for (plat, plon) in [(0, 0), (45, 90), (-30, -120)]:
        pt = r * pygplates.PointOnSphere(plat, plon)
        a, b = pt.to_lat_lon()
        probes.extend([round(a, 6), round(b, 6)])
    tests.append([p, t, probes])
json.dump(tests, open(out_test, "w"), separators=(",", ":"))
print("tests:", len(tests), "missing:", sum(1 for x in tests if x[2] is None))
