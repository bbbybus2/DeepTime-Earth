// Validate src/rotation.js against pygplates test vectors: node scripts/test_rotation.js build/rotations.json build/rotation_tests.json
const fs = require("fs");
require("../src/rotation.js");
const { RotationModel, qrot, llToXYZ, xyzToLL } = globalThis.GeoRot;
const rot = JSON.parse(fs.readFileSync(process.argv[2]));
const tests = JSON.parse(fs.readFileSync(process.argv[3]));
const model = new RotationModel(rot.seq);
const probes = [[0, 0], [45, 90], [-30, -120]];
function angDist(a, b) { // degrees between two lat/lon points
  const va = llToXYZ(a[0], a[1]), vb = llToXYZ(b[0], b[1]);
  const d = Math.min(1, Math.max(-1, va[0] * vb[0] + va[1] * vb[1] + va[2] * vb[2]));
  return Math.acos(d) * 180 / Math.PI;
}
let ok = 0, bad = 0, missBoth = 0, missJs = 0, missPy = 0, worst = 0; const fails = [];
for (const [p, t, exp] of tests) {
  const q = model.get(p, t);
  if (exp === null && q === null) { missBoth++; continue; }
  if (exp === null) { missPy++; if (fails.length < 8) fails.push(["py-missing", p, t]); continue; }
  if (q === null) { missJs++; if (fails.length < 8) fails.push(["js-missing", p, t]); continue; }
  let maxd = 0;
  for (let i = 0; i < 3; i++) {
    const v = llToXYZ(probes[i][0], probes[i][1]); const o = [0, 0, 0];
    qrot(q, v[0], v[1], v[2], o);
    const ll = xyzToLL(o);
    maxd = Math.max(maxd, angDist(ll, [exp[2 * i], exp[2 * i + 1]]));
  }
  worst = Math.max(worst, maxd);
  if (maxd < 1e-3) ok++; else { bad++; if (fails.length < 20) fails.push(["mismatch", p, t, maxd.toFixed(4)]); }
}
console.log({ ok, bad, missBoth, missJs, missPy, worstDeg: worst });
console.log(fails);
