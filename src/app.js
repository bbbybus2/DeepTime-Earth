// Deep-time Earth atlas: plate reconstruction viewer.
// Every geometry is stored at its present-day position with a plate ID and is rotated to the selected
// time with the plate model's rotation tree (src/rotation.js), so anything that has already formed
// (LIPs, seamounts, located events) travels with its plate.
(() => {
"use strict";
const D2R = Math.PI / 180, R2D = 180 / Math.PI;
const G = window.GeoRot;
const $ = (s, r = document) => r.querySelector(s);
const REDUCE = matchMedia("(prefers-reduced-motion: reduce)").matches;

// ------------------------------------------------------------------ data
function readJSON(id) { const el = document.getElementById(id); const v = JSON.parse(el.textContent); el.textContent = ""; return v; }
const ROT = readJSON("d-rot"), TOPO = readJSON("d-topo"), STAT = readJSON("d-static"), VOLC = readJSON("d-volc");
const LLSVP = readJSON("d-llsvp"), TS = readJSON("d-ts"), AGE = readJSON("d-age");
const RM = new G.RotationModel(ROT.seq);

function decodePolyline(str) {          // -> [lat0, lon0, lat1, lon1, ...] in degrees
  const out = []; let i = 0, lat = 0, lon = 0;
  while (i < str.length) {
    let b, sh = 0, r = 0;
    do { b = str.charCodeAt(i++) - 63; r |= (b & 31) << sh; sh += 5; } while (b >= 32);
    lat += (r & 1) ? ~(r >> 1) : (r >> 1);
    sh = 0; r = 0;
    do { b = str.charCodeAt(i++) - 63; r |= (b & 31) << sh; sh += 5; } while (b >= 32);
    lon += (r & 1) ? ~(r >> 1) : (r >> 1);
    out.push(lat / 100, lon / 100);
  }
  return out;
}
function llArrToXYZ(ll) {
  const n = ll.length / 2, a = new Float64Array(n * 3);
  for (let k = 0; k < n; k++) {
    const la = ll[2 * k] * D2R, lo = ll[2 * k + 1] * D2R, c = Math.cos(la);
    a[3 * k] = c * Math.cos(lo); a[3 * k + 1] = c * Math.sin(lo); a[3 * k + 2] = Math.sin(la);
  }
  return a;
}
// Insert points so that no edge is longer than maxDeg (rendering uses no adaptive resampling).
function densify(a, closed, maxDeg = 1.5) {
  const n = a.length / 3, lim = Math.cos(maxDeg * D2R), out = [];
  for (let k = 0; k < n; k++) {
    const x = a[3 * k], y = a[3 * k + 1], z = a[3 * k + 2];
    out.push(x, y, z);
    if (k === n - 1 && !closed) break;
    const j = (k + 1) % n, x2 = a[3 * j], y2 = a[3 * j + 1], z2 = a[3 * j + 2];
    const c = x * x2 + y * y2 + z * z2;
    if (c >= lim) continue;
    const ang = Math.acos(clamp1(c)), m = Math.ceil(ang / (maxDeg * D2R)), s = Math.sin(ang);
    if (s < 1e-9) continue;
    for (let i = 1; i < m; i++) {
      const f = i / m, w1 = Math.sin((1 - f) * ang) / s, w2 = Math.sin(f * ang) / s;
      out.push(x * w1 + x2 * w2, y * w1 + y2 * w2, z * w1 + z2 * w2);
    }
  }
  return out.length === a.length ? a : new Float64Array(out);
}
// Exterior rings must wind clockwise for d3 (otherwise they cover the rest of the sphere).
function ringXYZ(str, wantHole) {
  const ll = decodePolyline(str);
  if (ll.length < 6) return null;
  const ring = [];
  for (let k = 0; k < ll.length; k += 2) ring.push([ll[k + 1], ll[k]]);
  ring.push(ring[0]);
  const big = d3.geoArea({ type: "Polygon", coordinates: [ring] }) > 2 * Math.PI;
  if (big !== !!wantHole) {
    const rev = [];
    for (let k = ll.length - 2; k >= 0; k -= 2) rev.push(ll[k], ll[k + 1]);
    return densify(llArrToXYZ(rev), true);
  }
  return densify(llArrToXYZ(ll), true);
}
const xyzOf = (lat, lon) => G.llToXYZ(lat, lon);
const clamp1 = (v) => (v > 1 ? 1 : v < -1 ? -1 : v);
const toLonLat = (v) => [Math.atan2(v[1], v[0]) * R2D, Math.asin(clamp1(v[2])) * R2D];
const rot = (q, v) => G.qrot(q, v[0], v[1], v[2], [0, 0, 0]);
const norm = (v) => { const n = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / n, v[1] / n, v[2] / n]; };
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const gcDistKm = (a, b) => Math.acos(clamp1(dot(a, b))) * 6371;

// continents & coastlines: [pid, begin, end, nameIdx, ring...]
function prepPolys(src) {
  const out = [];
  for (const f of src.f) {
    const rings = f.slice(4).map((s) => ringXYZ(s, false)).filter(Boolean);
    if (rings.length) out.push({ pid: f[0], b: f[1], e: f[2], name: src.names[f[3]], rings });
  }
  return out;
}
const CONT = prepPolys(STAT.continents), COAST = prepPolys(STAT.coasts);

// volcanic layers
const LIPS = VOLC.lips.map((L, i) => Object.assign({ i, parts: [], marks: [] }, L));
for (const [li, pid, age, ring] of VOLC.lipParts) { const r = ringXYZ(ring, false); if (r) LIPS[li].parts.push({ pid, age, rings: [r] }); }
for (const [li, pid, lat, lon, main] of VOLC.lipMarks) LIPS[li].marks.push({ pid, v: xyzOf(lat, lon), main: !!main, lat, lon });
for (const L of LIPS) {
  L.main = L.marks.find((m) => m.main) || L.marks[0];
  const span = Math.max(0, L.age - (L.range ? L.range[1] : L.age));
  L.activeEnd = L.age - Math.min(Math.max(span, 1), 12);       // "erupting" window shown as active
}
const VOLCF = VOLC.volc.map(([pid, age, ni, kind, ring]) => ({ pid, age, name: VOLC.volcNames[ni], ocean: kind === 0, rings: [ringXYZ(ring, false)] })).filter((f) => f.rings[0]);
const PLUMES = VOLC.plumes.map((p, i) => Object.assign({ i, v: xyzOf(p.lat, p.lon) }, p));
const PLUME_BY_ID = Object.fromEntries(PLUMES.map((p) => [p.id, p]));
const LIP_BY_ID = Object.fromEntries(LIPS.map((l) => [l.id, l]));
// modelled hotspot-track seamounts: positions in the mantle frame at birth, every 5-Myr mark, then 0
const SEEDS = VOLC.seeds.map(([pi, side, birth, death, enc]) => {
  const ll = decodePolyline(enc), times = [birth];
  for (let x = birth - 1; x >= 0; x--) if (x % 5 === 0) times.push(x);
  if (times[times.length - 1] !== 0) times.push(0);
  return { pi, side, birth, death, times: times.slice(0, ll.length / 2), pos: llArrToXYZ(ll) };
});
const EVENTS = VOLC.events.map((e, i) => Object.assign({ i, v: e.loc ? xyzOf(e.loc[0], e.loc[1]) : null }, e)).sort((a, b) => b.age - a.age);
const EVENT_BY_ID = Object.fromEntries(EVENTS.map((e) => [e.id, e]));
const BLOCKS = STAT.labels.blocks.map((b) => Object.assign({ v: xyzOf(b.lat, b.lon) }, b));
const BLOCK_BY_ID = Object.fromEntries(BLOCKS.map((b) => [b.id, b]));
const SUPERS = STAT.labels.super;
const LLSVP_POLYS = LLSVP.polys.map((p) => ({ rings: p.rings.map((r, k) => ringXYZ(r, k > 0)).filter(Boolean), c: p.centroid }));
const GRID = TOPO.grid.map(([la, lo]) => xyzOf(la, lo));
const STEPS = TOPO.steps;
const UNITS = TS.filter((u) => u.b > 0);

// ------------------------------------------------------------------ names
const PLATE_ZH = {
  "Pacific": "太平洋板块", "Farallon": "法拉隆板块", "Izanagi": "伊泽奈岐板块", "Phoenix": "菲尼克斯板块", "Kula": "库拉板块",
  "Africa": "非洲板块", "Africa Plate": "非洲板块", "Eurasia": "欧亚板块", "North America": "北美板块", "South America": "南美板块",
  "Antarctica": "南极洲板块", "Australia": "澳大利亚板块", "Australian": "澳大利亚板块", "India": "印度板块", "Indian": "印度板块",
  "Arabia": "阿拉伯板块", "Nazca": "纳斯卡板块", "Cocos": "科科斯板块", "Caribbean": "加勒比板块", "Philippine Sea": "菲律宾海板块",
  "Somalia Plate": "索马里板块", "Capricorn Plate": "摩羯板块", "Juan de Fuca": "胡安·德富卡板块", "Scotia": "斯科舍板块",
  "Pangea": "盘古超大陆板块", "Gondwana": "冈瓦纳板块", "East Gondwana": "东冈瓦纳板块", "West Gondwana": "西冈瓦纳板块",
  "Laurussia": "劳俄板块", "Laurasia": "劳亚板块", "Rodinia": "罗迪尼亚板块", "Mirovoi Ocean": "米洛维亚洋板块", "Mirovoi": "米洛维亚洋板块",
  "Paleotethys": "古特提斯洋板块", "Paleotethys Ocean": "古特提斯洋板块", "Neotethys": "新特提斯洋板块", "Neo Tethys": "新特提斯洋板块",
  "Neotethys Ocean": "新特提斯洋板块", "NeoTethys": "新特提斯洋板块", "Meso Tethys": "中特提斯洋板块", "Cimmerian-Neotethys": "基梅里–新特提斯板块",
  "Mongol-Okhotsk Ocean": "蒙古–鄂霍次克洋板块", "Mongol-Okhotsk 1": "蒙古–鄂霍次克洋板块", "Mongol-Okhotsk 2": "蒙古–鄂霍次克洋板块",
  "Paleo-Asian Ocean 1": "古亚洲洋板块", "Paleo-Asian Ocean 2": "古亚洲洋板块", "Iapetus": "伊阿佩托斯洋板块", "Iapetus Ocean": "伊阿佩托斯洋板块",
  "Siberia": "西伯利亚板块", "Baltica": "波罗的板块", "Laurentia": "劳伦板块", "North China": "华北板块", "South China": "华南板块",
  "Tarim": "塔里木板块", "Amuria": "阿穆尔板块", "Congo": "刚果板块", "Kalahari": "卡拉哈里板块", "Amazonia": "亚马孙板块",
  "Sao Francisco": "圣弗朗西斯科板块", "Azania": "阿扎尼亚板块", "Sahara Metacraton": "撒哈拉变质克拉通", "India-South China": "印度–华南板块",
  "Greenland": "格陵兰板块", "Iberia": "伊比利亚板块", "Sundaland": "巽他板块", "Indochina": "印支板块", "Avalonia": "阿瓦隆尼亚板块",
  "Kazakhstania": "哈萨克斯坦板块", "Alexander": "亚历山大板块", "NE Siberia": "东北西伯利亚板块", "West Antarctica": "西南极板块",
  "East Antarctica": "东南极板块", "Australia-Antarctica": "澳大利亚–南极板块", "Ocean": "大洋板块", "Kara": "喀拉板块", "Manihiki": "马尼希基板块",
  "Hikurangi": "希库朗伊板块", "Aluk": "阿卢克板块", "Catequil": "卡特基尔板块", "Chazca": "查斯卡板块", "Adria": "亚得里亚板块",
  "Caroline": "加罗林板块", "Vardar": "瓦尔达尔洋板块", "North Philippine Basin": "北菲律宾海盆", "South Philippine Basin": "南菲律宾海盆",
  "Timan": "蒂曼板块", "Qaidam": "柴达木板块", "Lhasa back-arc": "拉萨弧后盆地", "Laurentia-Amazonia": "劳伦–亚马孙板块",
  "South Anuyi Ocean": "南阿纽伊洋板块", "Proto Molucca": "原马鲁古板块", "Western Neo Tethys": "西新特提斯洋板块", "Patagonia": "巴塔哥尼亚板块",
  // sub-plates and Proterozoic-Paleozoic blocks named in the model's topologies
  "NW Africa": "西北非洲板块", "NE Africa": "东北非洲板块", "South Africa": "南部非洲板块", "East Africa": "东非板块",
  "Somalia": "索马里板块", "Capricorn": "摩羯板块", "SAM": "南美板块", "SCB": "华南板块", "WAC": "西非克拉通",
  "Congo-SM": "刚果–撒哈拉板块", "Congo-SF": "刚果–圣弗朗西斯科板块", "Congo-Azania": "刚果–阿扎尼亚板块",
  "Australia-India": "澳大利亚–印度板块", "India-Australia": "印度–澳大利亚板块", "Australian-Antarctica": "澳大利亚–南极板块",
  "Lut": "卢特板块", "Lut accretion": "卢特增生板块", "Lut-Kunlun": "卢特–昆仑板块", "QQ-Lut": "柴达木祁连–卢特板块",
  "Qaidam-Qilian": "柴达木–祁连板块", "Qilian accretion": "祁连增生板块", "Tarim accretion": "塔里木增生板块",
  "Central Tianshan": "中天山板块", "Chu Yili": "楚–伊犁板块", "Erguna": "额尔古纳板块", "Angara": "安加拉板块", "Oman": "阿曼板块",
  "ANS": "阿拉伯–努比亚地盾", "Afif-Abas": "阿菲夫–阿巴斯板块", "Pampia": "潘皮亚板块", "Cuyania": "库亚尼亚板块",
  "Tasmania": "塔斯马尼亚板块", "Tasmania accretion": "塔斯马尼亚增生板块", "Rayner-Ruker accretion": "雷纳–鲁克增生板块",
  "Ganderia": "甘德板块", "Ganderia-West Avalonia": "甘德–西阿瓦隆尼亚板块", "IGU assembly": "IGU 拼合板块", "Junction": "交汇板块",
  "Phoenix Ocean": "菲尼克斯洋板块", "Farallon Ocean": "法拉隆洋板块", "Izanagi Ocean": "伊泽奈岐洋板块",
  "Northern Rheic Ocean": "北瑞克洋板块", "Southern Iapetus": "南伊阿佩托斯洋板块", "Paleotethys Oceanic": "古特提斯洋板块",
  "Eastern Meso Tethys": "东中特提斯洋板块", "NeoTethys/Indian": "新特提斯–印度洋板块", "Mawson Sea": "莫森海板块",
  "Mirovoi Ocean (south)": "米洛维亚洋板块（南）", "Mirovoi Ocean subductin under Siberia-Baltica": "米洛维亚洋板块",
  "Cache Creek/Mezcalera Ocean": "卡什克里克–梅斯卡莱拉洋板块",
  "Ocean Plate subducting under India": "印度前缘俯冲洋板块", "Ocean plate subducting under Kalahari-TOAST-Antarctica": "卡拉哈里前缘俯冲洋板块",
  "Ocean Plate subducting under Australia-TOAST": "澳大利亚前缘俯冲洋板块", "Ocean plate subduction under Rodinia": "罗迪尼亚前缘俯冲洋板块",
  "Ocean plate subducting under Tianshan": "天山前缘俯冲洋板块", "Ocean plate under Laurentia": "劳伦前缘俯冲洋板块",
  "Subduction under COAB": "大洋板块", "Missing ocean basin": "推测洋盆板块", "Big ocean": "大洋板块", "Oceanic": "大洋板块"
};
const plateName = (en) => PLATE_ZH[en] || en;
const CAT = { tectonic: ["构造", "#5c544b"], life: ["生命", "#3d7a4e"], climate: ["气候", "#2e6c98"], extinction: ["生物灭绝", "#26221e"], impact: ["撞击", "#8a4f22"], oae: ["大洋缺氧", "#2a7d86"] };
const LIPTYPE = { CFB: "大陆溢流玄武岩", OP: "大洋高原", SLIP: "硅质大火成岩省", DS: "岩墙群与岩床群", VPM: "火山型被动陆缘" };
const PLUMECLS = { primary: "原生深源地幔柱（Courtillot et al. 2003 的 7 个之一）", deep: "层析成像显示根植于下地幔（French & Romanowicz 2015）", other: "深度与成因尚不确定的热点" };

// ------------------------------------------------------------------ state
const state = {
  t: 252, playing: false, speed: 10, anchor: 0, proj: "globe",
  view: { lon: 35, lat: 5, k: 1, tx: 0, ty: 0 },
  sel: null, layers: {}
};
const LAYERS = [
  ["age", "洋底年龄", "模型洋壳年龄网格（1° 重采样）；前寒武纪洋盆为模型推算", true],
  ["cont", "大陆地壳", "大陆块体（含被动陆缘），随板块移动", true],
  ["coast", "现今海岸线轮廓", "仅作位置参照，不代表当时的海岸线", true],
  ["bound", "板块边界", "洋中脊、俯冲带（齿指向上覆板块）、转换断层、裂谷", true],
  ["vel", "板块运动箭头", "箭头 = 该点 1000 万年的位移", false],
  ["lip", "大火成岩省", "喷发时闪烁，之后留在所在板块上", true],
  ["plume", "地幔柱 / 热点", "固定于地幔参考系的现今热点位置", true],
  ["track", "模型热点轨迹", "每 2 百万年在热点处生成海山并随板块漂移，俯冲后消失", true],
  ["volc", "实测海山与洋底高原", "Johansson et al. 2018 汇编，按年龄出现", true],
  ["llsvp", "LLSVP（核幔边界）", "2800 km 深处的大型低剪切波速区，地幔参考系中固定", true],
  ["events", "地质事件", "有地点的事件随板块移动", true],
  ["labels", "名称标注", "超大陆、陆块与大洋板块名称", true],
  ["grat", "经纬网", "所选参考系下的坐标", true]
];
for (const [k, , , on] of LAYERS) state.layers[k] = on;

// ------------------------------------------------------------------ projection
function mollweideTheta(phi) {
  const cps = Math.PI * Math.sin(phi); let i = 30, d;
  do { phi -= d = (phi + Math.sin(phi) - cps) / (1 + Math.cos(phi)); } while (Math.abs(d) > 1e-7 && --i > 0);
  return phi / 2;
}
const TH_N = 4096, TH = new Float64Array(TH_N + 1);          // lookup table for the Mollweide auxiliary angle
for (let i = 0; i <= TH_N; i++) TH[i] = mollweideTheta(-Math.PI / 2 + Math.PI * i / TH_N);
function thetaFast(phi) {
  const f = (phi + Math.PI / 2) / Math.PI * TH_N;
  if (f <= 0) return TH[0]; if (f >= TH_N) return TH[TH_N];
  const i = Math.floor(f); return TH[i] + (TH[i + 1] - TH[i]) * (f - i);
}
const MK = 2 * Math.SQRT2 / Math.PI;
function mollweideRaw(l, p) { const th = thetaFast(p); return [MK * l * Math.cos(th), Math.SQRT2 * Math.sin(th)]; }
mollweideRaw.invert = (x, y) => { const th = Math.asin(clamp1(y / Math.SQRT2)); return [x / ((2 * Math.SQRT2 / Math.PI) * Math.cos(th)), Math.asin(clamp1((2 * th + Math.sin(2 * th)) / Math.PI))]; };

const stage = $("#stage"), cv = $("#map"), ctx = cv.getContext("2d");
let W = 300, H = 300, dpr = 1, proj = null, projR = null, viewC = [1, 0, 0], viewM = null, viewQ = [1, 0, 0, 0];
function matToQuat(m) {                 // 3x3 rotation (row-major m[r][c]) -> quaternion [w,x,y,z]
  const tr = m[0][0] + m[1][1] + m[2][2]; let S;
  if (tr > 0) { S = Math.sqrt(tr + 1) * 2; return [0.25 * S, (m[2][1] - m[1][2]) / S, (m[0][2] - m[2][0]) / S, (m[1][0] - m[0][1]) / S]; }
  if (m[0][0] > m[1][1] && m[0][0] > m[2][2]) { S = Math.sqrt(1 + m[0][0] - m[1][1] - m[2][2]) * 2; return [(m[2][1] - m[1][2]) / S, 0.25 * S, (m[0][1] + m[1][0]) / S, (m[0][2] + m[2][0]) / S]; }
  if (m[1][1] > m[2][2]) { S = Math.sqrt(1 + m[1][1] - m[0][0] - m[2][2]) * 2; return [(m[0][2] - m[2][0]) / S, (m[0][1] + m[1][0]) / S, 0.25 * S, (m[1][2] + m[2][1]) / S]; }
  S = Math.sqrt(1 + m[2][2] - m[0][0] - m[1][1]) * 2; return [(m[1][0] - m[0][1]) / S, (m[0][2] + m[2][0]) / S, (m[1][2] + m[2][1]) / S, 0.25 * S];
}
function makeProjection() {
  const v = state.view;
  if (state.proj === "globe") {
    proj = d3.geoOrthographic().clipAngle(90).precision(0.7);
    const r = Math.min(W, H) / 2 * 0.9;
    proj.scale(r * v.k).translate([W / 2, H / 2]).rotate([-v.lon, -v.lat, 0]);
  } else {
    proj = d3.geoProjection(mollweideRaw).precision(0.7).rotate([-v.lon, 0, 0]);
    proj.fitExtent([[10, 10], [W - 10, H - 10]], { type: "Sphere" });
    const s = proj.scale(), tr = proj.translate();
    proj.scale(s * v.k).translate([tr[0] + v.tx, tr[1] + v.ty]);
  }
  viewC = xyzOf(v.lat, v.lon);
  // projR: same screen mapping without view rotation or resampling; geometry is pre-rotated by viewQ
  projR = (state.proj === "globe" ? d3.geoOrthographic().clipAngle(90) : d3.geoProjection(mollweideRaw))
    .precision(0).rotate([0, 0, 0]).scale(proj.scale()).translate(proj.translate());
  FS.s = proj.scale(); FS.x = proj.translate()[0]; FS.y = proj.translate()[1]; FS.globe = state.proj === "globe";
  // geographic images of the rotated-frame axes (columns of the inverse of d3's view rotation)
  const R = d3.geoRotation(proj.rotate());
  const c1 = xyzOf(...R.invert([0, 0]).reverse()), c2 = xyzOf(...R.invert([90, 0]).reverse()), c3 = xyzOf(...R.invert([0, 90]).reverse());
  viewM = [c1[0], c1[1], c1[2], c2[0], c2[1], c2[2], c3[0], c3[1], c3[2]];
  // forward view rotation as a quaternion: rows of the forward matrix are the columns above
  viewQ = matToQuat([[c1[0], c1[1], c1[2]], [c2[0], c2[1], c2[2]], [c3[0], c3[1], c3[2]]]);
  qvMap = new Map();
}
function resize() {
  const r = stage.getBoundingClientRect();
  W = Math.max(200, r.width); H = Math.max(200, r.height);
  dpr = Math.min(2, window.devicePixelRatio || 1);
  cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
  makeProjection(); invalidate();
}
function projectV(v) {          // unit vector (current frame) -> screen point or null when hidden
  if (state.proj === "globe" && dot(v, viewC) < 0.015) return null;
  const p = proj(toLonLat(v));
  return p && isFinite(p[0]) ? p : null;
}

// d3 stream sinks
// Rings are closed with an explicit lineTo back to the start: in Chrome, closePath() on a path that already
// holds many sub-paths costs time proportional to the whole path, which made layer drawing quadratic.
function pathSink(target) {
  let poly = false, first = true, x0 = 0, y0 = 0;
  return {
    point(x, y) { if (first) { target.moveTo(x, y); x0 = x; y0 = y; first = false; } else target.lineTo(x, y); },
    lineStart() { first = true; }, lineEnd() { if (poly && !first) target.lineTo(x0, y0); },
    polygonStart() { poly = true; }, polygonEnd() { poly = false; }, sphere() {}
  };
}
function recSink() {
  const s = { lines: [], cur: null,
    point(x, y) { this.cur.push(x, y); }, lineStart() { this.cur = []; },
    lineEnd() { if (this.cur.length >= 4) this.lines.push(this.cur); this.cur = null; },
    polygonStart() {}, polygonEnd() {}, sphere() {} };
  return s;
}
const ctxSink = pathSink(ctx);
const tmpV = [0, 0, 0];
function streamLine(s, a, q) {
  s.lineStart();
  for (let k = 0, n = a.length; k < n; k += 3) {
    G.qrot(q, a[k], a[k + 1], a[k + 2], tmpV);
    s.point(Math.atan2(tmpV[1], tmpV[0]) * R2D, Math.asin(clamp1(tmpV[2])) * R2D);
  }
  s.lineEnd();
}
function streamPolys(s, rings, q) { for (const r of rings) { s.polygonStart(); streamLine(s, r, q); s.polygonEnd(); } }
// Fast path: rotate a ring/line by q (plate + view) and write it straight to target when no clipping is
// needed (globe: wholly on the near side; map: no antimeridian crossing); otherwise go through d3.
let RB = new Float64Array(8192), LB = new Float64Array(8192);
function emit(target, sink, a, q, closed) {
  const n3 = a.length, n = n3 / 3;
  if (RB.length < n3) { RB = new Float64Array(n3 * 2); LB = new Float64Array(n3 * 2); }
  const w = q[0], qx = q[1], qy = q[2], qz = q[3];
  let front = 0;
  for (let k = 0; k < n3; k += 3) {
    const x = a[k], y = a[k + 1], z = a[k + 2];
    const tx = 2 * (qy * z - qz * y), ty = 2 * (qz * x - qx * z), tz = 2 * (qx * y - qy * x);
    const X = x + w * tx + (qy * tz - qz * ty);
    RB[k] = X; RB[k + 1] = y + w * ty + (qz * tx - qx * tz); RB[k + 2] = z + w * tz + (qx * ty - qy * tx);
    if (X > 0) front++;
  }
  const sc = FS.s, ox = FS.x, oy = FS.y;
  if (FS.globe) {
    if (front === 0) return;
    if (front === n) {
      target.moveTo(ox + sc * RB[1], oy - sc * RB[2]);
      for (let k = 3; k < n3; k += 3) target.lineTo(ox + sc * RB[k + 1], oy - sc * RB[k + 2]);
      if (closed) target.lineTo(ox + sc * RB[1], oy - sc * RB[2]);
      return;
    }
  } else {
    let ok = true, prev = 0;
    for (let k = 0, i = 0; k < n3; k += 3, i += 2) {
      const l = Math.atan2(RB[k + 1], RB[k]);
      LB[i] = l; LB[i + 1] = Math.asin(clamp1(RB[k + 2]));
      if (k && Math.abs(l - prev) > Math.PI) ok = false;
      prev = l;
    }
    if (closed && Math.abs(LB[0] - prev) > Math.PI) ok = false;
    if (ok) {
      let fx = 0, fy = 0;
      for (let i = 0; i < 2 * n; i += 2) {
        const th = thetaFast(LB[i + 1]), X = ox + sc * MK * LB[i] * Math.cos(th), Y = oy - sc * Math.SQRT2 * Math.sin(th);
        if (i) target.lineTo(X, Y); else { target.moveTo(X, Y); fx = X; fy = Y; }
      }
      if (closed) target.lineTo(fx, fy);
      return;
    }
  }
  if (closed) sink.polygonStart();
  sink.lineStart();
  for (let k = 0; k < n3; k += 3) sink.point(Math.atan2(RB[k + 1], RB[k]) * R2D, Math.asin(clamp1(RB[k + 2])) * R2D);
  sink.lineEnd();
  if (closed) sink.polygonEnd();
}
function emitRings(target, sink, rings, q) { for (const r of rings) emit(target, sink, r, q, true); }
const FS = { s: 1, x: 0, y: 0, globe: true };

// ------------------------------------------------------------------ rotations for the current frame
let qMap = new Map(), qTime = NaN, qAnchor = -1, qvMap = new Map();
function Q(pid) {                       // present-day -> time t, current anchor frame
  if (qTime !== state.t || qAnchor !== state.anchor) { qMap = new Map(); qTime = state.t; qAnchor = state.anchor; qvMap = new Map(); }
  let q = qMap.get(pid);
  if (q === undefined) { q = RM.get(pid, state.t); qMap.set(pid, q); }
  return q;
}
function QV(pid) {                      // plate rotation followed by the view rotation
  if (qTime !== state.t || qAnchor !== state.anchor) { qMap = new Map(); qTime = state.t; qAnchor = state.anchor; qvMap = new Map(); }
  let q = qvMap.get(pid);
  if (q === undefined) { const a = Q(pid); q = a ? G.qmul(viewQ, a) : null; qvMap.set(pid, q); }
  return q;
}
const VQ = (q) => (q ? G.qmul(viewQ, q) : null);
// Mantle (anchor 0) frame -> current anchor frame at time t
function mantleToFrame(t) {
  if (state.anchor === 0) return [1, 0, 0, 0];
  const a = RM.absolute0(state.anchor, t);
  return a ? G.qinv(a) : null;
}
function stepIndex(t) {           // nearest boundary snapshot
  let lo = 0, hi = STEPS.length - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (STEPS[m] <= t) lo = m; else hi = m; }
  return (t - STEPS[lo] <= STEPS[hi] - t) ? lo : hi;
}
const segCache = new Map();
function stepSegs(k) {
  let s = segCache.get(k);
  if (!s) {
    s = TOPO.segs[k].map(([type, pids, enc]) => ({ type, pids, a: densify(llArrToXYZ(decodePolyline(enc)), false) }));
    if (segCache.size > 40) segCache.delete(segCache.keys().next().value);
    segCache.set(k, s);
  }
  return s;
}
function stageRot(pid, T, t) {          // rotation moving a geometry of plate pid from time T to time t
  const a = RM.get(pid, t), b = RM.get(pid, T);
  return a && b ? G.qmul(a, G.qinv(b)) : null;
}

// ------------------------------------------------------------------ seafloor-age raster
const AGE_FRAMES = new Array(AGE.times.length).fill(null);
const AGE_STOPS = [[0, "#f3efc6"], [10, "#d5ebbb"], [25, "#acdab0"], [45, "#82c6ab"], [70, "#61aea9"], [100, "#4c91a6"],
  [140, "#43749e"], [190, "#425a92"], [250, "#414680"], [340, "#3a376c"]];
const NODATA_RGB = [214, 209, 196];
function hexRGB(h) { return [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)]; }
function ageColor(a) {
  for (let k = 1; k < AGE_STOPS.length; k++) {
    if (a <= AGE_STOPS[k][0] || k === AGE_STOPS.length - 1) {
      const [a0, c0] = AGE_STOPS[k - 1], [a1, c1] = AGE_STOPS[k];
      const f = Math.max(0, Math.min(1, (a - a0) / (a1 - a0))), p = hexRGB(c0), q = hexRGB(c1);
      return [p[0] + (q[0] - p[0]) * f, p[1] + (q[1] - p[1]) * f, p[2] + (q[2] - p[2]) * f];
    }
  }
}
const LUT = new Uint32Array(256);           // index = round(age/1.5 Myr), packed RGBA (little endian)
for (let i = 0; i < 256; i++) { const [r, g, b] = ageColor(i * 1.5); LUT[i] = (255 << 24) | (Math.round(b) << 16) | (Math.round(g) << 8) | Math.round(r); }
const LUT_NODATA = (255 << 24) | (NODATA_RGB[2] << 16) | (NODATA_RGB[1] << 8) | NODATA_RGB[0];
async function inflateRaw(b64) {
  const bin = Uint8Array.from(atob(b64), (c) => c.charCodeAt(0));
  const stream = new Blob([bin]).stream().pipeThrough(new DecompressionStream("deflate-raw"));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}
let ageSupported = typeof DecompressionStream === "function";
async function loadAgeFrames() {
  if (!ageSupported) return;
  const order = AGE.times.map((t, i) => i).sort((a, b) => Math.abs(AGE.times[a] - state.t) - Math.abs(AGE.times[b] - state.t));
  try {
    for (const i of order) {
      AGE_FRAMES[i] = await inflateRaw(AGE.frames[i]);
      AGE.frames[i] = null;
      if (Math.abs(AGE.times[i] - state.t) <= 10) invalidate();
    }
  } catch (e) { ageSupported = false; console.warn("age grid unavailable", e); }
}
// raster pixel size in CSS px: 2 at rest, 3 while playing or dragging (the 1° data are coarser than either)
const rasterStep = () => (state.playing || (drag && (drag.moved || drag.pinch)) ? 3 : 2);
const ageCv = document.createElement("canvas"), ageCtx = ageCv.getContext("2d");
let ageImg = null, ageBuf = null;
function ageFrameIndex(t) {
  const T = AGE.times; let lo = 0, hi = T.length - 1;
  if (t <= T[0]) return [0, 0, 0];
  if (t >= T[hi]) return [hi, hi, 0];
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (T[m] <= t) lo = m; else hi = m; }
  return [lo, hi, (t - T[lo]) / (T[hi] - T[lo])];
}
function sampleFrame(F, lat, lon) {            // bilinear over valid cells, -1 when no ocean crust
  let fx = lon + 179.5, fy = lat + 89.5;
  if (fy < 0) fy = 0; if (fy > 179) fy = 179;
  let i0 = Math.floor(fx), j0 = Math.floor(fy);
  const wx = fx - i0, wy = fy - j0;
  if (j0 >= 179) j0 = 178;
  i0 = ((i0 % 360) + 360) % 360; const i1 = (i0 + 1) % 360;
  const r0 = j0 * 360, r1 = r0 + 360;
  const v00 = F[r0 + i0], v10 = F[r0 + i1], v01 = F[r1 + i0], v11 = F[r1 + i1];
  let s = 0, w = 0, ww;
  if (v00 !== 255) { ww = (1 - wx) * (1 - wy); s += v00 * ww; w += ww; }
  if (v10 !== 255) { ww = wx * (1 - wy); s += v10 * ww; w += ww; }
  if (v01 !== 255) { ww = (1 - wx) * wy; s += v01 * ww; w += ww; }
  if (v11 !== 255) { ww = wx * wy; s += v11 * ww; w += ww; }
  return w >= 0.5 ? (s / w) * 2 : -1;
}
function ageAt(lat0, lon0, t) {                // age (Myr) at a mantle-frame position and time t
  const [ia, ib, f] = ageFrameIndex(t), Fa = AGE_FRAMES[ia], Fb = AGE_FRAMES[ib];
  let A = -1, B = -1;
  if (Fa) { A = sampleFrame(Fa, lat0, lon0); if (A >= 0) { A -= (t - AGE.times[ia]); if (A < 0) A = -1; } }
  if (Fb) { B = sampleFrame(Fb, lat0, lon0); if (B >= 0) B += (AGE.times[ib] - t); }
  if (A >= 0 && B >= 0) return A * (1 - f) + B * f;
  if (A >= 0 && (f <= 0.5 || !Fb)) return A;
  if (B >= 0 && (f >= 0.5 || !Fa)) return B;
  return -1;
}
function drawAgeRaster(t) {
  const [ia, ib] = ageFrameIndex(t);
  if (!AGE_FRAMES[ia] && !AGE_FRAMES[ib]) return false;
  const RS = rasterStep(), rw = Math.ceil(W / RS), rh = Math.ceil(H / RS);
  if (!ageImg || ageImg.width !== rw || ageImg.height !== rh) {
    ageCv.width = rw; ageCv.height = rh; ageImg = ageCtx.createImageData(rw, rh); ageBuf = new Uint32Array(ageImg.data.buffer);
  }
  const qa = state.anchor === 0 ? null : RM.absolute0(state.anchor, t);   // anchor frame -> mantle frame
  let M = viewM;
  if (qa) {
    const c = [rot(qa, [M[0], M[1], M[2]]), rot(qa, [M[3], M[4], M[5]]), rot(qa, [M[6], M[7], M[8]])];
    M = [c[0][0], c[0][1], c[0][2], c[1][0], c[1][1], c[1][2], c[2][0], c[2][1], c[2][2]];
  }
  const [m0, m1, m2, m3, m4, m5, m6, m7, m8] = M;
  const s = proj.scale(), [tx, ty] = proj.translate(), globe = state.proj === "globe";
  const K = 2 * Math.SQRT2 / Math.PI;
  let p = 0;
  for (let j = 0; j < rh; j++) {
    const y = (ty - (j + 0.5) * RS) / s;
    for (let i = 0; i < rw; i++, p++) {
      const x = ((i + 0.5) * RS - tx) / s;
      let vx, vy, vz;
      if (globe) {
        const r2 = x * x + y * y;
        if (r2 >= 1) { ageBuf[p] = 0; continue; }
        vx = Math.sqrt(1 - r2); vy = x; vz = y;
      } else {
        if (y <= -Math.SQRT2 || y >= Math.SQRT2) { ageBuf[p] = 0; continue; }
        const th = Math.asin(y / Math.SQRT2), ct = Math.cos(th), l = x / (K * ct);
        if (l < -Math.PI || l > Math.PI || ct < 1e-9) { ageBuf[p] = 0; continue; }
        const ph = Math.asin(clamp1((2 * th + Math.sin(2 * th)) / Math.PI)), cp = Math.cos(ph);
        vx = cp * Math.cos(l); vy = cp * Math.sin(l); vz = Math.sin(ph);
      }
      // columns of M are the geographic images of the rotated-frame axes
      const gx = m0 * vx + m3 * vy + m6 * vz, gy = m1 * vx + m4 * vy + m7 * vz, gz = m2 * vx + m5 * vy + m8 * vz;
      const a = ageAt(Math.asin(clamp1(gz)) * R2D, Math.atan2(gy, gx) * R2D, t);
      ageBuf[p] = a < 0 ? LUT_NODATA : LUT[Math.min(255, Math.round(a / 1.5))];
    }
  }
  ageCtx.putImageData(ageImg, 0, 0);
  ctx.save(); ctx.imageSmoothingEnabled = true; ctx.drawImage(ageCv, 0, 0, rw * RS, rh * RS); ctx.restore();
  return true;
}

// ------------------------------------------------------------------ drawing helpers
const PAPER = "#f3eee4", INK = "#26221e";
function sphereOutline(target) { d3.geoStream({ type: "Sphere" }, proj.stream(pathSink(target))); }
function strokeHalo(path, color, width, halo = "rgba(243,238,228,.75)", hw = width + 2) {
  ctx.strokeStyle = halo; ctx.lineWidth = hw; ctx.stroke(path);
  ctx.strokeStyle = color; ctx.lineWidth = width; ctx.stroke(path);
}
let hatch = null;
function hatchPattern() {
  if (hatch) return hatch;
  const c = document.createElement("canvas"); c.width = c.height = 10;
  const g = c.getContext("2d"); g.strokeStyle = "rgba(106,85,176,.55)"; g.lineWidth = 1.2;
  g.beginPath(); g.moveTo(-2, 12); g.lineTo(12, -2); g.moveTo(-2, 2); g.lineTo(2, -2); g.moveTo(8, 12); g.lineTo(12, 8); g.stroke();
  // pattern cell is 10 px: a sparse 45-degree hatch
  hatch = ctx.createPattern(c, "repeat");
  return hatch;
}
const textW = new Map();
function measure(txt, font) { const k = font + "|" + txt; let w = textW.get(k); if (w === undefined) { ctx.font = font; w = ctx.measureText(txt).width; textW.set(k, w); } return w; }

// ------------------------------------------------------------------ main render
let needs = true, hits = [], lipPaths = [], flashes = [];
function invalidate() { needs = true; }
function render(now) {
  const t = state.t, L = state.layers;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, H);
  hits = []; lipPaths = [];
  const labels = [];
  const globe = state.proj === "globe";
  // ---- sphere base & shadow
  const sph = new Path2D(); sphereOutline(sph);
  ctx.save();
  if (globe) { ctx.shadowColor = "rgba(60,45,25,.22)"; ctx.shadowBlur = 24; ctx.shadowOffsetY = 6; }
  ctx.fillStyle = `rgb(${NODATA_RGB.join(",")})`; ctx.fill(sph);
  ctx.restore();
  ctx.save(); ctx.clip(sph);
  if (L.age && ageSupported) drawAgeRaster(t);
  else { ctx.fillStyle = "#a9c4c3"; ctx.fill(sph); }
  // ---- continents
  if (L.cont) {
    ctx.beginPath();
    const s = projR.stream(ctxSink);
    for (const f of CONT) { if (t > f.b || t < f.e) continue; const q = QV(f.pid); if (q) emitRings(ctx, s, f.rings, q); }
    ctx.fillStyle = "#e6d8b6"; ctx.fill();
  }
  if (L.coast) {
    ctx.beginPath();
    const s = projR.stream(ctxSink);
    for (const f of COAST) { if (t > f.b || t < f.e) continue; const q = QV(f.pid); if (q) emitRings(ctx, s, f.rings, q); }
    ctx.fillStyle = "#d8c49b"; ctx.fill();
    ctx.strokeStyle = "rgba(126,103,62,.75)"; ctx.lineWidth = 0.55; ctx.stroke();
  }
  // ---- observed volcanic features
  if (L.volc) {
    ctx.beginPath();
    const s = projR.stream(ctxSink);
    for (const f of VOLCF) { if (t > f.age) continue; const q = QV(f.pid); if (q) emitRings(ctx, s, f.rings, q); }
    ctx.fillStyle = "rgba(92,66,46,.55)"; ctx.fill();
  }
  // ---- LIPs
  const activeLips = [];
  if (L.lip) {
    for (const Lp of LIPS) {
      const vis = Lp.parts.filter((p) => t <= p.age);
      if (!vis.length) continue;
      const path = new Path2D(), s = projR.stream(pathSink(path));
      for (const p of vis) { const q = QV(p.pid); if (q) emitRings(path, s, p.rings, q); }
      const active = t <= Lp.age && t >= Lp.activeEnd;
      if (active) activeLips.push(Lp);
      // older provinces fade (weathered, eroded, partly buried) but stay on their plate
      const fade = active ? 1 : Math.max(0.42, 1 - (Lp.age - t) / 400);
      ctx.fillStyle = active ? "rgba(192,57,159,.88)" : `rgba(154,47,134,${(0.68 * fade).toFixed(3)})`; ctx.fill(path);
      ctx.strokeStyle = active ? "#5c1550" : `rgba(98,28,84,${(0.85 * fade).toFixed(3)})`; ctx.lineWidth = active ? 1.1 : 0.7; ctx.stroke(path);
      lipPaths.push([Lp, path]);
    }
  }
  // ---- LLSVP (deep mantle, fixed in the mantle frame)
  const m2f = mantleToFrame(t);
  if (L.llsvp && m2f) {
    const path = new Path2D(), s = projR.stream(pathSink(path)), qv = VQ(m2f);
    for (const P of LLSVP_POLYS) { s.polygonStart(); for (const r of P.rings) streamLine(s, r, qv); s.polygonEnd(); }
    ctx.fillStyle = "rgba(106,85,176,.07)"; ctx.fill(path);
    ctx.save(); ctx.globalAlpha = 0.55; ctx.fillStyle = hatchPattern(); ctx.fill(path); ctx.restore();
    ctx.setLineDash([6, 4]); ctx.strokeStyle = "rgba(243,238,228,.7)"; ctx.lineWidth = 3; ctx.stroke(path);
    ctx.strokeStyle = "rgba(80,60,150,.95)"; ctx.lineWidth = 1.4; ctx.stroke(path); ctx.setLineDash([]);
    for (const P of LLSVP_POLYS) {
      const pt = projectV(rot(m2f, xyzOf(P.c[0], P.c[1])));
      if (pt) labels.push({ x: pt[0], y: pt[1] + 16, txt: "LLSVP", sub: "核幔边界低速区", font: "600 11px " + SANS, color: "#4d3d8f", pri: 35 });
    }
  }
  // ---- graticule
  if (L.grat) {
    ctx.beginPath();
    d3.geoStream(d3.geoGraticule().step([30, 30])(), proj.stream(ctxSink));
    ctx.strokeStyle = "rgba(38,34,30,.14)"; ctx.lineWidth = 0.6; ctx.stroke();
    ctx.beginPath(); d3.geoStream({ type: "LineString", coordinates: [[-180, 0], [-90, 0], [0, 0], [90, 0], [180, 0]] }, proj.stream(ctxSink));
    ctx.strokeStyle = "rgba(38,34,30,.3)"; ctx.lineWidth = 0.8; ctx.stroke();
  }
  // ---- plate boundaries
  const k = stepIndex(t), T = STEPS[k];
  if (L.bound) drawBoundaries(k, T, t);
  // ---- velocity arrows
  if (L.vel) drawVelocities(k, t);
  // ---- hotspot tracks
  if (L.track && m2f) drawSeeds(t, m2f);
  // ---- plumes
  if (L.plume && m2f) {
    for (const P of PLUMES) {
      if (t > P.start) continue;
      const pt = projectV(rot(m2f, P.v)); if (!pt) continue;
      const [x, y] = pt, prim = P.cls === "primary";
      const g = ctx.createRadialGradient(x, y, 0, x, y, prim ? 15 : 11);
      g.addColorStop(0, "rgba(232,116,40,.55)"); g.addColorStop(1, "rgba(232,116,40,0)");
      ctx.fillStyle = g; ctx.beginPath(); ctx.arc(x, y, prim ? 15 : 11, 0, 7); ctx.fill();
      ctx.beginPath(); ctx.arc(x, y, prim ? 5.2 : 4.2, 0, 7); ctx.fillStyle = "rgba(243,238,228,.9)"; ctx.fill();
      ctx.lineWidth = 1.4; ctx.strokeStyle = INK; ctx.stroke();
      ctx.beginPath(); ctx.arc(x, y, prim ? 2.6 : 2.1, 0, 7); ctx.fillStyle = "#d0661c"; ctx.fill();
      hits.push({ x, y, r: 12, kind: "plume", ref: P });
      if (prim || state.view.k >= 1.6 || isSel("plume", P)) labels.push({ x: x + 8, y: y - 8, txt: P.zh, font: "500 11px " + SANS, color: "#7a3a0e", pri: prim ? 45 : 28, align: "left" });
    }
  }
  // ---- LIP markers and labels
  if (L.lip) {
    for (const Lp of LIPS) {
      if (t > Lp.age || !Lp.main) continue;
      const q = Q(Lp.main.pid); if (!q) continue;
      const pt = projectV(rot(q, Lp.main.v)); if (!pt) continue;
      const since = Lp.age - t, active = t >= Lp.activeEnd;
      hits.push({ x: pt[0], y: pt[1], r: 10, kind: "lip", ref: Lp });
      if (active) {
        ctx.beginPath(); ctx.arc(pt[0], pt[1], 4, 0, 7); ctx.fillStyle = "#c0399f"; ctx.fill(); ctx.lineWidth = 1.5; ctx.strokeStyle = PAPER; ctx.stroke();
      }
      const big = (Lp.area || 0) >= 0.9;
      if (active || since < 25 || big || isSel("lip", Lp) || state.view.k >= 2.2)
        labels.push({ x: pt[0], y: pt[1] - 10, txt: Lp.zh, font: (active ? "600 " : "500 ") + "11.5px " + SANS, color: "#6e1f60", pri: active ? 90 : since < 25 ? 62 : 40 });
    }
  }
  // ---- located events
  if (L.events) {
    for (const E of EVENTS) {
      if (!E.v || t > E.age || E.pid == null) continue;
      const q = Q(E.pid); if (!q) continue;
      const pt = projectV(rot(q, E.v)); if (!pt) continue;
      drawEventMarker(E, pt[0], pt[1]);
      hits.push({ x: pt[0], y: pt[1], r: 10, kind: "event", ref: E });
      const since = E.age - t;
      if (since < 30 || isSel("event", E) || state.view.k >= 2.2)
        labels.push({ x: pt[0] + 8, y: pt[1] + 4, txt: E.zh, font: "500 11px " + SANS, color: INK, pri: since < 30 ? 58 : 30, align: "left" });
    }
  }
  // ---- flashes (eruptions & events crossed during playback)
  drawFlashes(now);
  ctx.restore();
  // ---- rim
  ctx.lineWidth = 1; ctx.strokeStyle = "rgba(38,34,30,.55)"; ctx.stroke(sph);
  // ---- labels (outside the sphere clip so names near the rim are not cut)
  if (L.labels) collectNameLabels(t, k, T, labels);
  placeLabels(labels);
  return activeLips;
}
const SANS = getComputedStyle(document.documentElement).getPropertyValue("--sans") || "sans-serif";
const SERIF = getComputedStyle(document.documentElement).getPropertyValue("--serif") || "serif";
function isSel(kind, ref) { return state.sel && state.sel.kind === kind && state.sel.ref === ref; }

function drawBoundaries(k, T, t) {
  const segs = stepSegs(k);
  const stage = new Map();
  const S = (pid) => { let q = stage.get(pid); if (q === undefined) { q = stageRot(pid, T, t); stage.set(pid, q); } return q; };
  const byType = { R: new Path2D(), C: new Path2D(), T: new Path2D(), O: new Path2D() };
  const sub = { lines: [], cur: null, moveTo(x, y) { this.cur = [x, y]; this.lines.push(this.cur); }, lineTo(x, y) { this.cur.push(x, y); }, closePath() {} };
  const subStream = projR.stream(pathSink(sub));
  const streams = {}; for (const ty of ["R", "C", "T", "O"]) streams[ty] = projR.stream(pathSink(byType[ty]));
  const ident = [1, 0, 0, 0];
  for (const sg of segs) {
    let q;
    if (sg.pids.length >= 2) {
      const a = S(sg.pids[0]), b = S(sg.pids[1]);
      q = a && b ? G.slerp(a, b, 0.5) : (a || b || ident);
    } else q = S(sg.pids[0]) || ident;
    q = G.qmul(viewQ, q);
    if (sg.type === "S") emit(sub, subStream, sg.a, q, false);
    else { const ty = streams[sg.type] ? sg.type : "O"; emit(byType[ty], streams[ty], sg.a, q, false); }
  }
  ctx.lineCap = "round"; ctx.lineJoin = "round";
  ctx.setLineDash([2, 3]); strokeHalo(byType.O, "rgba(74,68,62,.75)", 0.8, "rgba(243,238,228,.4)"); ctx.setLineDash([]);
  strokeHalo(byType.T, "rgba(64,58,52,.9)", 0.9, "rgba(243,238,228,.55)");
  ctx.setLineDash([5, 3]); strokeHalo(byType.C, "#c4402b", 1.4); ctx.setLineDash([]);
  strokeHalo(byType.R, "#c4402b", 1.7, "rgba(243,238,228,.8)", 3.6);
  // subduction zones with teeth on the overriding-plate (left) side
  const line = new Path2D(), teeth = new Path2D();
  const step = 10, size = 4.2 * Math.min(1.3, Math.max(0.8, Math.sqrt(state.view.k)));
  for (const pts of sub.lines) {
    if (pts.length < 4) continue;
    line.moveTo(pts[0], pts[1]);
    let carry = step / 2;
    for (let i = 2; i < pts.length; i += 2) {
      const x0 = pts[i - 2], y0 = pts[i - 1], x1 = pts[i], y1 = pts[i + 1];
      line.lineTo(x1, y1);
      const dx = x1 - x0, dy = y1 - y0, len = Math.hypot(dx, dy);
      if (len < 1e-6) continue;
      const ux = dx / len, uy = dy / len, nx = uy, ny = -ux;     // left normal in screen space
      let d = carry;
      while (d < len) {
        const cx = x0 + ux * d, cy = y0 + uy * d;
        teeth.moveTo(cx - ux * size * 0.6, cy - uy * size * 0.6);
        teeth.lineTo(cx + nx * size, cy + ny * size);
        teeth.lineTo(cx + ux * size * 0.6, cy + uy * size * 0.6);
        teeth.lineTo(cx - ux * size * 0.6, cy - uy * size * 0.6);
        d += step;
      }
      carry = d - len;
    }
  }
  ctx.strokeStyle = "rgba(243,238,228,.8)"; ctx.lineWidth = 3.6; ctx.stroke(line);
  ctx.strokeStyle = "#1f1c1a"; ctx.lineWidth = 1.7; ctx.stroke(line);
  ctx.fillStyle = "#1f1c1a"; ctx.fill(teeth);
}

function plateAtGrid(k) {               // grid point -> plate entry at snapshot k
  const str = TOPO.gridPlate[k], plates = TOPO.plates[k];
  const A = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+/";
  return (gi) => { const ch = str[gi]; if (ch === "~") return null; return plates[A.indexOf(ch)] || null; };
}
function velocityAt(pid, x, t) {          // x in current frame -> [velocity vector per Myr, cm/yr]
  const a = RM.get(pid, t); if (!a) return null;
  let v;
  const b = RM.get(pid, t + 1);
  if (b) { const prev = rot(G.qmul(b, G.qinv(a)), x); v = [x[0] - prev[0], x[1] - prev[1], x[2] - prev[2]]; }
  else { const c = t >= 1 ? RM.get(pid, t - 1) : null; if (!c) return null; const next = rot(G.qmul(c, G.qinv(a)), x); v = [next[0] - x[0], next[1] - x[1], next[2] - x[2]]; }
  return [v, Math.hypot(v[0], v[1], v[2]) * 6371 / 10];
}
function drawVelocities(k, t) {
  const pf = plateAtGrid(k), m2f = mantleToFrame(t);
  if (!m2f) return;
  const path = new Path2D(), heads = new Path2D();
  for (let gi = 0; gi < GRID.length; gi++) {
    const pl = pf(gi); if (!pl) continue;
    const x = rot(m2f, GRID[gi]);
    const pv = velocityAt(pl[0], x, t); if (!pv) continue;
    const [v, sp] = pv; if (sp < 0.2) continue;
    const p0 = projectV(x), p1 = projectV(norm([x[0] + v[0] * 10, x[1] + v[1] * 10, x[2] + v[2] * 10]));
    if (!p0 || !p1) continue;
    const dx = p1[0] - p0[0], dy = p1[1] - p0[1], len = Math.hypot(dx, dy);
    if (len < 2 || len > 200) continue;
    path.moveTo(p0[0], p0[1]); path.lineTo(p1[0], p1[1]);
    const ux = dx / len, uy = dy / len, hs = Math.min(5, 2 + len * 0.12);
    heads.moveTo(p1[0], p1[1]); heads.lineTo(p1[0] - ux * hs + uy * hs * 0.55, p1[1] - uy * hs - ux * hs * 0.55);
    heads.lineTo(p1[0] - ux * hs - uy * hs * 0.55, p1[1] - uy * hs + ux * hs * 0.55); heads.lineTo(p1[0], p1[1]);
  }
  ctx.strokeStyle = "rgba(243,238,228,.7)"; ctx.lineWidth = 2.6; ctx.stroke(path);
  ctx.strokeStyle = "rgba(30,26,24,.85)"; ctx.lineWidth = 1.1; ctx.stroke(path);
  ctx.fillStyle = "rgba(30,26,24,.85)"; ctx.fill(heads);
}

const SEED_RAMP = [[0, [236, 124, 38]], [20, [214, 98, 30]], [50, [170, 72, 26]], [90, [118, 50, 22]]];
function seedColor(a) {
  for (let i = 1; i < SEED_RAMP.length; i++) if (a <= SEED_RAMP[i][0] || i === SEED_RAMP.length - 1) {
    const [a0, c0] = SEED_RAMP[i - 1], [a1, c1] = SEED_RAMP[i], f = Math.max(0, Math.min(1, (a - a0) / (a1 - a0)));
    return `rgb(${c0.map((c, j) => Math.round(c + (c1[j] - c) * f)).join(",")})`;
  }
}
function seedPos(S, t) {
  const ts = S.times, n = ts.length;
  if (t > S.birth || t <= S.death && S.death > 0) return null;
  for (let i = 0; i < n - 1; i++) {
    if (t <= ts[i] && t >= ts[i + 1]) {
      const f = (ts[i] - t) / (ts[i] - ts[i + 1]), a = S.pos;
      return norm([a[3 * i] + (a[3 * i + 3] - a[3 * i]) * f, a[3 * i + 1] + (a[3 * i + 4] - a[3 * i + 1]) * f, a[3 * i + 2] + (a[3 * i + 5] - a[3 * i + 2]) * f]);
    }
  }
  const i = n - 1;                        // after the last sample (about to be subducted) or at birth == 0
  return [S.pos[3 * i], S.pos[3 * i + 1], S.pos[3 * i + 2]];
}
function drawSeeds(t, m2f) {
  const buckets = new Map();
  for (const S of SEEDS) {
    const p = seedPos(S, t); if (!p) continue;
    const pt = projectV(rot(m2f, p)); if (!pt) continue;
    const a = S.birth - t, key = Math.min(18, Math.floor(a / 5));
    let b = buckets.get(key); if (!b) buckets.set(key, b = []);
    b.push(pt[0], pt[1]);
    if (S.side === 0) hits.push({ x: pt[0], y: pt[1], r: 5, kind: "seed", ref: S });
  }
  const r = 1.55 * Math.min(1.7, Math.max(0.9, Math.sqrt(state.view.k)));
  for (const [key, arr] of [...buckets.entries()].sort((a, b) => b[0] - a[0])) {
    const path = new Path2D();
    for (let i = 0; i < arr.length; i += 2) { path.moveTo(arr[i] + r, arr[i + 1]); path.arc(arr[i], arr[i + 1], r, 0, 6.2832); }
    ctx.fillStyle = seedColor(key * 5 + 2.5); ctx.fill(path);
    ctx.lineWidth = 0.5; ctx.strokeStyle = "rgba(50,24,8,.45)"; ctx.stroke(path);
  }
}
function drawEventMarker(E, x, y) {
  ctx.save(); ctx.translate(x, y);
  ctx.lineWidth = 1.3; ctx.strokeStyle = INK; ctx.fillStyle = PAPER;
  if (E.cat === "impact") {
    ctx.beginPath();
    for (let i = 0; i < 16; i++) { const r = i % 2 ? 2.6 : 7, a = i * Math.PI / 8 - Math.PI / 2; ctx.lineTo(Math.cos(a) * r, Math.sin(a) * r); }
    ctx.closePath(); ctx.fillStyle = "#f1d9b0"; ctx.fill(); ctx.stroke();
  } else if (E.cat === "extinction") {
    ctx.beginPath(); ctx.arc(0, 0, 5.5, 0, 7); ctx.fillStyle = INK; ctx.fill();
    ctx.strokeStyle = PAPER; ctx.lineWidth = 1.4; ctx.beginPath(); ctx.moveTo(-2.6, -2.6); ctx.lineTo(2.6, 2.6); ctx.moveTo(2.6, -2.6); ctx.lineTo(-2.6, 2.6); ctx.stroke();
  } else {
    ctx.beginPath(); ctx.moveTo(0, -5.5); ctx.lineTo(5, 0); ctx.lineTo(0, 5.5); ctx.lineTo(-5, 0); ctx.closePath();
    ctx.fillStyle = (CAT[E.cat] || CAT.tectonic)[1]; ctx.fill(); ctx.strokeStyle = PAPER; ctx.lineWidth = 1.2; ctx.stroke();
  }
  ctx.restore();
}
function drawFlashes(now) {
  if (!flashes.length) return;
  const keep = [];
  for (const F of flashes) {
    const age = (now - F.start) / 1000;
    if (age > F.dur) continue;
    keep.push(F);
    let v = null;
    if (F.kind === "lip") { const m = F.ref.main; const q = m && Q(m.pid); v = q ? rot(q, m.v) : null; }
    else if (F.kind === "event" && F.ref.v) { const q = F.ref.pid != null ? Q(F.ref.pid) : null; v = q ? rot(q, F.ref.v) : null; }
    if (!v) continue;
    const pt = projectV(v); if (!pt) continue;
    const col = F.kind === "lip" ? "192,57,159" : "38,34,30";
    for (let r = 0; r < 3; r++) {
      const ph = (age * 0.9 + r / 3) % 1, rad = 6 + ph * 34, al = (1 - ph) * (1 - age / F.dur) * 0.9;
      ctx.beginPath(); ctx.arc(pt[0], pt[1], rad, 0, 7); ctx.strokeStyle = `rgba(${col},${al.toFixed(3)})`; ctx.lineWidth = 2; ctx.stroke();
    }
  }
  flashes = keep;
}
function collectNameLabels(t, k, T, labels) {
  // supercontinents: centroid of member blocks
  for (const S of SUPERS) {
    if (t > S.win[0] || t < S.win[1]) continue;
    let acc = [0, 0, 0], n = 0;
    for (const id of S.members) { const B = BLOCK_BY_ID[id]; const q = B && Q(B.pid); if (!q) continue; const v = rot(q, B.v); acc[0] += v[0]; acc[1] += v[1]; acc[2] += v[2]; n++; }
    if (n < 2) continue;
    const pt = projectV(norm(acc)); if (!pt) continue;
    labels.push({ x: pt[0], y: pt[1], txt: S.zh, font: "600 17px " + SERIF, color: "rgba(38,34,30,.82)", pri: 100, spacing: 2 });
  }
  for (const B of BLOCKS) {
    const nm = B.names.find((w) => t <= w[0] && t >= w[1]); if (!nm) continue;
    const q = Q(B.pid); if (!q) continue;
    const pt = projectV(rot(q, B.v)); if (!pt) continue;
    labels.push({ x: pt[0], y: pt[1], txt: nm[2], font: "600 12.5px " + SANS, color: "#4f412c", pri: 80 });
  }
  // plate names (ocean and large plates) from the nearest snapshot, moved to time t
  for (const P of TOPO.plates[k]) {
    if (!P[3] || !P[1] || P[2] < 12) continue;
    const q = stageRot(P[0], T, t); if (!q) continue;
    const pt = projectV(rot(q, xyzOf(P[3][0], P[3][1]))); if (!pt) continue;
    labels.push({ x: pt[0], y: pt[1], txt: plateName(P[1]), font: "italic 500 11px " + SANS, color: "rgba(28,58,78,.8)", pri: 20 + Math.min(15, P[2] / 10) });
  }
}
function placeLabels(labels) {
  labels.sort((a, b) => b.pri - a.pri);
  const boxes = [];
  ctx.textBaseline = "middle";
  for (const L of labels) {
    const w = measure(L.txt, L.font) + (L.spacing ? L.spacing * L.txt.length : 0), h = parseFloat(L.font.match(/(\d+(\.\d+)?)px/)[1]) + 4;
    const x0 = L.align === "left" ? L.x : L.x - w / 2, y0 = L.y - h / 2;
    if (x0 < 2 || x0 + w > W - 2 || y0 < 2 || y0 + h > H - 2) continue;
    if (boxes.some((b) => x0 < b[2] && x0 + w > b[0] && y0 < b[3] && y0 + h > b[1])) continue;
    boxes.push([x0 - 3, y0 - 1, x0 + w + 3, y0 + h + 1]);
    ctx.font = L.font;
    if (L.spacing && "letterSpacing" in ctx) ctx.letterSpacing = L.spacing + "px";
    ctx.textAlign = "left";
    ctx.lineJoin = "round"; ctx.strokeStyle = "rgba(243,238,228,.85)"; ctx.lineWidth = 3.2; ctx.strokeText(L.txt, x0, L.y);
    ctx.fillStyle = L.color; ctx.fillText(L.txt, x0, L.y);
    if ("letterSpacing" in ctx) ctx.letterSpacing = "0px";
  }
}

// ------------------------------------------------------------------ animation loop
let lastFrame = performance.now();
function setTime(t, opts = {}) {
  const old = state.t;
  t = Math.max(0, Math.min(1800, t));
  if (t === old && !opts.force) return;
  // eruptions / events crossed while moving forward in small steps trigger a flash
  if (!REDUCE && t < old && old - t <= 15) {
    for (const Lp of LIPS) if (Lp.age <= old && Lp.age > t) { flashes.push({ kind: "lip", ref: Lp, start: performance.now(), dur: 2.6 }); announce(`${fmtMa(Lp.age)} Ma · ${Lp.zh}开始喷发`); }
    for (const E of EVENTS) if (E.age <= old && E.age > t) { if (E.v) flashes.push({ kind: "event", ref: E, start: performance.now(), dur: 2.2 }); announce(`${fmtMa(E.age)} Ma · ${E.zh}`); }
  }
  state.t = t;
  invalidate();
  scheduleUI();
}
function tick(now) {
  const dt = Math.min(0.1, (now - lastFrame) / 1000); lastFrame = now;
  if (state.playing) {
    const nt = state.t - state.speed * dt;
    if (nt <= 0) { setTime(0); setPlaying(false); } else setTime(nt);
  }
  if (needs || flashes.length) { needs = false; render(now); }
  requestAnimationFrame(tick);
}
function setPlaying(p) {
  state.playing = p;
  invalidate();                         // redraw the age raster at full resolution when playback stops
  const b = $("#play");
  b.setAttribute("aria-label", p ? "暂停" : "播放");
  $("#playIcon").innerHTML = p ? '<path d="M5 4h3.5v12H5zM11.5 4H15v12h-3.5z" fill="currentColor"/>' : '<path d="M6 4l11 6-11 6z" fill="currentColor"/>';
  if (p && state.t <= 0) setTime(1800);
}
let bannerTimer = null;
function announce(text) {
  const tip = $("#frameNote");
  tip.textContent = text;
  tip.style.fontWeight = "600";
  clearTimeout(bannerTimer);
  bannerTimer = setTimeout(() => { tip.style.fontWeight = ""; updateFrameNote(); }, 3000);
}

// ------------------------------------------------------------------ interaction on the map
let drag = null; const pointers = new Map();
cv.addEventListener("pointerdown", (e) => {
  cv.setPointerCapture(e.pointerId);
  pointers.set(e.pointerId, [e.offsetX, e.offsetY]);
  if (pointers.size === 1) drag = { x: e.offsetX, y: e.offsetY, x0: e.offsetX, y0: e.offsetY, lon: state.view.lon, lat: state.view.lat, tx: state.view.tx, ty: state.view.ty, moved: false };
  else if (pointers.size === 2) { const [a, b] = [...pointers.values()]; drag = { pinch: Math.hypot(a[0] - b[0], a[1] - b[1]), k: state.view.k }; }
});
cv.addEventListener("pointermove", (e) => {
  if (pointers.has(e.pointerId)) pointers.set(e.pointerId, [e.offsetX, e.offsetY]);
  if (drag && drag.pinch && pointers.size === 2) {
    const [a, b] = [...pointers.values()];
    setZoom(drag.k * Math.hypot(a[0] - b[0], a[1] - b[1]) / drag.pinch); return;
  }
  if (drag && pointers.size === 1 && !drag.pinch) {
    const dx = e.offsetX - drag.x0, dy = e.offsetY - drag.y0;
    if (Math.hypot(dx, dy) > 3) { drag.moved = true; cv.classList.add("dragging"); }
    if (drag.moved) {
      const s = proj.scale();
      if (state.proj === "globe") {
        state.view.lon = drag.lon - dx / s * R2D;
        state.view.lat = Math.max(-89, Math.min(89, drag.lat + dy / s * R2D));
      } else {
        state.view.lon = drag.lon - dx / s * R2D * 0.9;
        state.view.ty = state.view.k > 1 ? drag.ty + dy : 0;
      }
      makeProjection(); invalidate(); hideTip();
    }
    return;
  }
  hover(e.offsetX, e.offsetY);
});
function endPointer(e) {
  const wasDrag = drag; pointers.delete(e.pointerId);
  if (pointers.size === 0) {
    cv.classList.remove("dragging");
    if (wasDrag && !wasDrag.moved && !wasDrag.pinch && e.type === "pointerup") clickAt(e.offsetX, e.offsetY);
    drag = null;
    if (wasDrag && (wasDrag.moved || wasDrag.pinch)) invalidate();
  }
}
cv.addEventListener("pointerup", endPointer);
cv.addEventListener("pointercancel", endPointer);
cv.addEventListener("pointerleave", () => { if (!drag) hideTip(); });
cv.addEventListener("wheel", (e) => { e.preventDefault(); setZoom(state.view.k * Math.exp(-e.deltaY * 0.0015)); }, { passive: false });
function setZoom(k) { state.view.k = Math.max(0.8, Math.min(8, k)); if (state.view.k <= 1) state.view.ty = 0; makeProjection(); invalidate(); }
$("#zoomIn").onclick = () => setZoom(state.view.k * 1.4);
$("#zoomOut").onclick = () => setZoom(state.view.k / 1.4);
$("#zoomReset").onclick = () => { state.view.k = 1; state.view.tx = state.view.ty = 0; makeProjection(); invalidate(); };

const HIT_PENALTY = { seed: 6 };        // a plume marker wins over the newest seamount drawn on top of it
function nearestHit(x, y) {
  let best = null, bd = 1e9;
  for (const h of hits) {
    const d = Math.hypot(h.x - x, h.y - y), e = d + (HIT_PENALTY[h.kind] || 0);
    if (d < h.r && e < bd) { bd = e; best = h; }
  }
  return best;
}
const tip = $("#tip");
function showTip(x, y, html) {
  tip.innerHTML = html; tip.classList.add("on");
  const r = stage.getBoundingClientRect(), w = tip.offsetWidth, h = tip.offsetHeight;
  tip.style.left = Math.min(r.width - w - 8, x + 14) + "px"; tip.style.top = Math.max(8, Math.min(r.height - h - 8, y - h - 10)) + "px";
}
function hideTip() { tip.classList.remove("on"); }
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
function hover(x, y) {
  const h = nearestHit(x, y);
  if (!h) { hideTip(); cv.style.cursor = ""; return; }
  cv.style.cursor = "pointer";
  const t = state.t;
  if (h.kind === "plume") showTip(x, y, `<b>${esc(h.ref.zh)}热点</b> <span class="sub">${esc(h.ref.en)}</span><br>活动始于约 ${h.ref.start} Ma`);
  else if (h.kind === "lip") showTip(x, y, `<b>${esc(h.ref.zh)}</b><br><span class="sub">${fmtMa(h.ref.age)} Ma 喷发 · 已过 ${fmtMa(h.ref.age - t)} 百万年</span>`);
  else if (h.kind === "event") showTip(x, y, `<b>${esc(h.ref.zh)}</b><br><span class="sub">${fmtMa(h.ref.age)} Ma · ${esc((CAT[h.ref.cat] || CAT.tectonic)[0])}</span>`);
  else if (h.kind === "seed") {
    const P = PLUMES[h.ref.pi], age = h.ref.birth - t;
    showTip(x, y, `<b>${esc(P.zh)}热点 · 模型海山</b><br><span class="sub">形成于 ${h.ref.birth} Ma，${age < 0.05 ? "刚刚形成" : `此时已存在 ${fmtMa(age)} 百万年`}</span>`);
  }
}
function invertScreen(x, y) {           // screen -> unit vector in current frame, or null
  const ll = proj.invert([x, y]);
  if (!ll || !isFinite(ll[0])) return null;
  const v = xyzOf(ll[1], ll[0]);
  if (state.proj === "globe" && dot(v, viewC) < 0) return null;
  if (state.proj === "map") { const p = proj(ll); if (!p || Math.hypot(p[0] - x, p[1] - y) > 1) return null; }
  return v;
}
function clickAt(x, y) {
  const h = nearestHit(x, y);
  if (h && h.kind !== "seed") { select(h.kind, h.ref); return; }
  if (h && h.kind === "seed") { select("plume", PLUMES[h.ref.pi]); return; }
  for (const [Lp, path] of lipPaths) if (ctx.isPointInPath(path, x * dpr, y * dpr)) { select("lip", Lp); return; }
  const v = invertScreen(x, y);
  if (!v) { select(null); return; }
  select("point", { v, x, y });
}
function select(kind, ref) {
  state.sel = kind ? { kind, ref } : null;
  renderSelCard(); invalidate();
  if (kind && matchMedia("(max-width: 900px)").matches) { showTab("now"); }
}

// ------------------------------------------------------------------ info cards
function el(tag, attrs, ...kids) {
  const e = document.createElement(tag);
  if (attrs) for (const [k, v] of Object.entries(attrs)) { if (k === "class") e.className = v; else if (k.startsWith("on")) e.addEventListener(k.slice(2), v); else e.setAttribute(k, v); }
  for (const c of kids.flat()) if (c != null && c !== false) e.append(c.nodeType ? c : document.createTextNode(String(c)));
  return e;
}
function kv(pairs) { return el("dl", { class: "kv" }, pairs.filter((p) => p[1] != null && p[1] !== "").flatMap(([a, b]) => [el("dt", null, a), el("dd", null, b)])); }
function fmtMa(t) { return t >= 1000 ? t.toFixed(0) : t >= 100 ? t.toFixed(1).replace(/\.0$/, "") : t >= 10 ? t.toFixed(1) : t.toFixed(2); }
function distToLLSVP(v0) {                 // v0 in mantle frame -> [km to the outline, inside?]
  let best = 1e9, inside = false;
  for (const P of LLSVP_POLYS) {
    for (const r of P.rings) {
      const n = r.length / 3;
      for (let i = 0; i < n; i++) {
        const a = [r[3 * i], r[3 * i + 1], r[3 * i + 2]], b = [r[3 * ((i + 1) % n)], r[3 * ((i + 1) % n) + 1], r[3 * ((i + 1) % n) + 2]];
        best = Math.min(best, segDistKm(v0, a, b));
      }
    }
    const ll = toLonLat(v0);
    if (d3.geoContains({ type: "Polygon", coordinates: P.rings.map((r) => { const o = []; for (let i = 0; i < r.length; i += 3) o.push(toLonLat([r[i], r[i + 1], r[i + 2]])); o.push(o[0]); return o; }) }, ll)) inside = true;
  }
  return [best, inside];
}
function segDistKm(p, a, b) {               // great-circle distance from p to arc ab
  const n = norm([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]);
  const s = dot(p, n), proj = norm([p[0] - n[0] * s, p[1] - n[1] * s, p[2] - n[2] * s]);
  const ab = Math.acos(clamp1(dot(a, b))), ap = Math.acos(clamp1(dot(a, proj))), pb = Math.acos(clamp1(dot(proj, b)));
  if (Math.abs(ap + pb - ab) < 1e-6) return Math.asin(Math.min(1, Math.abs(s))) * 6371;
  return Math.min(gcDistKm(p, a), gcDistKm(p, b));
}
function lipEruptionContext(Lp) {        // position at eruption in the mantle frame
  const m = Lp.main; if (!m) return null;
  const q = RM.absolute0(m.pid, Lp.age); if (!q) return null;
  const v0 = rot(q, m.v);
  const out = { v0, ll: toLonLat(v0) };
  if (Lp.plume && PLUME_BY_ID[Lp.plume]) out.plumeKm = gcDistKm(v0, PLUME_BY_ID[Lp.plume].v);
  [out.llsvpKm, out.inside] = distToLLSVP(v0);
  return out;
}
function jumpButton(label, t) { return el("button", { class: "step", type: "button", onclick: () => { setPlaying(false); setTime(t); } }, label); }
function renderSelCard() {
  const box = $("#selCard"); box.textContent = "";
  const S = state.sel; if (!S) return;
  const close = el("button", { class: "close-x", type: "button", "aria-label": "关闭", onclick: () => select(null) }, "×");
  let card;
  if (S.kind === "lip") {
    const L = S.ref, ctxE = lipEruptionContext(L);
    const types = (L.type || "").split("+").map((x) => LIPTYPE[x] || x).join("、");
    const env = L.env && EVENT_BY_ID[L.env];
    card = el("div", { class: "card sel" }, close, el("h4", null, L.zh), el("div", { class: "en" }, L.en),
      kv([["类型", types], ["主喷发起始", fmtMa(L.age) + " Ma"], ["活动时段", L.range ? `${fmtMa(L.range[0])}–${fmtMa(L.range[1])} Ma` : null],
        ["面积（文献）", L.area ? `约 ${L.area} 百万 km²` : null], ["体积（文献）", L.vol ? `约 ${L.vol} 百万 km³` : null],
        ["关联地幔柱", L.plume && PLUME_BY_ID[L.plume] ? PLUME_BY_ID[L.plume].zh + "热点" : null], ["关联环境事件", env ? env.zh : null]]),
      el("p", null, L.note),
      ctxE ? el("p", { class: "small muted" }, `喷发时位置（本模型地幔参考系）：${ctxE.ll[1].toFixed(1)}°, ${ctxE.ll[0].toFixed(1)}°。` +
        (ctxE.plumeKm != null ? `距${PLUME_BY_ID[L.plume].zh}热点今位置 ${Math.round(ctxE.plumeKm)} km。` : "") +
        `距 LLSVP 边缘 ${Math.round(ctxE.llsvpKm)} km（${ctxE.inside ? "位于其上方" : "位于其外"}）。`) : null,
      el("div", { class: "refs" }, "文献：" + L.refs),
      el("div", { class: "chips" }, jumpButton(`跳到 ${fmtMa(L.age)} Ma`, L.age), env ? jumpButton(`查看${env.zh}`, env.age) : null));
  } else if (S.kind === "plume") {
    const P = S.ref, lip = P.lip && LIP_BY_ID[P.lip];
    card = el("div", { class: "card sel" }, close, el("h4", null, P.zh + "热点"), el("div", { class: "en" }, P.en),
      kv([["现今位置", `${P.lat.toFixed(1)}°, ${P.lon.toFixed(1)}°`], ["活动起始", `约 ${P.start} Ma`], ["分类", PLUMECLS[P.cls]], ["海山链", P.chain], ["地幔柱头部", lip ? lip.zh : null]]),
      P.note ? el("p", null, P.note) : null,
      el("p", { class: "small muted" }, "图中橙色圆点为模型海山：从起始年龄起每 200 万年在固定热点位置生成一个（含两侧各约 110 km 的平行点），随板块漂移，进入俯冲带后消失。与实测海山链（褐色多边形）的差异反映参考系不确定性与地幔柱自身漂移（如夏威夷柱在 80–47 Ma 向南漂移，Tarduno et al. 2003）。"),
      el("div", { class: "chips" }, jumpButton(`跳到 ${P.start} Ma`, P.start)));
  } else if (S.kind === "event") {
    const E = S.ref, lip = E.lip && LIP_BY_ID[E.lip];
    card = el("div", { class: "card sel" }, close, el("h4", null, E.zh),
      kv([["时间", E.end != null ? `${fmtMa(E.age)}–${fmtMa(E.end)} Ma` : `${fmtMa(E.age)} Ma`], ["类别", (CAT[E.cat] || CAT.tectonic)[0]],
        ["地点（现今）", E.loc ? `${E.loc[0].toFixed(1)}°, ${E.loc[1].toFixed(1)}°` : null], ["相关大火成岩省", lip ? lip.zh : null]]),
      el("p", null, E.text), el("div", { class: "refs" }, "文献：" + E.refs),
      el("div", { class: "chips" }, jumpButton(`跳到 ${fmtMa(E.age)} Ma`, E.age), lip ? jumpButton(`查看${lip.zh}`, lip.age) : null));
  } else if (S.kind === "point") {
    card = pointCard(S.ref, close);
  }
  if (card) box.append(card);
}
function pointCard(ref, close) {
  const t = state.t, v = ref.v, k = stepIndex(t), T = STEPS[k];
  const qa = state.anchor === 0 ? [1, 0, 0, 0] : RM.absolute0(state.anchor, t);
  const v0 = qa ? rot(qa, v) : v;                       // mantle frame
  let gi = 0, bd = -2;
  for (let i = 0; i < GRID.length; i++) { const d = dot(GRID[i], v0); if (d > bd) { bd = d; gi = i; } }
  const pl = plateAtGrid(k)(gi);
  const ll = toLonLat(v), ll0 = toLonLat(v0);
  const age = ageAt(ll0[1], ll0[0], t);
  let speed = null;
  if (pl) { const pv = velocityAt(pl[0], v, t); if (pv) speed = pv[1]; }
  // continental block under the point (present-day name)
  let block = null;
  for (const f of CONT) {
    if (t > f.b || t < f.e) continue;
    const q = QV(f.pid); if (!q) continue;
    const path = new Path2D(); emitRings(path, projR.stream(pathSink(path)), f.rings, q);
    if (ctx.isPointInPath(path, ref.x * dpr, ref.y * dpr)) { block = f; break; }
  }
  return el("div", { class: "card sel" }, close, el("h4", null, pl ? plateName(pl[1] || "") || `板块 ${pl[0]}` : "未识别板块"),
    pl && pl[1] ? el("div", { class: "en" }, PLATE_ZH[pl[1]] ? pl[1] : "板块模型中的原名（小型或过渡板块，未译）") : null,
    kv([["坐标（当前参考系）", `${ll[1].toFixed(1)}°, ${ll[0].toFixed(1)}°`], ["板块编号", pl ? String(pl[0]) : null],
      ["板块面积", pl ? `${pl[2]} 百万 km²（${T} Ma 快照）` : null],
      ["运动速度", speed != null ? `${speed.toFixed(1)} cm/年（相对${frameLabel()}）` : null],
      ["洋壳年龄", age >= 0 && !block ? `约 ${Math.round(age)} 百万年` : null], ["大陆块体（模型原名）", block ? block.name : null]]),
    el("p", { class: "small muted" }, "板块归属取自最近时间快照上间距约 5° 的网格点，靠近边界处可能不准确。"));
}

// ------------------------------------------------------------------ side panel: now / feed
function unitsAt(t) {
  // a boundary age belongs to the younger unit (e.g. 66.0 Ma = base of the Paleogene)
  const pick = (rank) => UNITS.find((u) => u.rank === rank && t <= u.b + 1e-9 && (t > u.e + 1e-9 || (u.e === 0 && t <= 1e-9)));
  return ["Eon", "Era", "Period", "Epoch"].map(pick).filter(Boolean);
}
let uiPending = false, lastUIKey = "";
function scheduleUI() { if (!uiPending) { uiPending = true; requestAnimationFrame(() => { uiPending = false; updateUI(); }); } }
function updateUI() {
  const t = state.t;
  $("#maText").innerHTML = `${fmtMa(t)}<small>Ma</small>`;
  const us = unitsAt(t);
  $("#unitText").textContent = us.map((u) => u.zh).join(" · ") + (t === 0 ? " · 现今" : "");
  const tl = $("#timeline"); tl.setAttribute("aria-valuenow", t.toFixed(1)); tl.setAttribute("aria-valuetext", `${fmtMa(t)} 百万年前，${us.map((u) => u.zh).join("，")}`);
  drawTimeline();
  drawCharts();
  const key = Math.round(t * 2) + "|" + (state.sel ? 1 : 0);
  if (key === lastUIKey) return;
  lastUIKey = key;
  const chips = $("#unitChips"); chips.textContent = "";
  for (const u of us) chips.append(el("span", { class: "chip" }, el("i", { style: `background:${u.c}` }), `${u.zh} `, el("span", { class: "muted small" }, `${u.en} · ${fmtMa(u.b)}–${fmtMa(u.e)} Ma`)));
  renderActive(t);
  renderFeed(t);
  if (state.sel && state.sel.kind === "point") renderSelCard();
}
function renderActive(t) {
  const box = $("#activeList"); box.textContent = "";
  const items = [];
  for (const S of SUPERS) if (t <= S.win[0] && t >= S.win[1]) items.push(["super", S.zh, `${S.win[0]}–${S.win[1]} Ma（标注时段）`, null]);
  for (const L of LIPS) if (t <= L.age && t >= L.activeEnd) items.push(["lip", L.zh, `大火成岩省喷发 · ${fmtMa(L.age)} Ma 起`, () => select("lip", L)]);
  for (const E of EVENTS) if (E.end != null && t <= E.age && t >= E.end) items.push(["event", E.zh, `${fmtMa(E.age)}–${fmtMa(E.end)} Ma`, () => select("event", E)]);
  const nP = PLUMES.filter((p) => t <= p.start).length;
  if (nP) items.push(["plume", `${nP} 个现今热点已在活动`, "模型假定热点在地幔参考系中固定", () => showTab("layers")]);
  const st = TOPO.stats[stepIndex(t)];
  items.push(["stat", `洋中脊 ${(st[1] / 1e4).toFixed(1)} 万 km · 俯冲带 ${(st[2] / 1e4).toFixed(1)} 万 km`, `洋壳生成 ${st[5].toFixed(2)} km²/年（${st[0]} Ma 快照）`, () => showTab("stats")]);
  const ul = el("ul", { class: "feed" });
  for (const [kind, a, b, fn] of items) {
    const color = kind === "lip" ? "#9a2f86" : kind === "plume" ? "#d0661c" : kind === "super" ? "#8a7a5c" : kind === "event" ? "#2e6c98" : "#c4402b";
    const inner = [el("span", { class: "age" }, el("span", { class: "dot", style: `background:${color}` })), el("span", null, el("span", { class: "nm" }, a), el("br"), el("span", { class: "muted small" }, b))];
    ul.append(el("li", null, fn ? el("button", { type: "button", onclick: fn }, ...inner) : el("div", { style: "display:grid;grid-template-columns:62px 1fr;gap:8px;padding:8px 2px" }, ...inner)));
  }
  box.append(ul);
}
let feedBuilt = false, feedItems = [];
function renderFeed(t) {
  const ul = $("#feed");
  if (!feedBuilt) {
    feedBuilt = true;
    const all = [...EVENTS.map((e) => ({ kind: "event", ref: e, age: e.age, zh: e.zh, cat: (CAT[e.cat] || CAT.tectonic)[0], color: (CAT[e.cat] || CAT.tectonic)[1] })),
      ...LIPS.map((l) => ({ kind: "lip", ref: l, age: l.age, zh: l.zh, cat: "大火成岩省", color: "#9a2f86" }))].sort((a, b) => b.age - a.age);
    for (const it of all) {
      const li = el("li", null, el("button", { type: "button", onclick: () => { setPlaying(false); setTime(it.age); select(it.kind, it.ref); } },
        el("span", { class: "age" }, fmtMa(it.age) + " Ma"),
        el("span", null, el("span", { class: "dot", style: `background:${it.color}` }), el("span", { class: "nm" }, it.zh), el("span", { class: "ct" }, it.cat))));
      ul.append(li); feedItems.push([it, li]);
    }
  }
  let lastPast = null;
  for (const [it, li] of feedItems) {
    const past = it.age >= t - 1e-9;
    li.classList.toggle("future", !past);
    li.classList.toggle("now", past && it.age - t < 3);
    if (past) lastPast = li;
  }
  if (state.playing && lastPast && !feedHover) {
    const panel = $("#p-now");
    if (!panel.hidden && panel.scrollHeight > panel.clientHeight) {
      const top = lastPast.offsetTop - panel.clientHeight * 0.6;
      panel.scrollTop += (top - panel.scrollTop) * 0.25;
    }
  }
}
let feedHover = false;
$("#p-now").addEventListener("pointerenter", () => feedHover = true);
$("#p-now").addEventListener("pointerleave", () => feedHover = false);

// ------------------------------------------------------------------ timeline ribbon
const PH = 538.8, FR = 0.3;              // Proterozoic part takes 30 % of the width
const tx2f = (t) => (t >= PH ? FR * (1800 - t) / (1800 - PH) : FR + (1 - FR) * (PH - t) / PH);
const f2t = (f) => (f <= FR ? 1800 - f / FR * (1800 - PH) : PH - (f - FR) / (1 - FR) * PH);
const tlc = $("#timeline"), tctx = tlc.getContext("2d");
let tlW = 600, tlH = 76;
const TL_MARKS = [...EVENTS.map((e) => ({ age: e.age, kind: e.cat === "extinction" ? "ext" : "ev", ref: e })), ...LIPS.map((l) => ({ age: l.age, kind: "lip", ref: l }))];
function drawTimeline() {
  const r = tlc.getBoundingClientRect(); const d = Math.min(2, devicePixelRatio || 1);
  if (Math.round(r.width * d) !== tlc.width || Math.round(r.height * d) !== tlc.height) { tlc.width = Math.round(r.width * d); tlc.height = Math.round(r.height * d); }
  tlW = r.width; tlH = r.height;
  const c = tctx; c.setTransform(d, 0, 0, d, 0, 0); c.clearRect(0, 0, tlW, tlH);
  const X = (t) => 1 + tx2f(t) * (tlW - 2);
  const yE = 18, hEra = 15, yP = yE + hEra + 1, hP = 20, yT = yP + hP + 2;
  const fontS = "11px " + SANS;
  c.font = fontS; c.textBaseline = "middle"; c.textAlign = "center";
  for (const [rank, y, h] of [["Era", yE, hEra], ["Period", yP, hP]]) {
    for (const u of UNITS) {
      if (u.rank !== rank) continue;
      const b = Math.min(1800, u.b), x0 = X(b), x1 = X(u.e);
      if (x1 <= x0) continue;
      c.fillStyle = u.c; c.fillRect(x0, y, x1 - x0, h);
      c.fillStyle = "rgba(243,238,228,.9)"; c.fillRect(x1 - 0.5, y, 1, h);
      const name = rank === "Period" ? u.zh.replace(/纪$/, "") : u.zh;
      if (measure(name, fontS) + 6 < x1 - x0) { c.fillStyle = "rgba(30,26,22,.85)"; c.fillText(name, (x0 + x1) / 2, y + h / 2 + 0.5); }
    }
  }
  // ticks
  c.fillStyle = "#857c71"; c.textAlign = "center";
  // tick labels: keep only those at least ~34 px apart
  let lastX = -1e9;
  for (const tk of [1800, 1600, 1400, 1200, 1000, 800, 600, 500, 400, 300, 200, 100, 0]) {
    const x = X(tk), lx = Math.min(tlW - 12, Math.max(12, x));
    if (lx - lastX < 34 && tk !== 0) continue;
    if (tk === 0 && lx - lastX < 34) continue;
    c.fillRect(x - 0.5, yT, 1, 4); c.fillText(String(tk), lx, yT + 11); lastX = lx;
  }
  c.fillStyle = "#26221e"; c.fillRect(X(PH) - 0.75, yE - 3, 1.5, hEra + hP + 6);
  // event marks
  for (const m of TL_MARKS) {
    const x = X(m.age);
    if (m.kind === "lip") { c.fillStyle = "#9a2f86"; c.beginPath(); c.moveTo(x, 13); c.lineTo(x - 3.2, 6.5); c.lineTo(x + 3.2, 6.5); c.closePath(); c.fill(); }
    else if (m.kind === "ext") { c.fillStyle = "#26221e"; c.fillRect(x - 1, 1, 2, 14); }
    else { c.fillStyle = (CAT[m.ref.cat] || CAT.tectonic)[1]; c.beginPath(); c.arc(x, 4.5, 2.2, 0, 7); c.fill(); }
  }
  // cursor
  const x = X(state.t);
  c.fillStyle = "rgba(38,34,30,.12)"; c.fillRect(X(Math.min(1800, state.t)), yE, X(0) - x, hEra + hP);
  c.fillStyle = "#26221e"; c.fillRect(x - 1, 0, 2, yT + 2);
  c.beginPath(); c.arc(x, yT + 1, 4.5, 0, 7); c.fill(); c.strokeStyle = PAPER; c.lineWidth = 2; c.stroke();
}
function tlTime(e) { const r = tlc.getBoundingClientRect(); return f2t(Math.max(0, Math.min(1, (e.clientX - r.left - 1) / (r.width - 2)))); }
function tlMarkAt(e) {
  const r = tlc.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
  if (y > 17) return null;
  let best = null, bd = 6;
  for (const m of TL_MARKS) { const d = Math.abs(1 + tx2f(m.age) * (r.width - 2) - x); if (d < bd) { bd = d; best = m; } }
  return best;
}
let tlDrag = false;
tlc.addEventListener("pointerdown", (e) => {
  tlc.setPointerCapture(e.pointerId);
  const m = tlMarkAt(e);
  if (m) { setPlaying(false); setTime(m.age); select(m.kind === "lip" ? "lip" : "event", m.ref); return; }
  tlDrag = true; setTime(snapTime(tlTime(e)));
});
tlc.addEventListener("pointermove", (e) => {
  if (tlDrag) { setTime(snapTime(tlTime(e))); return; }
  const m = tlMarkAt(e), hint = $("#tlHint");
  if (m) { tlc.style.cursor = "pointer"; hint.textContent = `${fmtMa(m.age)} Ma · ${m.ref.zh}`; }
  else { tlc.style.cursor = ""; const t = tlTime(e), u = unitsAt(t); hint.textContent = `${fmtMa(t)} Ma · ${u.slice(1).map((x) => x.zh).join(" · ")}`; }
});
tlc.addEventListener("pointerup", () => tlDrag = false);
tlc.addEventListener("pointercancel", () => tlDrag = false);
function snapTime(t) { return t >= 100 ? Math.round(t) : Math.round(t * 2) / 2; }
tlc.addEventListener("keydown", (e) => {
  const big = e.shiftKey ? 10 : 1;
  if (e.key === "ArrowLeft" || e.key === "ArrowDown") { setTime(state.t + big); e.preventDefault(); }
  else if (e.key === "ArrowRight" || e.key === "ArrowUp") { setTime(state.t - big); e.preventDefault(); }
  else if (e.key === "Home") { setTime(1800); e.preventDefault(); }
  else if (e.key === "End") { setTime(0); e.preventDefault(); }
  else if (e.key === "PageUp") { setTime(state.t + 50); e.preventDefault(); }
  else if (e.key === "PageDown") { setTime(state.t - 50); e.preventDefault(); }
});
document.addEventListener("keydown", (e) => {
  if (e.target.closest && e.target.closest("button, select, input, textarea, summary")) return;
  if (e.key === " ") { setPlaying(!state.playing); e.preventDefault(); }
  else if (e.target === document.body && (e.key === "ArrowLeft" || e.key === "ArrowRight")) {
    setTime(state.t + (e.key === "ArrowLeft" ? 1 : -1) * (e.shiftKey ? 10 : 1)); e.preventDefault();
  }
});
$("#play").onclick = () => setPlaying(!state.playing);
for (const b of document.querySelectorAll(".step[data-step]")) b.onclick = () => { setPlaying(false); setTime(state.t + Number(b.dataset.step)); };
$("#speed").onchange = (e) => { state.speed = Number(e.target.value); };

// ------------------------------------------------------------------ stats charts (small multiples, single series each)
const CHARTS = [
  { key: 1, title: "洋中脊总长度", unit: "万 km", f: (r) => r[1] / 1e4, color: "#c4402b", group: "len" },
  { key: 2, title: "俯冲带总长度", unit: "万 km", f: (r) => r[2] / 1e4, color: "#26221e", group: "len" },
  { key: 5, title: "洋中脊洋壳生成速率", unit: "km²/年", f: (r) => r[5], color: "#c4402b", group: "rate" },
  { key: 6, title: "俯冲带洋壳消减速率", unit: "km²/年", f: (r) => r[6], color: "#26221e", group: "rate" }
];
const GROUP_MAX = { len: Math.ceil(Math.max(...TOPO.stats.map((r) => Math.max(r[1], r[2]))) / 2e4) * 2, rate: Math.ceil(Math.max(...TOPO.stats.map((r) => Math.max(r[5], r[6])))) };
let chartHoverT = null;
function buildCharts() {
  const box = $("#charts");
  for (const C of CHARTS) {
    C.val = el("span", { class: "v" });
    C.cv = el("canvas", { role: "img", "aria-label": `${C.title}随时间变化，单位${C.unit}` });
    box.append(el("div", { class: "mini" }, el("div", { class: "mini-head" }, el("span", { class: "t" }, `${C.title}（${C.unit}）`), C.val), C.cv));
    C.cv.addEventListener("pointermove", (e) => { chartHoverT = chartTime(e, C.cv); drawCharts(); });
    C.cv.addEventListener("pointerleave", () => { chartHoverT = null; drawCharts(); });
    C.cv.addEventListener("click", (e) => { setPlaying(false); setTime(snapTime(chartTime(e, C.cv))); });
  }
  const ax = el("div", { class: "axis-x" });
  for (const t of [1800, 1000, 538.8, 251.9, 66, 0]) ax.append(el("span", { style: `left:${(tx2f(t) * 100).toFixed(2)}%` }, String(Math.round(t))));
  box.append(ax, el("p", { class: "muted small" }, "横轴为百万年前（Ma），与时间轴采用相同的分段比例：显生宙开始（538.8 Ma）之前压缩显示；刻度 252、66 Ma 为二叠–三叠纪和白垩–古近纪界线。"));
  // table view
  const rows = [];
  for (const t of [0, 25, 50, 75, 100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 700, 800, 900, 1000, 1200, 1400, 1600, 1800]) {
    const r = TOPO.stats[stepIndex(t)];
    rows.push(el("tr", null, el("td", null, String(r[0])), el("td", null, (r[1] / 1e4).toFixed(2)), el("td", null, (r[2] / 1e4).toFixed(2)), el("td", null, r[5].toFixed(2)), el("td", null, r[6].toFixed(2))));
  }
  $("#statTable").append(el("table", { class: "data" }, el("thead", null, el("tr", null, el("th", null, "Ma"), el("th", null, "洋中脊 万km"), el("th", null, "俯冲带 万km"), el("th", null, "生成 km²/年"), el("th", null, "消减 km²/年"))), el("tbody", null, rows)));
}
function chartTime(e, c) { const r = c.getBoundingClientRect(); return f2t(Math.max(0, Math.min(1, (e.clientX - r.left - 4) / (r.width - 8)))); }
function drawCharts() {
  if ($("#p-stats").hidden) return;
  const tShow = chartHoverT ?? state.t, rowNow = TOPO.stats[stepIndex(tShow)];
  for (const C of CHARTS) {
    const c = C.cv, r = c.getBoundingClientRect(), d = Math.min(2, devicePixelRatio || 1);
    if (!r.width) continue;
    if (c.width !== Math.round(r.width * d)) { c.width = Math.round(r.width * d); c.height = Math.round(r.height * d); }
    const g = c.getContext("2d"); g.setTransform(d, 0, 0, d, 0, 0); g.clearRect(0, 0, r.width, r.height);
    const max = GROUP_MAX[C.group], pad = 4, h = r.height - 8;
    const X = (t) => pad + tx2f(t) * (r.width - 2 * pad), Y = (v) => 4 + h - v / max * h;
    g.fillStyle = "#e2d9c7"; g.fillRect(pad, Y(0), r.width - 2 * pad, 1); g.fillRect(pad, Y(max / 2), r.width - 2 * pad, 1);
    g.fillStyle = "#857c71"; g.font = "10px " + SANS; g.textBaseline = "bottom"; g.textAlign = "left";
    g.fillText(String(max / 2), pad + 1, Y(max / 2) - 1);
    g.beginPath();
    TOPO.stats.forEach((row, i) => { const x = X(row[0]), y = Y(C.f(row)); if (i) g.lineTo(x, y); else g.moveTo(x, y); });
    g.strokeStyle = C.color; g.lineWidth = 2; g.lineJoin = g.lineCap = "round"; g.stroke();
    g.fillStyle = "#26221e"; g.fillRect(X(PH) - 0.5, 4, 1, h);
    const x = X(tShow), y = Y(C.f(rowNow));
    g.fillStyle = "rgba(38,34,30,.5)"; g.fillRect(x - 0.5, 2, 1, h + 4);
    g.beginPath(); g.arc(x, y, 4, 0, 7); g.fillStyle = C.color; g.fill(); g.strokeStyle = PAPER; g.lineWidth = 2; g.stroke();
    C.val.textContent = `${C.f(rowNow).toFixed(2)} · ${rowNow[0]} Ma`;
  }
}

// ------------------------------------------------------------------ layers panel, tabs, frame
function legendSwatch(key) {
  const c = el("canvas", { class: "sw", width: 56, height: 32 }); const g = c.getContext("2d"); g.scale(2, 2);
  const L = (col, w, dash) => { g.setLineDash(dash || []); g.strokeStyle = col; g.lineWidth = w; g.beginPath(); g.moveTo(2, 8); g.lineTo(26, 8); g.stroke(); g.setLineDash([]); };
  if (key === "age") { const gr = g.createLinearGradient(0, 0, 28, 0); AGE_STOPS.forEach(([a, col]) => gr.addColorStop(a / 340, col)); g.fillStyle = gr; g.fillRect(1, 3, 26, 10); }
  else if (key === "cont") { g.fillStyle = "#e6d8b6"; g.fillRect(1, 3, 26, 10); }
  else if (key === "coast") { g.fillStyle = "#d8c49b"; g.fillRect(4, 4, 20, 8); g.strokeStyle = "rgba(126,103,62,.8)"; g.lineWidth = .6; g.strokeRect(4, 4, 20, 8); }
  else if (key === "bound") { L("#c4402b", 1.7); g.strokeStyle = "#1f1c1a"; g.lineWidth = 1.5; g.beginPath(); g.moveTo(2, 13); g.lineTo(26, 13); g.stroke(); g.fillStyle = "#1f1c1a"; for (let x = 6; x < 26; x += 7) { g.beginPath(); g.moveTo(x - 2.4, 13); g.lineTo(x, 9.3); g.lineTo(x + 2.4, 13); g.fill(); } g.lineWidth = 1.7; g.strokeStyle = "#c4402b"; g.beginPath(); g.moveTo(2, 4.5); g.lineTo(26, 4.5); g.stroke(); }
  else if (key === "vel") { L("rgba(30,26,24,.85)", 1.1); g.fillStyle = "rgba(30,26,24,.85)"; g.beginPath(); g.moveTo(27, 8); g.lineTo(22, 5.5); g.lineTo(22, 10.5); g.fill(); }
  else if (key === "lip") { g.fillStyle = "rgba(154,47,134,.66)"; g.fillRect(3, 3, 22, 10); g.strokeStyle = "rgba(98,28,84,.85)"; g.strokeRect(3, 3, 22, 10); }
  else if (key === "plume") { g.fillStyle = "rgba(232,116,40,.35)"; g.beginPath(); g.arc(14, 8, 7, 0, 7); g.fill(); g.fillStyle = PAPER; g.beginPath(); g.arc(14, 8, 4, 0, 7); g.fill(); g.strokeStyle = INK; g.lineWidth = 1.2; g.stroke(); g.fillStyle = "#d0661c"; g.beginPath(); g.arc(14, 8, 2, 0, 7); g.fill(); }
  else if (key === "track") { [[5, 236, 124, 38], [11, 214, 98, 30], [17, 170, 72, 26], [23, 118, 50, 22]].forEach(([x, r, gg, b]) => { g.fillStyle = `rgb(${r},${gg},${b})`; g.beginPath(); g.arc(x, 8, 2.2, 0, 7); g.fill(); }); }
  else if (key === "volc") { g.fillStyle = "rgba(92,66,46,.55)"; g.beginPath(); g.ellipse(9, 8, 5, 3, 0, 0, 7); g.ellipse(20, 8, 6, 4, 0, 0, 7); g.fill(); }
  else if (key === "llsvp") { g.fillStyle = hatchPatternFor(g); g.fillRect(2, 2, 24, 12); g.setLineDash([3, 2]); g.strokeStyle = "rgba(80,60,150,.9)"; g.strokeRect(2, 2, 24, 12); }
  else if (key === "events") { g.fillStyle = "#5c544b"; g.beginPath(); g.moveTo(8, 3); g.lineTo(12, 8); g.lineTo(8, 13); g.lineTo(4, 8); g.fill(); g.fillStyle = INK; g.beginPath(); g.arc(20, 8, 4.5, 0, 7); g.fill(); }
  else if (key === "labels") { g.fillStyle = "#4f412c"; g.font = "600 10px " + SANS; g.fillText("名称", 3, 12); }
  else if (key === "grat") { g.strokeStyle = "rgba(38,34,30,.35)"; g.lineWidth = .7; for (const x of [7, 14, 21]) { g.beginPath(); g.moveTo(x, 2); g.lineTo(x, 14); g.stroke(); } g.beginPath(); g.moveTo(2, 8); g.lineTo(26, 8); g.stroke(); }
  return c;
}
function hatchPatternFor(g) {
  const c = document.createElement("canvas"); c.width = c.height = 6;
  const h = c.getContext("2d"); h.strokeStyle = "rgba(106,85,176,.7)"; h.beginPath(); h.moveTo(-1, 7); h.lineTo(7, -1); h.stroke();
  return g.createPattern(c, "repeat");
}
function buildLayers() {
  const ul = $("#layerList");
  for (const [key, name, desc] of LAYERS) {
    const cb = el("input", { type: "checkbox" }); cb.checked = state.layers[key];
    cb.onchange = () => { state.layers[key] = cb.checked; if (key === "age") $("#ageLegend").hidden = !cb.checked; invalidate(); };
    ul.append(el("li", null, el("label", null, cb, legendSwatch(key), el("span", null, name, el("span", { class: "desc" }, desc)))));
  }
}
function showTab(name) {
  for (const b of document.querySelectorAll(".tabs button")) {
    const on = b.id === "t-" + name; b.setAttribute("aria-selected", on); $("#" + b.getAttribute("aria-controls")).hidden = !on;
  }
  if (name === "stats") requestAnimationFrame(drawCharts);
}
for (const b of document.querySelectorAll(".tabs button")) b.onclick = () => showTab(b.id.slice(2));
document.querySelector(".tabs").addEventListener("keydown", (e) => {
  const tabs = [...document.querySelectorAll(".tabs button")], i = tabs.indexOf(document.activeElement);
  if (i < 0) return;
  if (e.key === "ArrowRight" || e.key === "ArrowLeft") { const n = tabs[(i + (e.key === "ArrowRight" ? 1 : tabs.length - 1)) % tabs.length]; n.focus(); n.click(); e.preventDefault(); }
});
for (const b of document.querySelectorAll(".seg button")) b.onclick = () => {
  state.proj = b.dataset.proj; state.view.k = 1; state.view.tx = state.view.ty = 0;
  for (const o of document.querySelectorAll(".seg button")) o.setAttribute("aria-pressed", o === b);
  makeProjection(); invalidate();
};
const FRAMES = [[0, "地幔参考系（默认）"], [701, "固定非洲"], [301, "固定欧亚"], [101, "固定北美"], [801, "固定澳大利亚"], [501, "固定印度"]];
function frameRange(pid) { let t = 0; while (t <= 1800 && RM.absolute0(pid, t)) t += 10; return Math.max(0, t - 10); }
function frameLabel() { const f = FRAMES.find((x) => x[0] === state.anchor); return f ? (state.anchor === 0 ? "地幔参考系" : f[1].replace("固定", "") + "板块") : ""; }
function buildFrames() {
  const sel = $("#frame");
  for (const [pid, name] of FRAMES) {
    const lim = pid === 0 ? 1800 : frameRange(pid);
    sel.append(el("option", { value: pid }, pid === 0 ? name : `${name}（0–${lim} Ma）`));
  }
  sel.onchange = () => {
    state.anchor = Number(sel.value); RM.setAnchor(state.anchor);
    qMap = new Map(); updateFrameNote(); invalidate(); if (state.sel) renderSelCard();
  };
}
function updateFrameNote() {
  const n = $("#frameNote");
  if (state.anchor === 0) n.textContent = "地幔参考系 · 经纬网为该参考系坐标（与古地磁坐标相差真极移）";
  else {
    const ok = RM.absolute0(state.anchor, state.t);
    n.textContent = ok ? `${frameLabel()}固定 · 地幔柱与 LLSVP 相对它移动` : `${frameLabel()}在 ${fmtMa(state.t)} Ma 无定义，请切换参考系`;
  }
}
function drawAgeRamp() {
  const c = $("#ageRamp"), g = c.getContext("2d");
  for (let x = 0; x < c.width; x++) { const a = x / (c.width - 1) * 300, [r, gg, b] = ageColor(a); g.fillStyle = `rgb(${r | 0},${gg | 0},${b | 0})`; g.fillRect(x, 0, 1, c.height); }
  const ticks = $("#ageLegend .ticks"); ticks.style.position = "relative"; ticks.style.height = "14px";
  ticks.textContent = "";
  for (const a of [0, 50, 100, 200, 300]) ticks.append(el("span", { style: `position:absolute;left:${a / 300 * 100}%;transform:translateX(${a === 0 ? 0 : a === 300 ? -100 : -50}%)` }, a === 300 ? "≥300" : String(a)));
  $("#ageLegend").append(el("div", { class: "nodata" }, el("i", { style: `background:rgb(${NODATA_RGB.join(",")})` }), "模型无洋壳年龄"));
}

// ------------------------------------------------------------------ about panel
function buildAbout() {
  const P = $("#p-about");
  P.innerHTML = `
<h2>这张图展示什么</h2>
<p>从 18 亿年前（古元古代末，固结纪）到现在，全球板块的运动、板块边界（洋中脊、俯冲带、转换断层）、洋底年龄、大火成岩省、地幔柱/热点及其海山轨迹，以及核幔边界上的两个大型低剪切波速区（LLSVP）。所有几何体都以“现今位置 + 板块编号”保存，在浏览器中用板块模型的旋转树实时重建，因此已经发生的事件会随所在板块一起移动。</p>
<h2>方法与精度</h2>
<ul>
<li><b>板块运动</b>：Müller et al. (2025) 的全球模型，即 Cao et al. (2024) 1.8 Ga 板块重建在“构造规则约束”优化地幔参考系（Müller et al. 2022 方法）中的版本。浏览器端旋转引擎与 pyGPlates 1.0 对 1908 组随机样本的比对误差 ≤ 0.003°。</li>
<li><b>板块边界</b>：用 pyGPlates 解析模型拓扑，0–250 Ma 每 2.5 百万年、250–1800 Ma 每 5 百万年一个快照；两个快照之间按边界两侧板块的旋转平滑移动。俯冲带齿状符号画在上覆板块一侧。</li>
<li><b>洋底年龄</b>：模型配套的洋壳年龄网格（0.1°）重采样为 1°，相邻帧按“年龄随时间增长”插值。现今洋底最老约 1.8 亿年，更早时期（特别是前寒武纪）的洋盆年龄完全来自模型推算。</li>
<li><b>大火成岩省</b>：轮廓取自 Johansson et al. (2018) 与 Whittaker et al. (2015) 汇编，年龄按高精度年代学文献逐一修订（见每个条目的文献）；没有公开轮廓的前寒武纪事件用示意圆表示。板块编号依据本模型静态多边形重新指定。</li>
<li><b>热点轨迹</b>：假设热点在模型地幔参考系中固定，从各热点起始年龄开始每 200 万年生成一个海山点，用 pyGPlates TopologicalModel 随板块拓扑推进，进入俯冲带的点被移除。它是“模型预测”，与实测海山链（褐色）可直接对比；夏威夷–天皇链、东经九十度海岭等处的差异来自参考系不确定性和地幔柱漂移。</li>
<li><b>LLSVP</b>：取 6 个全球横波层析模型（S40RTS、SEMUCB-WM1、SEISGLOB2、SGLOBE-rani、SP12RTS、TX2011）在 2800 km 深度上各自最慢的 25% 面积作为一票，≥ 4 票的区域圈定轮廓（投票图方法，类似 Lekic et al. 2012）。图中假定它们在整个时间段内固定，这是 Torsvik 等人“地幔柱生成带”假说的前提，目前仍有争议。</li>
<li><b>地质年代</b>：国际年代地层表 ICS 2024/12 版（含官方配色）。</li>
</ul>
<h2>需要注意的局限</h2>
<ul>
<li>地幔参考系不等于古地磁参考系，两者相差真极移；越老的时代，经度和绝对位置的不确定性越大（前寒武纪尤甚）。</li>
<li>现今海岸线只是位置参照，不代表当时的海陆分布。</li>
<li>前寒武纪的板块边界、洋盆和超大陆构型（如罗迪尼亚中华南的位置）存在多种竞争方案，本图只呈现其中一个模型。</li>
<li>“超大陆”标注时段为教学性的约略范围。</li>
</ul>
<h2>主要数据与文献</h2>
<ul class="refs">
<li>Müller R.D. et al. (2025) 全球板块模型（地幔参考系版）, Zenodo, doi:10.5281/zenodo.17142287</li>
<li>Cao X. et al. (2024) Earth's tectonic and plate boundary evolution over 1.8 billion years. Geoscience Frontiers 15, 101922</li>
<li>Müller R.D. et al. (2022) A tectonic-rules-based mantle reference frame since 1 billion years ago. Solid Earth 13, 1127–1159</li>
<li>Johansson L., Zahirovic S., Müller R.D. (2018) GRL 45, 5380–5389（火山省与大火成岩省多边形）</li>
<li>Whittaker J.M. et al. (2015) Long-term interaction between mid-ocean ridges and mantle plumes. Nature Geoscience 8, 479–483</li>
<li>Courtillot V. et al. (2003) Three distinct types of hotspots in the Earth's mantle. EPSL 205, 295–308</li>
<li>French S.W., Romanowicz B. (2015) Broad plumes rooted at the base of the Earth's mantle beneath major hotspots. Nature 525, 95–99</li>
<li>Lekic V. et al. (2012) Cluster analysis of global lower mantle tomography. EPSL 357–358, 68–77</li>
<li>Burke K. et al. (2008) Plume generation zones at the margins of large low shear velocity provinces on the core–mantle boundary. EPSL 265, 49–60</li>
<li>Ritsema J. et al. (2011) S40RTS, GJI 184; French & Romanowicz (2014) SEMUCB-WM1, GJI 199; Durand S. et al. (2017) SEISGLOB2, GJI 211; Chang S.-J. et al. (2015) SGLOBE-rani, JGR 120; Koelemeijer P. et al. (2016) SP12RTS, GJI 204; TX2011：S. P. Grand 提供、IRIS EMC 发布（doi:10.17611/DP/10131216），方法见 Grand S. P. (2002) Phil. Trans. R. Soc. A 360；层析模型文件取自 IRIS EMC（Trabant C. et al. 2012, Seismol. Res. Lett. 83）</li>
<li>Cohen K.M. et al. (2013, 2024/12 更新) The ICS International Chronostratigraphic Chart. Episodes 36, 199–204</li>
<li>各大火成岩省与事件的年龄文献见对应卡片。</li>
</ul>
<p class="muted small">数据处理：pyGPlates 1.0（Mather et al. 2024 / GPlates 团队），本页面使用 d3-geo（ISC 许可）。</p>`;
}

// ------------------------------------------------------------------ start
function initialView() {
  const S = SUPERS.find((s) => s.id === "pangea"); let acc = [0, 0, 0];
  for (const id of S.members) { const B = BLOCK_BY_ID[id]; const q = B && RM.get(B.pid, state.t); if (q) { const v = rot(q, B.v); acc[0] += v[0]; acc[1] += v[1]; acc[2] += v[2]; } }
  const ll = toLonLat(norm(acc)); state.view.lon = ll[0]; state.view.lat = Math.max(-30, Math.min(30, ll[1]));
}
buildLayers(); buildFrames(); buildCharts(); buildAbout(); drawAgeRamp(); initialView();
updateFrameNote();
new ResizeObserver(() => { resize(); drawTimeline(); drawCharts(); }).observe(stage);
resize();
updateUI();
loadAgeFrames();
requestAnimationFrame(tick);
window.__atlas = { screen: (lat, lon) => proj([lon, lat]), checkView: () => { const v = xyzOf(12, 34), a = rot(viewQ, v), R = d3.geoRotation(proj.rotate())([34, 12]); const b = xyzOf(R[1], R[0]); return Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }, state, setTime, render: () => render(performance.now()), LIPS, EVENTS, PLUMES, select };
})();
