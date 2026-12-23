// Plate rotation engine: evaluates a PLATES4 total-reconstruction-pole model the way GPlates does.
// Relative finite rotations are interpolated (quaternion slerp) inside each moving/fixed sequence,
// then composed down the plate hierarchy to the absolute (anchor 0) frame.
(function (root) {
  const D2R = Math.PI / 180, R2D = 180 / Math.PI;

  function poleToQuat(lat, lon, ang) {
    if (ang === 0) return [1, 0, 0, 0];
    const la = lat * D2R, lo = lon * D2R, h = ang * D2R / 2, s = Math.sin(h), c = Math.cos(la);
    return [Math.cos(h), c * Math.cos(lo) * s, c * Math.sin(lo) * s, Math.sin(la) * s];
  }
  function qmul(a, b) {
    return [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]];
  }
  function qinv(a) { return [a[0], -a[1], -a[2], -a[3]]; }
  function slerp(a, b, f) {
    let d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    let bb = b;
    if (d < 0) { d = -d; bb = [-b[0], -b[1], -b[2], -b[3]]; }
    if (d > 0.9999999) {
      const r = [a[0] + (bb[0] - a[0]) * f, a[1] + (bb[1] - a[1]) * f, a[2] + (bb[2] - a[2]) * f, a[3] + (bb[3] - a[3]) * f];
      const n = Math.hypot(r[0], r[1], r[2], r[3]);
      return [r[0] / n, r[1] / n, r[2] / n, r[3] / n];
    }
    const th = Math.acos(d), s = Math.sin(th), w1 = Math.sin((1 - f) * th) / s, w2 = Math.sin(f * th) / s;
    return [a[0] * w1 + bb[0] * w2, a[1] * w1 + bb[1] * w2, a[2] * w1 + bb[2] * w2, a[3] * w1 + bb[3] * w2];
  }
  // Rotate unit vector v=[x,y,z] by quaternion q.
  function qrot(q, x, y, z, out) {
    const w = q[0], a = q[1], b = q[2], c = q[3];
    const tx = 2 * (b * z - c * y), ty = 2 * (c * x - a * z), tz = 2 * (a * y - b * x);
    out[0] = x + w * tx + (b * tz - c * ty);
    out[1] = y + w * ty + (c * tx - a * tz);
    out[2] = z + w * tz + (a * ty - b * tx);
    return out;
  }
  function llToXYZ(lat, lon) {
    const la = lat * D2R, lo = lon * D2R, c = Math.cos(la);
    return [c * Math.cos(lo), c * Math.sin(lo), Math.sin(la)];
  }
  function xyzToLL(v) {
    return [Math.atan2(v[2], Math.hypot(v[0], v[1])) * R2D, Math.atan2(v[1], v[0]) * R2D];
  }

  class RotationModel {
    constructor(seqs) {
      this.byMoving = new Map();
      for (const [m, f, arr] of seqs) {
        const n = arr.length / 4, times = new Float64Array(n), q = [];
        for (let i = 0; i < n; i++) { times[i] = arr[4 * i]; q.push(poleToQuat(arr[4 * i + 1], arr[4 * i + 2], arr[4 * i + 3])); }
        let list = this.byMoving.get(m);
        if (!list) this.byMoving.set(m, list = []);
        list.push({ fixed: f, times, q, tmin: Math.min(times[0], times[n - 1]), tmax: Math.max(times[0], times[n - 1]) });
      }
      this.anchor = 0;
      this._caches = new Map();      // time -> {abs: Map(pid -> quaternion|null), anchorQ}
    }
    _slot(t) {
      let c = this._caches.get(t);
      if (!c) {
        if (this._caches.size >= 8) this._caches.delete(this._caches.keys().next().value);
        c = { abs: new Map(), anchorQ: undefined };
        this._caches.set(t, c);
      }
      return c;
    }
    setAnchor(a) {
      if (a !== this.anchor) { this.anchor = a; for (const c of this._caches.values()) c.anchorQ = undefined; }
    }
    relative(m, t) {
      const list = this.byMoving.get(m);
      if (!list) return null;
      for (const s of list) {
        if (t < s.tmin - 1e-9 || t > s.tmax + 1e-9) continue;
        const ts = s.times, n = ts.length;
        for (let i = 0; i < n - 1; i++) {
          const t0 = ts[i], t1 = ts[i + 1];
          if ((t >= t0 && t <= t1) || (t <= t0 && t >= t1)) {
            if (t1 === t0) return { fixed: s.fixed, q: s.q[i] };
            return { fixed: s.fixed, q: slerp(s.q[i], s.q[i + 1], (t - t0) / (t1 - t0)) };
          }
        }
        if (n === 1 && Math.abs(t - ts[0]) < 1e-9) return { fixed: s.fixed, q: s.q[0] };
      }
      return null;
    }
    // Absolute rotation of plate p at time t (relative to plate 0), or null when not defined.
    absolute0(p, t, depth = 0) {
      if (p === 0) return [1, 0, 0, 0];
      const cache = this._slot(t).abs;
      if (cache.has(p)) return cache.get(p);
      let r = null;
      if (depth < 64) {
        const rel = this.relative(p, t);
        if (rel) {
          const fq = this.absolute0(rel.fixed, t, depth + 1);
          if (fq) r = qmul(fq, rel.q);
        }
      }
      cache.set(p, r);
      return r;
    }
    // Rotation of plate p at time t in the frame of the current anchor plate.
    get(p, t) {
      const r = this.absolute0(p, t);
      if (!r || this.anchor === 0) return r;
      const slot = this._slot(t);
      if (slot.anchorQ === undefined) {
        const a = this.absolute0(this.anchor, t);
        slot.anchorQ = a ? qinv(a) : null;
      }
      return slot.anchorQ ? qmul(slot.anchorQ, r) : null;
    }
  }

  root.GeoRot = { RotationModel, poleToQuat, qmul, qinv, qrot, slerp, llToXYZ, xyzToLL, D2R, R2D };
})(typeof window !== "undefined" ? window : globalThis);
