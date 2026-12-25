// The arithmetic of docs/pages/dive.html (DECISIONS.md section 109). Its inputs come from jerlov,
// embedded by tools/site_pages.py; this only multiplies and integrates, by the trapezoid rule.
// tests/test_site_pages.py runs it with node, where node is present.
const Core = (() => {
  function trap(y, x, lo = -Infinity, hi = Infinity) {
    let s = 0;
    for (let i = 1; i < x.length; i++) {
      if (x[i - 1] < lo || x[i] > hi) continue;
      s += 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1]);
    }
    return s;
  }
  function make(D) {
    const wl = D.wl, n = wl.length, M = D.xyz_to_srgb, W = D.srgb_white;
    const xyz = (s) => [0, 1, 2].map((k) => trap(s.map((v, i) => v * D.cmf[k][i]), wl));
    const whiteXYZ = xyz(D.es);
    // With typical, the water below a type is that of D.profile (DECISIONS.md section 206), one type
    // for each D.layer_m metres; without, the type's own all the way down.
    const endOfProfile = (type) => D.profile[type].length * D.layer_m;
    const known = (type, z, typical) => !typical || z <= endOfProfile(type);
    const typeAt = (type, z, typical) =>
      typical ? D.profile[type][Math.min(Math.floor(z / D.layer_m), D.profile[type].length - 1)] : type;
    // Kd summed over depth, at wavelength i; NaN below the end of a profile.
    function kdz(type, z, i, typical) {
      if (!typical) return D.kd[type][i] * z;
      if (!known(type, z, true)) return NaN;
      let s = 0;
      D.profile[type].forEach((t, k) => {
        const inside = Math.min(z, (k + 1) * D.layer_m) - k * D.layer_m;
        if (inside > 0) s += D.kd[t][i] * inside;
      });
      return s;
    }
    const edAt = (type, z, typical = false) => D.es.map((e, i) => e * Math.exp(-kdz(type, z, i, typical)));
    // Linear sRGB of a spectrum, with the surface sunlight as white (as jerlov.spectrum_to_srgb, before clipping).
    function linear(s) {
      const q = xyz(s).map((v, k) => (v / whiteXYZ[k]) * W[k]);
      return M.map((r) => r[0] * q[0] + r[1] * q[1] + r[2] * q[2]);
    }
    const gamma = (c) => (c <= 0.0031308 ? 12.92 * c : 1.055 * Math.pow(Math.max(c, 0), 1 / 2.4) - 0.055);
    const encode = (lin) => lin.map((c) => gamma(Math.min(1, Math.max(0, c))));
    const Y = (s) => xyz(s)[1] / whiteXYZ[1];
    const photons = D.es.map((e, i) => e * wl[i]);
    const par0 = trap(photons, wl, 400, 700);
    const parFraction = (type, z, typical = false) =>
      trap(photons.map((p, i) => p * Math.exp(-kdz(type, z, i, typical))), wl, 400, 700) / par0;
    // NaN where the light is not down to f by the end of the profile.
    function depthOfParFraction(type, f, typical = false) {
      const par = (z) => parFraction(type, z, typical);
      let lo = 0, hi = 1;
      if (typical) {
        hi = endOfProfile(type);
        if (par(hi) > f) return NaN;
      } else {
        while (par(hi) > f) { lo = hi; hi *= 2; if (hi > 4096) return NaN; }
      }
      for (let k = 0; k < 60; k++) { const m = 0.5 * (lo + hi); (par(m) > f ? (lo = m) : (hi = m)); }
      return 0.5 * (lo + hi);
    }
    // Outside sRGB: a channel below zero, relative to the largest one, since deep down every
    // channel is tiny (DECISIONS.md section 111).
    const outside = (lin) => lin.some((c) => c < -1e-9 * Math.max(...lin));
    // How many times the spectrum at depth is drawn larger than on the surface's scale,
    // when each curve is scaled to its own peak.
    const enlargement = (type, z, typical = false) => Math.max(...D.es) / Math.max(...edAt(type, z, typical));
    // The colour of the light itself: hue at full brightness (largest channel = 1, negatives cut).
    function hue(lin) {
      const c = lin.map((v) => Math.max(0, v));
      const m = Math.max(...c);
      return m > 0 ? c.map((v) => v / m) : [0, 0, 0];
    }
    // An object lit from above at depth z, seen from close by; exposure set so the white PVC keeps its surface brightness.
    function objectLinear(material, type, z, typical = false) {
      const ed = edAt(type, z, typical);
      const exposure = Y(D.refl.white_pvc) / Y(D.refl.white_pvc.map((r, i) => r * ed[i]));
      return linear(D.refl[material].map((r, i) => r * ed[i])).map((c) => c * exposure);
    }
    return { wl, edAt, linear, encode, gamma, Y, parFraction, depthOfParFraction, hue, objectLinear, enlargement, outside,
      known, typeAt, endOfProfile };
  }
  return { make, trap };
})();
if (typeof module !== "undefined") module.exports = Core;
