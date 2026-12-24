// What docs/pages/light.html works out of its runs (DECISIONS.md section 208). The runs come from
// tools/light_page.py; this reads values off them, with their standard errors, and says whether two
// differ. tests/test_light_page.py runs it with node, where node is present.
const Light = (() => {
  function make(D) {
    const key = (c) => `${c.sun}|${c.wind}|${c.peak}`;
    // The light left at D.depths, over that just above the surface, and its relative standard error.
    function down(c, light) {
      const r = D.runs[key(c)];
      if (light === "par") return { v: r.par, se: r.par_se };
      const i = D.wl.indexOf(+light);
      return { v: r.ed[i], se: r.ed_se[i] };
    }
    const up = (c) => ({ v: D.runs[key(c)].r, se: D.runs[key(c)].r_se });
    const usable = (d, k) => d.v[k] !== null && d.se[k] !== null && d.se[k] < 0.1;
    // Each quantity: a value and its standard error, or null where the runs do not reach it.
    function kd(c, light) {
      const d = down(c, light), dz = D.depths[1] - D.depths[0];
      if (!usable(d, 0) || !usable(d, 1)) return null;
      return { v: Math.log(d.v[0] / d.v[1]) / dz, se: Math.hypot(d.se[0], d.se[1]) / dz };
    }
    function depthOf(c, light, f) {
      const d = down(c, light);
      for (let k = 1; k < D.depths.length && usable(d, k); k++) {
        if (d.v[k] <= f) {
          const slope = Math.log(d.v[k - 1] / d.v[k]) / (D.depths[k] - D.depths[k - 1]);
          return { v: D.depths[k - 1] + Math.log(d.v[k - 1] / f) / slope, se: Math.max(d.se[k], d.se[k - 1]) / slope };
        }
      }
      return null;
    }
    function at(c, light, z) {
      const d = down(c, light), k = D.depths.indexOf(z);
      return usable(d, k) ? { v: d.v[k], se: d.v[k] * d.se[k] } : null;
    }
    function back(c, light) {
      const u = up(c), i = D.wl.indexOf(light === "par" ? 450 : +light);
      return { v: u.v[i], se: u.v[i] * u.se[i] };
    }
    // From a to b: more than 3 standard errors is a change, less than 2 none that shows.
    function verdict(a, b) {
      if (!a || !b) return "too little light to say";
      const n = Math.abs(b.v - a.v) / Math.hypot(a.se, b.se), r = b.v / a.v;
      if (n < 2) return "not that these runs can show";
      const by = r >= 2 ? `${r.toFixed(1)} times as much` : r <= 0.5 ? `${r < 0.1 ? r.toPrecision(1) : r.toFixed(2)} times as much` : `${r > 1 ? "up" : "down"} ${Math.abs(100 * (r - 1)).toFixed(0)} %`;
      return n > 3 ? `yes: ${by}` : `perhaps (${by}); these runs cannot tell`;
    }
    // The depth of a share f, where one of two cases does not reach it by the last depth.
    function beyond(from, to, light, f) {
      const last = D.depths[D.depths.length - 1];
      const a = depthOf(from, light, f), b = depthOf(to, light, f);
      if (a && b) return verdict(a, b);
      const x = at(from, light, last), y = at(to, light, last);
      if (!a && !b) return x && y ? "both lie deeper than these runs go" : "too little light to say";
      const c = a ? y : x;
      if (!c) return "too little light to say";
      return (c.v - f) / c.se > 3 ? (a ? `yes: deeper than ${last} m now` : "yes: shallower now") : "these runs cannot tell";
    }
    return { key, down, up, usable, kd, depthOf, at, back, verdict, beyond };
  }
  return { make };
})();
if (typeof module !== "undefined") module.exports = Light;
