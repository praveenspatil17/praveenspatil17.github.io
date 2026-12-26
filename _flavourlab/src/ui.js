/* Flavour Lab — interface: missions, sandbox, event display, analysis. Requires FL (engine.js). */
{
  "use strict";
  const $ = (s, r = document) => r.querySelector(s);
  const DATA = JSON.parse(document.getElementById("fl-data").textContent);
  FL.init(DATA);
  const P = FL.P;
  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const H = (id) => (P[id] ? P[id].html : esc(id));
  const store = {
    get(k, d) { try { const v = localStorage.getItem("fl:" + k); return v == null ? d : JSON.parse(v); } catch (e) { return d; } },
    set(k, v) { try { localStorage.setItem("fl:" + k, JSON.stringify(v)); } catch (e) { /* storage unavailable */ } },
  };
  const minus = (s) => String(s).replace(/^-/, "−");
  const f2 = (x, d = 2) => minus(x.toFixed(d));
  const sci = (x, d = 2) => { if (!x) return "0"; const e = Math.floor(Math.log10(Math.abs(x))), m = x / 10 ** e; return `${m.toFixed(d)} × 10<sup>${minus(String(e))}</sup>`; };
  const pdgBR = (rec) => {
    if (!rec || rec.value == null) return "";
    const v = rec.value, e1 = rec.errPlus, e2 = rec.errMinus;
    const e = Math.floor(Math.log10(Math.abs(v))), s = 10 ** e;
    if (rec.limit) return `&lt; ${(v / s).toFixed(1)} × 10<sup>${minus(String(e))}</sup> (90% CL limit)`;
    if (rec.derived) return `${(v * 100).toFixed(1)}% (derived)`;
    const err = e1 != null ? (Math.abs(e1 - e2) / Math.max(e1, e2) < 0.05 ? ` ± ${(e1 / s).toFixed(2)}` : ` <sup>+${(e1 / s).toFixed(2)}</sup><sub>−${(e2 / s).toFixed(2)}</sub>`) : "";
    return `(${(v / s).toFixed(2)}${err}) × 10<sup>${minus(String(e))}</sup>`;
  };
  const math = (el) => {
    if (window.renderMathInElement) {
      try { window.renderMathInElement(el, { delimiters: [{ left: "$$", right: "$$", display: true }, { left: "\\(", right: "\\)", display: false }], throwOnError: false }); } catch (e) { /* keep raw TeX */ }
    }
  };

  /* ================= state ================= */
  const S = {
    det: store.get("det", "LHCb") === "CMS" ? "CMS" : "LHCb",
    mode: "missions",
    mission: store.get("mission", "hadron"),
    done: store.get("done", {}),
    acc: {}, // acc[mission][det]
    lastEv: null, lastHad: null,
    sb: { parent: "Bs0", ds: ["mu+", "mu-"], acc: null },
  };

  /* ================= canvas helpers ================= */
  function ctxFor(cv) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2), w = cv.clientWidth, h = cv.clientHeight;
    if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
    const c = cv.getContext("2d"); c.setTransform(dpr, 0, 0, dpr, 0, 0); return { c, w, h };
  }
  const css = (v) => getComputedStyle(document.documentElement).getPropertyValue(v).trim() || "#888";
  const FONT = '"IBM Plex Sans", system-ui, sans-serif';

  /* ================= histograms ================= */
  class Hist {
    constructor(lo, hi, nb) { this.lo = lo; this.hi = hi; this.nb = nb; this.reset(); }
    reset() { this.s = new Float64Array(this.nb); this.b = new Float64Array(this.nb); this.n = 0; }
    fill(x, sig, w = 1) { if (!(x >= this.lo && x < this.hi)) return; const i = Math.floor((x - this.lo) / (this.hi - this.lo) * this.nb); (sig ? this.s : this.b)[i] += w; this.n += w; }
    x(i) { return this.lo + (i + 0.5) * (this.hi - this.lo) / this.nb; }
  }
  function drawHist(cv, h, o = {}) {
    const { c, w, h: ht } = ctxFor(cv);
    c.clearRect(0, 0, w, ht);
    const L = 40, R = 10, T = 10, B = 30, pw = w - L - R, ph = ht - T - B;
    const tot = Array.from({ length: h.nb }, (_, i) => h.s[i] + h.b[i]);
    let ymax = Math.max(1, ...tot) * 1.15;
    const logy = !!o.logy;
    const Y = (v) => { if (logy) { const lv = Math.log10(Math.max(v, 0.5)), lm = Math.log10(Math.max(ymax, 2)); return T + ph - (Math.max(lv, Math.log10(0.5)) - Math.log10(0.5)) / (lm - Math.log10(0.5)) * ph; } return T + ph - (v / ymax) * ph; };
    const X = (x) => L + (x - h.lo) / (h.hi - h.lo) * pw;
    const ink = css("--ink"), muted = css("--muted"), line = css("--line"), acc = css("--accent");
    c.strokeStyle = line; c.lineWidth = 1;
    c.beginPath(); c.moveTo(L, T); c.lineTo(L, T + ph); c.lineTo(L + pw, T + ph); c.stroke();
    const bw = pw / h.nb;
    for (let i = 0; i < h.nb; i++) {
      const x0 = L + i * bw;
      if (o.truth) {
        if (h.b[i] > 0) { c.fillStyle = muted; c.globalAlpha = 0.55; c.fillRect(x0, Y(h.b[i]), bw - 0.5, T + ph - Y(h.b[i])); }
        if (h.s[i] > 0) { c.fillStyle = acc; c.globalAlpha = 0.9; c.fillRect(x0, Y(h.b[i] + h.s[i]), bw - 0.5, Y(h.b[i]) - Y(h.b[i] + h.s[i])); }
        c.globalAlpha = 1;
      } else if (tot[i] > 0) { c.fillStyle = ink; c.globalAlpha = 0.78; c.fillRect(x0, Y(tot[i]), bw - 0.5, T + ph - Y(tot[i])); c.globalAlpha = 1; }
    }
    if (o.curve) { c.strokeStyle = css("--bad"); c.lineWidth = 2; c.beginPath(); o.curve.forEach(([x, y], i) => { const px = X(x), py = Y(y); i ? c.lineTo(px, py) : c.moveTo(px, py); }); c.stroke(); }
    if (o.vline != null && o.vline > h.lo && o.vline < h.hi) {
      c.strokeStyle = css("--bad"); c.setLineDash([4, 3]); c.lineWidth = 1.3; c.beginPath(); c.moveTo(X(o.vline), T); c.lineTo(X(o.vline), T + ph); c.stroke(); c.setLineDash([]);
      if (o.vlabel) { c.fillStyle = css("--bad"); c.font = `12px ${FONT}`; c.textAlign = X(o.vline) > L + pw * 0.7 ? "right" : "left"; c.fillText(o.vlabel, X(o.vline) + (c.textAlign === "right" ? -4 : 4), T + 12); }
    }
    if (o.band) { c.fillStyle = acc; c.globalAlpha = 0.08; c.fillRect(X(o.band[0]), T, X(o.band[1]) - X(o.band[0]), ph); c.globalAlpha = 1; }
    c.fillStyle = muted; c.font = `11px ${FONT}`; c.textAlign = "center";
    const ticks = o.ticks || niceTicks(h.lo, h.hi, Math.max(3, Math.floor(pw / 70)));
    for (const t of ticks) { c.fillText(fmtTick(t), X(t), T + ph + 14); c.beginPath(); c.strokeStyle = line; c.moveTo(X(t), T + ph); c.lineTo(X(t), T + ph + 4); c.stroke(); }
    c.textAlign = "right"; c.fillText(o.xlabel || "", L + pw, T + ph + 27);
    c.save(); c.translate(11, T + ph / 2); c.rotate(-Math.PI / 2); c.textAlign = "center"; c.fillText(logy ? "candidates (log)" : "candidates", 0, 0); c.restore();
    c.textAlign = "right"; c.fillText(String(Math.round(logy ? ymax : ymax / 1.15)), L - 4, T + 10);
  }
  function niceTicks(lo, hi, n) { const span = hi - lo, step0 = span / n, mag = 10 ** Math.floor(Math.log10(step0)); const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= step0); const out = []; for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step) out.push(+t.toFixed(10)); return out; }
  function fmtTick(t) { return minus(Math.abs(t) >= 10 || Number.isInteger(t) ? String(+t.toFixed(1)) : String(+t.toFixed(2))); }

  /* ================= event display ================= */
  const TRK = { mu: "#ff6fa8", e: "#5fd39a", pi: "#c9cfdd", K: "#8ea4ff", p: "#f0b35a", gamma: "#f2e27d", nu: "#6b7390", heavy: "#ffffff", n: "#8a7f6a" };
  const colorOf = (f) => TRK[f.part.track] || "#c9cfdd";
  function legendHTML() {
    const it = [["μ", TRK.mu], ["e", TRK.e], ["π", TRK.pi], ["K", TRK.K], ["p", TRK.p], ["γ", TRK.gamma, "dashed"], ["ν", TRK.nu, "dotted"]];
    return it.map(([n, c, s]) => `<span><i style="background:${s ? "transparent" : c};border-top:${s ? `2px ${s} ${c}` : "0"}"></i>${n}</span>`).join("") + `<span>faint = outside acceptance</span>`;
  }

  /* Replay timeline, in units of the whole replay (u from 0 to 1):
     0 → U_COLL the bunches approach; at U_COLL they collide; tracks then grow outwards at one speed,
     lighting the detector layers they cross; daughters of a displaced vertex start later, in proportion
     to the flight distance (exaggerated: real flight times are picoseconds). */
  const ANIM_MS = 2600, U_COLL = 0.14, U_TRAVEL = 0.52;
  const clamp01 = (x) => Math.max(0, Math.min(1, x));
  function startU(f) { const d = Math.hypot(f.vtx[0], f.vtx[1], f.vtx[2]); return U_COLL + 0.12 * Math.min(1, d / 12); }
  function finishGeo(g) { let L = 0; g.cum = [0]; for (let i = 1; i < g.pts.length; i++) { L += Math.hypot(g.pts[i][0] - g.pts[i - 1][0], g.pts[i][1] - g.pts[i - 1][1]); g.cum.push(L); } g.len = L; return g; }
  function timeGeos(geos) {
    const v = Math.max(60, ...geos.map((g) => g.len)) / U_TRAVEL; // pixels per unit of u
    for (const g of geos) { g.v = v; for (const hh of g.hits) hh.u = g.t0 + g.cum[hh.i] / v; }
    return geos;
  }
  function geosFor(ev, key, build) {
    if (!ev._geo || ev._geo.key !== key) ev._geo = { key, list: timeGeos(build()) };
    return ev._geo.list;
  }
  const HIT = { trk: "#e8ebf4", rich: "#b9a8ff", ecal: "#5fd39a", hcal: "#f0b35a", mu: "#ff6fa8" };
  function glow(c, x, y, r, col, a) {
    if (!(r > 0) || !(a > 0)) return;
    const g = c.createRadialGradient(x, y, 0, x, y, r); g.addColorStop(0, col); g.addColorStop(1, "rgba(0,0,0,0)");
    c.save(); c.globalAlpha = Math.min(1, a); c.globalCompositeOperation = "lighter"; c.fillStyle = g; c.beginPath(); c.arc(x, y, r, 0, 7); c.fill(); c.restore();
  }
  // Draw every track up to time u, with its hits; u = 1 is the finished event.
  function drawGeos(c, geos, u) {
    for (const g of geos) {
      const k = u >= 1 ? g.len : Math.max(0, (u - g.t0) * g.v);
      if (k <= 0 || g.pts.length < 2) continue;
      c.globalAlpha = g.seen ? 1 : 0.28; c.strokeStyle = g.col; c.lineWidth = g.w; c.setLineDash(g.dash);
      c.beginPath(); c.moveTo(g.pts[0][0], g.pts[0][1]);
      let head = g.pts[0];
      for (let i = 1; i < g.pts.length; i++) {
        if (g.cum[i] <= k) { c.lineTo(g.pts[i][0], g.pts[i][1]); head = g.pts[i]; continue; }
        const seg = g.cum[i] - g.cum[i - 1], a = seg > 0 ? (k - g.cum[i - 1]) / seg : 0;
        head = [g.pts[i - 1][0] + (g.pts[i][0] - g.pts[i - 1][0]) * a, g.pts[i - 1][1] + (g.pts[i][1] - g.pts[i - 1][1]) * a];
        c.lineTo(head[0], head[1]); break;
      }
      c.stroke(); c.setLineDash([]); c.globalAlpha = 1;
      if (u < 1 && k < g.len && g.seen) glow(c, head[0], head[1], 10, g.col, 0.9);
      for (const hh of g.hits) {
        if (g.cum[hh.i] > k) continue;
        const age = u >= 1 ? 1 : clamp01((u - hh.u) / 0.07), col = HIT[hh.kind];
        if (hh.kind === "trk") { c.fillStyle = col; c.globalAlpha = 0.85; c.fillRect(hh.x - 1.5, hh.y - 1.5, 3, 3); }
        else if (hh.kind === "rich") { c.strokeStyle = col; c.globalAlpha = 0.55; c.lineWidth = 1.2; c.beginPath(); c.arc(hh.x, hh.y, 6, 0, 7); c.stroke(); }
        else if (hh.kind === "mu") { c.fillStyle = col; c.globalAlpha = 0.95; c.fillRect(hh.x - 2.5, hh.y - 6, 5, 12); }
        else { const r = 4 + 3.2 * Math.log10(1 + hh.E); c.fillStyle = col; c.globalAlpha = 0.5; c.beginPath(); c.arc(hh.x, hh.y, r, 0, 7); c.fill(); }
        c.globalAlpha = 1;
        if (age < 1) glow(c, hh.x, hh.y, hh.kind === "trk" ? 9 : 22, col, 1 - age);
      }
    }
  }

  function drawDisplay() {
    const cv = $("#evd"); const { c, w, h } = ctxFor(cv);
    c.fillStyle = "#0b0e19"; c.fillRect(0, 0, w, h);
    const had = S.mode === "missions" && S.mission === "hadron";
    $("#legend").hidden = had;
    if (had) { drawString(c, w, h, S.lastHad, S.hadT ?? 1); $("#dtag").textContent = "Lund string picture · schematic"; return; }
    const u = S.anim ? S.anim.u : 1;
    if (S.det === "LHCb") drawLHCb(c, w, h, S.lastEv, u); else drawCMS(c, w, h, S.lastEv, u);
    $("#dtag").innerHTML = S.det === "LHCb" ? "LHCb-like · top view (x–z) · toy geometry" : "CMS-like · transverse view (x–y) · toy geometry";
    if (S.lastEv) drawVertexInset(c, w, h, S.lastEv, u);
    if (S.lastEv && (S.anim || S.trigShown === S.lastEv)) drawOverlay(c, w, h, S.lastEv, u);
  }

  // A soft spray of other particles from the same proton collision (illustrative, not part of the analysis).
  function makeSpray() {
    const out = [];
    for (let i = 0; i < 18; i++) out.push({ tx: (Math.random() - 0.5) * 0.7, q: Math.random() < 0.5 ? -1 : 1, p: 1.5 + 12 * Math.random() ** 2, zEnd: 2 + 12 * Math.random(), phi: Math.random() * 2 * Math.PI, pt: 0.3 + 1.6 * Math.random() ** 1.5, rEnd: 0.6 + 1.6 * Math.random() });
    return out;
  }
  function sprayAlpha(u) { return u < U_COLL ? 0 : 0.42 * (1 - clamp01((u - 0.55) / 0.4)); }

  function drawLHCb(c, w, h, ev, u = 1) {
    const z0 = -0.8, z1 = 20.6, xr = 5.6;
    const s = Math.min((w - 20) / (z1 - z0), (h - 40) / (2 * xr));
    if (!(s > 0)) return; // canvas not laid out yet
    const ox = 10 - z0 * s, oy = h / 2;
    const Z = (z) => ox + z * s, Xp = (x) => oy - Math.max(-xr, Math.min(xr, x)) * s;
    const box = (za, zb, xa, label, fill, stroke) => {
      c.fillStyle = fill; c.fillRect(Z(za), Xp(xa), (zb - za) * s, 2 * xa * s);
      if (stroke) { c.strokeStyle = stroke; c.lineWidth = 1; c.strokeRect(Z(za), Xp(xa), (zb - za) * s, 2 * xa * s); }
      if (label && (zb - za) * s > 26) { c.fillStyle = "#7d859c"; c.font = `11px ${FONT}`; c.textAlign = "center"; c.fillText(label, Z((za + zb) / 2), Xp(xa) - 5); }
    };
    c.strokeStyle = "rgba(142,164,255,.25)"; c.setLineDash([5, 5]); c.lineWidth = 1;
    for (const th of [0.3, -0.3, 0.015, -0.015]) { c.beginPath(); c.moveTo(Z(0), Xp(0)); c.lineTo(Z(z1), Xp(Math.tan(th) * z1)); c.stroke(); }
    c.setLineDash([]);
    box(-0.25, 0.8, 0.12, "VELO", "rgba(142,164,255,.35)");
    box(0.99, 2.2, 0.75, "RICH1", "rgba(255,255,255,.05)", "rgba(255,255,255,.18)");
    box(2.3, 2.7, 0.85, "", "rgba(255,255,255,.08)");
    c.fillStyle = "rgba(142,164,255,.12)"; c.strokeStyle = "rgba(142,164,255,.45)";
    c.beginPath(); c.moveTo(Z(3.0), Xp(1.2)); c.lineTo(Z(7.8), Xp(2.6)); c.lineTo(Z(7.8), Xp(-2.6)); c.lineTo(Z(3.0), Xp(-1.2)); c.closePath(); c.fill(); c.stroke();
    if (4.8 * s > 40) { c.fillStyle = "#7d859c"; c.font = `11px ${FONT}`; c.textAlign = "center"; c.fillText("Magnet (4 Tm)", Z(5.4), Xp(2.6) - 5); }
    box(7.9, 9.4, 3.0, "Tracking", "rgba(255,255,255,.08)");
    box(9.5, 11.9, 3.5, "RICH2", "rgba(255,255,255,.05)", "rgba(255,255,255,.18)");
    box(12.5, 13.3, 3.9, "ECAL", "rgba(95,211,154,.16)");
    box(13.3, 15.0, 4.3, "HCAL", "rgba(240,179,90,.14)");
    for (let k = 0; k < 4; k++) { const za = 15.3 + k * 1.2; box(za, za + 0.25, 4.2 + k * 0.3, "", "rgba(255,111,168,.25)"); if (k < 3) box(za + 0.3, za + 1.1, 4.2 + k * 0.3, "", "rgba(255,255,255,.04)"); }
    c.fillStyle = "#7d859c"; c.font = `11px ${FONT}`; c.textAlign = "center"; c.fillText("Muon", Z(17.2), Xp(5.1) - 5);
    c.fillStyle = "#59607a"; c.textAlign = "left"; c.fillText("z →  (beam axis, m)", Z(0.2), h - 8 > Xp(-5.6) ? Xp(-5.6) + 14 : h - 8);
    // the beams
    c.strokeStyle = "rgba(255,255,255,.10)"; c.beginPath(); c.moveTo(Z(z0), Xp(0)); c.lineTo(Z(z1), Xp(0)); c.stroke();
    if (u < 1 && S.anim) {
      const k = clamp01(u / U_COLL);
      if (k < 1) { glow(c, Z(z0) + (Z(0) - Z(z0)) * k, Xp(0), 16, "#8ea4ff", 0.9); glow(c, Z(z1) + (Z(0) - Z(z1)) * k, Xp(0), 16, "#ff6fa8", 0.9); }
      const fl = 1 - clamp01((u - U_COLL) / 0.2);
      if (u >= U_COLL && fl > 0) { glow(c, Z(0), Xp(0), 26 + 60 * (1 - fl), "#ffffff", fl); }
      const sa = sprayAlpha(u);
      if (sa > 0) {
        const kk = clamp01((u - U_COLL) / U_TRAVEL);
        c.strokeStyle = "#9aa3b8"; c.lineWidth = 1; c.globalAlpha = sa;
        for (const sp of S.anim.spray) {
          const zE = sp.zEnd * kk, zm = 5.3, kink = zE > zm, tx2 = sp.tx - sp.q * 0.3 * 4 / sp.p;
          c.beginPath(); c.moveTo(Z(0), Xp(0));
          if (kink) { c.lineTo(Z(zm), Xp(sp.tx * zm)); c.lineTo(Z(zE), Xp(sp.tx * zm + tx2 * (zE - zm))); } else c.lineTo(Z(zE), Xp(sp.tx * zE));
          c.stroke();
        }
        c.globalAlpha = 1;
      }
    }
    if (!ev) return;
    const geos = geosFor(ev, `L${w}x${h}`, () => ev.final.map((f) => {
      const p = f.p4, pp = FL.pmag(p), seen = !!(f.det && f.det.seen), t = f.part.track;
      const g = { f, col: colorOf(f), seen, dash: t === "gamma" || t === "n" ? [5, 4] : t === "nu" ? [1.5, 4] : [], w: seen ? 2 : 1.4, pts: [], hits: [], t0: startU(f) };
      const zA = f.vtx[2] / 1000, xA = f.vtx[0] / 1000;
      if (p.pz <= 0) { const L = 1.5; g.pts = [[Z(zA), Xp(xA)], [Z(zA + L * p.pz / pp), Xp(xA + L * p.px / pp)]]; return finishGeo(g); }
      const tx = p.px / p.pz, q = Math.abs(f.part.charge) > 0.5 ? Math.sign(f.part.charge) : 0, zm = 5.3;
      const zEnd = t === "mu" ? (f.det && f.det.muonId ? 19.9 : 15.6) : t === "e" || t === "gamma" ? 12.9 : t === "nu" ? 20.5 : 14.2;
      const kink = q && zEnd > zm && zA < zm, tx2 = kink ? tx - q * 0.3 * 4.0 / Math.max(pp, 0.3) : tx;
      const xz = (z) => (kink && z > zm ? xA + tx * (zm - zA) + tx2 * (z - zm) : xA + tx * (z - zA));
      const N = 60;
      for (let i = 0; i <= N; i++) { const z = zA + (zEnd - zA) * i / N; g.pts.push([Z(z), Xp(xz(z))]); }
      const st = [];
      if (q && seen) { [0.12, 0.3, 0.48, 0.66].forEach((z) => st.push([z, "trk"])); st.push([1.6, "rich"], [2.5, "trk"], [7.95, "trk"], [8.6, "trk"], [9.25, "trk"], [10.7, "rich"]); }
      if ((t === "e" || t === "gamma") && seen) st.push([12.6, "ecal"]);
      else if (t === "mu") { if (f.det && f.det.muonId) [15.42, 16.62, 17.82, 19.02].forEach((z) => st.push([z, "mu"])); }
      else if (t !== "nu" && (seen || (t === "n" && f.det && f.det.eta > 2 && f.det.eta < 4.5))) st.push([13.8, "hcal"]);
      for (const [z, kind] of st) {
        if (z <= zA + 0.005 || z > zEnd) continue;
        const i = Math.max(1, Math.min(N, Math.round((z - zA) / (zEnd - zA) * N)));
        g.hits.push({ i, kind, x: Z(z), y: Xp(xz(z)), E: p.E });
      }
      return finishGeo(g);
    }));
    drawGeos(c, geos, u);
  }

  function drawCMS(c, w, h, ev, u = 1) {
    const R = 7.6, s = (Math.min(w * 0.72, h) - 24) / (2 * R), cx = Math.min(w * 0.38, w / 2), cy = h / 2;
    if (!(s > 0)) return; // canvas not laid out yet
    const ring = (r1, r2, fill) => { c.fillStyle = fill; c.beginPath(); c.arc(cx, cy, r2 * s, 0, 2 * Math.PI); c.arc(cx, cy, r1 * s, 0, 2 * Math.PI, true); c.fill(); };
    ring(0.03, 1.1, "rgba(142,164,255,.13)");
    ring(1.29, 1.75, "rgba(95,211,154,.16)");
    ring(1.8, 2.95, "rgba(240,179,90,.14)");
    ring(2.95, 3.15, "rgba(255,255,255,.22)");
    [[4.0, 4.4], [4.9, 5.3], [5.9, 6.3], [6.9, 7.3]].forEach(([a, b]) => ring(a, b, "rgba(255,111,168,.22)"));
    [[3.15, 4.0], [4.4, 4.9], [5.3, 5.9], [6.3, 6.9]].forEach(([a, b]) => ring(a, b, "rgba(255,255,255,.035)"));
    c.fillStyle = "#7d859c"; c.font = `11px ${FONT}`; c.textAlign = "left";
    const lab = (t, r) => c.fillText(t, cx + r * s * 0.71 + 4, cy - r * s * 0.71);
    lab("Tracker", 1.0); lab("ECAL", 1.6); lab("HCAL", 2.6); lab("Solenoid 3.8 T", 3.05); lab("Muon stations", 6.0);
    const showRZ = w > 540;
    const iw = Math.min(210, w * 0.3), ih = iw * 0.62, ix = w - iw - 12, iy = h - ih - 30;
    const zs = iw / 22, ZZ = (z) => ix + iw / 2 + z * zs, RR = (r) => iy + ih - 6 - r * zs;
    if (showRZ) {
      c.strokeStyle = "rgba(255,255,255,.15)"; c.strokeRect(ix, iy, iw, ih);
      c.fillStyle = "rgba(142,164,255,.13)"; c.fillRect(ZZ(-2.8), RR(1.1), 5.6 * zs, 1.1 * zs);
      c.fillStyle = "rgba(255,111,168,.18)"; c.fillRect(ZZ(-6.6), RR(7.4), 13.2 * zs, 3.4 * zs);
      c.fillStyle = "#7d859c"; c.fillText("r–z view: |η| < 2.5 tracker", ix + 4, iy + 13);
    }
    // helix stepping in the solenoid (3.8 T inside, −1.8 T in the return yoke), shared by tracks and spray
    const helix = (x, y, ph, q, ptv, rStop, onLayer) => {
      const pts = [[cx + x * s, cy - y * s]], ds = 0.02; let sTot = 0, rPrev = Math.hypot(x, y);
      while (sTot < 14) {
        const r = Math.hypot(x, y); if (r >= rStop) break;
        const B = r < 2.95 ? 3.8 : r < 3.15 ? 0 : -1.8;
        if (q && ptv > 0) ph += -q * 0.3 * B / ptv * ds;
        x += Math.cos(ph) * ds; y += Math.sin(ph) * ds; sTot += ds;
        pts.push([cx + x * s, cy - y * s]);
        const rN = Math.hypot(x, y); if (onLayer) onLayer(rPrev, rN, pts.length - 1); rPrev = rN;
        if (q && ptv > 0 && B && sTot > 2 * Math.PI * ptv / (0.3 * 3.8) + 0.05) break;
      }
      return pts;
    };
    if (u < 1 && S.anim) {
      const k = clamp01(u / U_COLL);
      if (k < 1) { c.setLineDash([4, 5]); c.lineWidth = 2; c.strokeStyle = "rgba(142,164,255,.8)"; c.beginPath(); c.arc(cx, cy, Math.max(1, (1 - k) * 3.4 * s), 0, 7); c.stroke(); c.strokeStyle = "rgba(255,111,168,.8)"; c.beginPath(); c.arc(cx, cy, Math.max(1, (1 - k) * 2.6 * s), 0, 7); c.stroke(); c.setLineDash([]); }
      const fl = 1 - clamp01((u - U_COLL) / 0.2);
      if (u >= U_COLL && fl > 0) glow(c, cx, cy, 26 + 60 * (1 - fl), "#ffffff", fl);
      const sa = sprayAlpha(u);
      if (sa > 0) {
        if (!S.anim.cmsSpray) S.anim.cmsSpray = S.anim.spray.map((sp) => { const pts = helix(0, 0, sp.phi, sp.q, sp.pt, sp.rEnd); const g = finishGeo({ pts }); return g; });
        const kk = clamp01((u - U_COLL) / U_TRAVEL);
        c.strokeStyle = "#9aa3b8"; c.lineWidth = 1; c.globalAlpha = sa;
        for (const g of S.anim.cmsSpray) { const L = g.len * kk; c.beginPath(); c.moveTo(g.pts[0][0], g.pts[0][1]); for (let i = 1; i < g.pts.length && g.cum[i] <= L; i++) c.lineTo(g.pts[i][0], g.pts[i][1]); c.stroke(); }
        c.globalAlpha = 1;
      }
    }
    if (!ev) return;
    const LAYERS = [0.04, 0.07, 0.11, 0.16, 0.25, 0.33, 0.43, 0.55, 0.67, 0.79, 0.91, 1.05], MUST = [4.2, 5.1, 6.1, 7.1];
    const geos = geosFor(ev, `C${w}x${h}`, () => ev.final.map((f) => {
      const p = f.p4, seen = !!(f.det && f.det.seen), t = f.part.track;
      const q = Math.abs(f.part.charge) > 0.5 ? Math.sign(f.part.charge) : 0, ptv = FL.pt(p);
      const g = { f, col: colorOf(f), seen, dash: t === "gamma" || t === "n" ? [5, 4] : t === "nu" ? [1.5, 4] : [], w: seen ? 2 : 1.4, hits: [], t0: startU(f) };
      const muId = !!(f.det && f.det.muonId);
      const rStop = t === "mu" ? (muId ? 7.35 : 3.3) : t === "e" || t === "gamma" ? 1.5 : t === "nu" ? 7.6 : 2.4;
      const pend = [];
      g.pts = helix(f.vtx[0] / 1000, f.vtx[1] / 1000, Math.atan2(p.py, p.px), q, ptv, rStop, (r0, r1, i) => {
        if (q && seen) for (const L of LAYERS) if (r0 < L && r1 >= L) pend.push(["trk", i]);
        if (muId) for (const L of MUST) if (r0 < L && r1 >= L) pend.push(["mu", i]);
      });
      const last = g.pts.length - 1;
      if ((t === "e" || t === "gamma") && seen) pend.push(["ecal", last]);
      else if (t !== "mu" && t !== "nu" && (seen || (t === "n" && f.det && Math.abs(f.det.eta) < 3))) pend.push(["hcal", last]);
      g.hits = pend.map(([kind, i]) => ({ kind, i, x: g.pts[i][0], y: g.pts[i][1], E: p.E }));
      g.rz = (() => { const th = 2 * Math.atan(Math.exp(-FL.eta(p))), dirz = Math.cos(th), dirr = Math.sin(th); const Lmax = Math.min(dirr > 1e-6 ? Math.min(rStop, 7.4) / dirr : 99, Math.abs(dirz) > 1e-6 ? 10.5 / Math.abs(dirz) : 99); return [ZZ(dirz * Lmax), RR(dirr * Lmax)]; })();
      return finishGeo(g);
    }));
    drawGeos(c, geos, u);
    if (showRZ) for (const g of geos) {
      const k = u >= 1 ? 1 : clamp01((u - g.t0) * g.v / Math.max(1, g.len));
      if (k <= 0) continue;
      c.globalAlpha = g.seen ? 1 : 0.28; c.strokeStyle = g.col; c.lineWidth = g.seen ? 1.6 : 1.1; c.setLineDash(g.dash);
      c.beginPath(); c.moveTo(ZZ(0), RR(0)); c.lineTo(ZZ(0) + (g.rz[0] - ZZ(0)) * k, RR(0) + (g.rz[1] - RR(0)) * k); c.stroke();
      c.setLineDash([]); c.globalAlpha = 1;
    }
  }

  function drawVertexInset(c, w, h, ev, u = 1) {
    const heavy = ev.parts.filter((x) => x.end && x.flight > 1e-4);
    if (!heavy.length) return;
    const iw = Math.min(200, w * 0.32), ih = 104, ix = 10, iy = 10;
    c.fillStyle = "rgba(11,14,25,.92)"; c.fillRect(ix, iy, iw, ih); c.strokeStyle = "rgba(255,255,255,.2)"; c.strokeRect(ix, iy, iw, ih);
    const lhcb = S.det === "LHCb";
    const proj = (v) => (lhcb ? [v[2], v[0]] : [v[0], v[1]]);
    let maxd = 0.5; for (const x of heavy) { const [a, b] = proj(x.end); maxd = Math.max(maxd, Math.abs(a), Math.abs(b)); }
    const sc = (Math.min(iw, ih * 1.6) * 0.38) / maxd, ox = lhcb ? ix + 26 : ix + iw / 2, oy = iy + ih / 2 + 6;
    const PT = (v) => { const [a, b] = proj(v); return [ox + a * sc, oy - b * sc]; };
    c.save(); c.beginPath(); c.rect(ix, iy, iw, ih); c.clip();
    for (const f of ev.final) {
      const k = u >= 1 ? 1 : clamp01((u - startU(f)) / 0.12);
      if (k <= 0) continue;
      const [x0, y0] = PT(f.vtx), p = f.p4; const [dx, dy] = lhcb ? [p.pz, p.px] : [p.px, p.py]; const n = Math.hypot(dx, dy) || 1;
      c.strokeStyle = colorOf(f); c.globalAlpha = f.det && f.det.seen ? 0.95 : 0.3; c.lineWidth = 1.5;
      c.beginPath(); c.moveTo(x0, y0); c.lineTo(x0 + (dx / n) * iw * 0.45 * k, y0 - (dy / n) * iw * 0.45 * k); c.stroke();
    }
    c.globalAlpha = 1;
    for (const x of heavy) {
      const kids = x.children.map((i) => ev.parts[i]), tEnd = kids.length ? Math.min(...kids.map(startU)) : 1, tBeg = startU(x);
      const k = u >= 1 ? 1 : clamp01((u - tBeg) / Math.max(0.01, tEnd - tBeg));
      if (k <= 0) continue;
      const [a0, b0] = PT(x.vtx), [a1, b1] = PT(x.end), ax = a0 + (a1 - a0) * k, by = b0 + (b1 - b0) * k;
      c.strokeStyle = "#fff"; c.setLineDash([3, 3]); c.beginPath(); c.moveTo(a0, b0); c.lineTo(ax, by); c.stroke(); c.setLineDash([]);
      c.fillStyle = "#fff"; c.beginPath(); c.arc(ax, by, 2.6, 0, 7); c.fill();
      if (k >= 1 && u < 1) glow(c, a1, b1, 14, "#ffffff", 1 - clamp01((u - tEnd) / 0.08));
    }
    c.fillStyle = "#ffd6e6"; c.beginPath(); const [px, py] = PT([0, 0, 0]); c.arc(px, py, 3, 0, 7); c.fill();
    c.restore();
    const root = ev.parts[0];
    c.fillStyle = "#c9cfdd"; c.font = `11px ${FONT}`; c.textAlign = "left";
    c.fillText(`vertex zoom (${lhcb ? "z–x" : "x–y"}, mm)`, ix + 6, iy + 13);
    if (root.flight != null) c.fillText(`flight ${root.flight.toFixed(2)} mm · t = ${root.tTrue.toFixed(2)} ps`, ix + 6, iy + ih - 6);
  }

  // During a replay: the trigger decision and the decay, written on the display (so a recorded clip explains itself).
  function drawOverlay(c, w, h, ev, u) {
    const a = clamp01((u - 0.8) / 0.06);
    c.font = `600 13px ${FONT}`; c.textAlign = "center";
    if (a > 0) {
      const txt = ev.trigger ? `Trigger fired: ${ev.trigger}${ev.reco ? ` · m = ${ev.mass.toFixed(3)} GeV` : " · not fully reconstructed"}` : "No trigger: the event is not recorded";
      const tw = c.measureText(txt).width + 24, y = h - 40;
      const x = S.det === "CMS" ? Math.max(tw / 2 + 8, Math.min(Math.min(w * 0.38, w / 2), w - tw / 2 - 8 - (w > 540 ? Math.min(210, w * 0.3) + 12 : 0))) : w / 2;
      c.globalAlpha = a; c.fillStyle = ev.trigger ? "rgba(95,211,154,.18)" : "rgba(255,111,168,.16)"; c.strokeStyle = ev.trigger ? "rgba(95,211,154,.7)" : "rgba(255,111,168,.6)";
      c.beginPath(); c.roundRect(x - tw / 2, y - 16, tw, 26, 13); c.fill(); c.stroke();
      c.fillStyle = "#e8ebf4"; c.fillText(txt, x, y + 2); c.globalAlpha = 1;
    }
    if (!(S.anim && S.anim.rec)) return;
    // a recorded clip carries its own labels (the HTML legend and tag are not part of the video)
    c.font = `11px ${FONT}`; c.textAlign = "right"; c.fillStyle = "rgba(201,207,221,.8)";
    c.fillText(`Flavour Lab · ${plainName(ev.parts[0].id)} → ${ev.parts[0].children.map((i) => plainName(ev.parts[i].id)).join(" ")} · toy simulation`, w - 12, h - 10);
    c.fillText(S.det === "LHCb" ? "LHCb-like · top view (x–z) · toy geometry" : "CMS-like · transverse view (x–y) · toy geometry", w - 12, 18);
    c.textAlign = "left"; let x = 10;
    for (const [n, col] of [["μ", TRK.mu], ["e", TRK.e], ["π", TRK.pi], ["K", TRK.K], ["p", TRK.p], ["γ", TRK.gamma]]) { c.fillStyle = col; c.fillRect(x, h - 14, 12, 3); c.fillStyle = "rgba(201,207,221,.85)"; c.fillText(n, x + 15, h - 9); x += 34; }
  }

  // Lund string schematic for the hadronisation mission
  function drawString(c, w, h, had, t) {
    const cy = h * 0.46, cx = w / 2, span = Math.min(w * 0.42, 380);
    c.font = `13px ${FONT}`; c.textAlign = "center";
    if (!had) {
      c.fillStyle = "#a3a9ba"; c.fillText("Collide to produce a b b̄ pair and watch the colour string break.", cx, cy);
      return;
    }
    const e = (x) => 1 - Math.pow(1 - Math.min(Math.max(x, 0), 1), 3);
    const t1 = e(t / 0.45), t2 = e((t - 0.45) / 0.55);
    const dq = t < 0.45 ? span * 0.75 * t1 : span * 0.75 + span * 0.25 * t2;
    const qL = cx - dq, qR = cx + dq;
    const dot = (x, y, col, lab) => { c.fillStyle = col; c.beginPath(); c.arc(x, y, 9, 0, 7); c.fill(); c.fillStyle = "#0b0e19"; c.font = `600 12px ${FONT}`; c.fillText(lab, x, y + 4); };
    const zig = (xa, xb, amp, col) => { c.strokeStyle = col; c.lineWidth = 2; c.beginPath(); const n = Math.max(6, Math.floor((xb - xa) / 9)); for (let i = 0; i <= n; i++) { const x = xa + (xb - xa) * i / n, y = cy + (i % 2 ? amp : -amp); i ? c.lineTo(x, y) : c.moveTo(x, y); } c.stroke(); };
    // b (left) takes an antiquark (meson) or a u d diquark (Λb); b̄ (right) takes a quark or an anti-diquark
    const partL = (k) => ({ u: "ū", d: "d̄", s: "s̄", L: "ud" }[k]), partR = (k) => ({ u: "u", d: "d", s: "s", L: "ūd̄" }[k]);
    const kL = had.b.key, kR = had.bb.key;
    if (t < 0.45) {
      zig(qL + 10, qR - 10, 5 + 6 * t1, "#f2e27d");
      dot(qL, cy, "#ff6fa8", "b"); dot(qR, cy, "#8ea4ff", "b̄");
      c.fillStyle = "#a3a9ba"; c.font = `12px ${FONT}`; c.fillText("colour flux tube: energy grows ∝ κ·r", cx, cy - 28);
    } else {
      const bk1 = cx - span * 0.45, bk2 = cx + span * 0.45; // break points
      zig(bk1 + 16, bk2 - 16, 4, "rgba(242,226,125,.7)");
      const sep = 22 * t2;
      dot(qL, cy, "#ff6fa8", "b"); dot(bk1 - 14 - sep * 0.4, cy, "#c9cfdd", partL(kL));
      dot(qR, cy, "#8ea4ff", "b̄"); dot(bk2 + 14 + sep * 0.4, cy, "#c9cfdd", partR(kR));
      c.globalAlpha = t2; c.fillStyle = "#e8ebf4"; c.font = `600 15px ${FONT}`;
      c.fillText(plain(had.b.hadron), (qL + bk1 - 14) / 2, cy + 44);
      c.fillText(plain(had.bb.hadron), (qR + bk2 + 14) / 2, cy + 44);
      c.font = `12px ${FONT}`; c.fillStyle = "#a3a9ba"; c.fillText("light hadrons (π, K, …)", cx, cy + 44);
      c.globalAlpha = 1;
      c.fillStyle = "#a3a9ba"; c.fillText("the string breaks: q q̄ pairs tunnel out of the vacuum", cx, cy - 28);
    }
    c.fillStyle = "#59607a"; c.font = `11px ${FONT}`;
    c.fillText("Schematic, not to scale. P(q q̄) ∝ exp(−π m⊥²/κ), so s s̄ (and diquark) pairs are rarer.", cx, h - 14);
  }
  const PLAIN = { "B+": "B⁺", "B-": "B⁻", B0: "B⁰", B0bar: "B̄⁰", Bs0: "B⁰s", Bs0bar: "B̄⁰s", Lambdab0: "Λ⁰b", Lambdab0bar: "Λ̄⁰b" };
  const plain = (id) => PLAIN[id] || id;

  /* ================= missions ================= */
  const PDGm = (id) => P[id].mass;
  const MISSIONS = [];
  const M = (m) => { MISSIONS.push(m); return m; };
  const dkey = (mid, det) => (mid === "hadron" ? "any" : det);
  const acc = (mid) => { S.acc[mid] = S.acc[mid] || {}; const k = dkey(mid, S.det); if (!S.acc[mid][k]) S.acc[mid][k] = MISSIONS.find((m) => m.id === mid).newAcc(); return S.acc[mid][k]; };
  const accOf = (mid, det) => (S.acc[mid] || {})[dkey(mid, det)];

  // ---- 1. hadronisation
  M({
    id: "hadron", kicker: "QCD · confinement", title: "Why do we never see a free b quark?",
    goal: "Produce b b̄ pairs and watch them turn into hadrons. Count which b hadrons appear and compare with LHCb's measured production fractions.",
    newAcc: () => ({ pairs: 0, n: { u: 0, d: 0, s: 0, L: 0 }, tried: false }),
    objectives: [
      ["Produce 500 b b̄ pairs", (a) => a.pairs >= 500],
      ["Measure f<sub>s</sub>/(f<sub>u</sub>+f<sub>d</sub>) to better than ±0.015", (a) => { const r = ratio(a); return r && r.err < 0.015; }],
      ["Try to detect a free b quark", (a) => a.tried],
    ],
    notes: `<p>The colour field between a separating \\(b\\) and \\(\\bar b\\) is squeezed into a flux tube with roughly constant energy per unit length, the string tension \\(\\kappa \\approx 1\\,\\text{GeV/fm}\\). At large distances the static potential grows linearly, \\(V(r) \\simeq -\\tfrac{4}{3}\\tfrac{\\alpha_s}{r} + \\kappa r\\), so isolating a quark would cost unbounded energy.</p>
      <p>Before that happens the string breaks: a \\(q\\bar q\\) pair tunnels out of the vacuum. In the Lund model the probability is \\(\\propto \\exp(-\\pi m_\\perp^2/\\kappa)\\), which suppresses \\(s\\bar s\\) and diquark pairs. That is why \\(B_s\\) mesons and \\(\\Lambda_b\\) baryons are rarer than \\(B^+\\) and \\(B^0\\).</p>
      <p>Hadronisation is non-perturbative, so these fractions are measured, not computed. The game samples LHCb's values: \\(f_s/(f_u+f_d) = 0.122 \\pm 0.006\\) and \\(f_{\\Lambda_b}/(f_u+f_d) = 0.259 \\pm 0.018\\). The baryon fraction depends strongly on \\(p_T\\).</p>
      <p class="src">Source: LHCb, Phys. Rev. D 100 (2019) 031102 (13 TeV, p<sub>T</sub> 4–25 GeV, 2&lt;η&lt;5). The fractions do not depend on which detector you choose here.</p>`,
    collide(n) {
      const a = acc("hadron");
      for (let i = 0; i < n; i++) { const b = FL.hadronizeB(true), bb = FL.hadronizeB(false); a.pairs++; a.n[b.key]++; a.n[bb.key]++; S.lastHad = { b, bb }; }
      const hd = S.lastHad;
      $("#evinfo").innerHTML = `b → <b>${H(hd.b.hadron)}</b> (picked up ${hd.b.key === "L" ? "a u d diquark" : "a " + hd.b.key + "̄ antiquark"}) · b̄ → <b>${H(hd.bb.hadron)}</b>`;
    },
    animate: true,
    panel(el) {
      const a = acc("hadron"), tot = a.n.u + a.n.d + a.n.s + a.n.L, r = ratio(a);
      const rows = [["B<sup>+</sup>, B<sup>−</sup> (u)", "u"], ["B<sup>0</sup>, <span class=ovl>B</span><sup>0</sup> (d)", "d"], ["B<sup>0</sup><sub>s</sub>, <span class=ovl>B</span><sup>0</sup><sub>s</sub> (s)", "s"], ["Λ<sub>b</sub>, <span class=ovl>Λ</span><sub>b</sub> (ud)", "L"]];
      el.innerHTML = `<h3>b-hadron census</h3>
        <div class="bars">${rows.map(([lab, k]) => { const f = tot ? a.n[k] / tot : 0, e = FL.FRAG[k]; return `<div class="bar"><span>${lab}</span><span class="tr"><span class="fill" style="width:${(100 * f).toFixed(1)}%"></span><span class="exp" style="left:${(100 * e).toFixed(1)}%"></span></span><span class="num">${a.n[k]}</span></div>`; }).join("")}</div>
        <p class="hint">Bars: your counts. Pink ticks: LHCb's measured fractions.</p>
        <table class="kv"><tr><td>b b̄ pairs</td><td class="num">${a.pairs}</td></tr>
        <tr><td>f<sub>s</sub>/(f<sub>u</sub>+f<sub>d</sub>) measured</td><td class="num">${r ? `${r.v.toFixed(3)} ± ${r.err.toFixed(3)}` : "—"}</td></tr>
        <tr><td>LHCb 2019</td><td class="num">0.122 ± 0.006</td></tr></table>
        <button id="freeQ">Look for a free b quark</button><div id="freeQmsg"></div>`;
      $("#freeQ").onclick = () => {
        a.tried = true;
        $("#freeQmsg").innerHTML = `<div class="callout bad" style="margin-top:8px">Nothing to find. A bare b quark carries colour, and no detector has ever recorded a coloured object. Pulling the b away from the b̄ stores energy in the string until a q q̄ pair forms, so what reaches the detector is always a colour-singlet hadron. (Even the top quark, which decays before it can hadronise, is seen only through its decay products.)</div>`;
        refreshObjectives();
      };
    },
  });
  function ratio(a) { const ud = a.n.u + a.n.d; if (!ud || !a.n.s) return null; const v = a.n.s / ud; return { v, err: v * Math.sqrt(1 / a.n.s + 1 / ud) }; }

  // sideband-subtracted moments in a window (flat background)
  function peakStats(list, lo, hi, w0, w1) {
    const sb = list.filter((m) => (m >= lo && m < w0) || (m > w1 && m <= hi));
    const dens = sb.length / ((w0 - lo) + (hi - w1));
    const sr = list.filter((m) => m >= w0 && m <= w1), W = w1 - w0, c0 = (w0 + w1) / 2;
    const nS = sr.length - dens * W; if (nS < 5) return null;
    const sx = sr.reduce((a, m) => a + m, 0) - dens * W * c0;
    const sxx = sr.reduce((a, m) => a + m * m, 0) - dens * (w1 ** 3 - w0 ** 3) / 3;
    const mean = sx / nS, varr = Math.max(sxx / nS - mean * mean, 1e-12);
    return { nS, mean, sigma: Math.sqrt(varr), err: Math.sqrt(varr / nS) };
  }

  // ---- 2. J/psi
  M({
    id: "jpsi", kicker: "QED · quarkonium", title: "Find the J/ψ peak",
    goal: "Record prompt J/ψ → μ⁺μ⁻ decays, reconstruct the dimuon mass and measure the peak. Then do the same with the other detector and compare resolutions.",
    newAcc: () => ({ h: new Hist(2.9, 3.3, 80), m: [], gen: 0, reco: 0 }),
    objectives: [
      ["Reconstruct 200 J/ψ candidates", (a) => { const s = peakStats(a.m, 2.9, 3.3, 3.0, 3.2); return s && s.nS >= 200; }],
      ["Measure m(J/ψ) with statistical uncertainty below 2 MeV", (a) => { const s = peakStats(a.m, 2.9, 3.3, 3.0, 3.2); return s && s.err < 0.002; }],
      ["Compare: at least 100 candidates with both LHCb and CMS", () => ["LHCb", "CMS"].every((d) => { const a = accOf("jpsi", d); const s = a && peakStats(a.m, 2.9, 3.3, 3.0, 3.2); return s && s.nS >= 100; })],
    ],
    notes: `<p>The J/ψ is a \\(c\\bar c\\) state with \\(J^{PC} = 1^{--}\\), the quantum numbers of the photon. It lies below the \\(D\\bar D\\) threshold, so it cannot decay by the strong interaction while keeping its charm. Annihilation into hadrons needs three gluons (OZI suppression), which makes the state extremely narrow: the PDG width is about <span id="jpsiW"></span>.</p>
      <p>About 6% of the time it decays through a virtual photon to \\(e^+e^-\\) and another 6% to \\(\\mu^+\\mu^-\\): equal rates, as lepton universality requires (PDG: <span id="jpsiBR"></span>).</p>
      <p>The width of the peak you see is <em>detector resolution</em>, MeV-scale, not the keV-scale natural width. For a two-body decay, \\(\\sigma_m/m \\approx \\tfrac{1}{\\sqrt2}\\,\\sigma_p/p\\) per track. LHCb's forward spectrometer measures momenta to 0.5–1%, and the CMS barrel to about 1% for muons, worse in the endcaps.</p>`,
    collide(n) {
      const a = acc("jpsi");
      for (let i = 0; i < n; i++) {
        const ev = FL.simulate({ parent: "Jpsi", decay: ["mu+", "mu-"], prod: "prompt" }, S.det); a.gen++; keep(ev, n);
        if (ev.reco) { a.reco++; a.h.fill(ev.mass, true); a.m.push(ev.mass); for (let k = FL.poisson(0.35); k > 0; k--) { const x = 2.9 + 0.4 * FL.rnd(); a.h.fill(x, false); a.m.push(x); } }
      }
      evInfo(S.lastEv);
    },
    panel(el) {
      const a = acc("jpsi"), st = peakStats(a.m, 2.9, 3.3, 3.0, 3.2);
      const cmp = ["LHCb", "CMS"].map((d) => { const x = accOf("jpsi", d); const s = x && peakStats(x.m, 2.9, 3.3, 3.0, 3.2); return `<tr><td>${d}</td><td class="num">${s ? (1000 * s.sigma).toFixed(1) + " MeV" : "—"}</td></tr>`; }).join("");
      el.innerHTML = `<h3>Dimuon mass</h3><div class="hwrap"><canvas id="h1"></canvas></div>
        <label class="chk"><input type="checkbox" id="truth" ${S.truth ? "checked" : ""}> Show simulation truth (signal vs background)</label>
        <table class="kv">
          <tr><td>Signal (sideband-subtracted)</td><td class="num">${st ? st.nS.toFixed(0) : "—"}</td></tr>
          <tr><td>Peak position</td><td class="num">${st ? `${(1000 * st.mean).toFixed(1)} ± ${(1000 * st.err).toFixed(1)} MeV` : "—"}</td></tr>
          <tr><td>PDG ${DATA.edition}</td><td class="num">${(1000 * PDGm("Jpsi")).toFixed(3)} MeV</td></tr>
          <tr><td>Resolution σ</td><td class="num">${st ? (1000 * st.sigma).toFixed(1) + " MeV" : "—"}</td></tr>
          <tr><td>Efficiency (reco / produced)</td><td class="num">${a.gen ? (100 * a.reco / a.gen).toFixed(2) + " %" : "—"}</td></tr></table>
        <h3>Resolution by detector</h3><table class="kv">${cmp}</table>
        <p class="hint">Estimates use the window 3.0–3.2 GeV with a flat background taken from the sidebands. Background events are a <span class="toy">toy</span>.</p>`;
      drawHist($("#h1"), a.h, { xlabel: "m(μ⁺μ⁻) [GeV]", truth: S.truth, vline: PDGm("Jpsi"), vlabel: "PDG", band: [3.0, 3.2] });
      $("#truth").onchange = (e) => { S.truth = e.target.checked; renderPanel(); };
    },
  });

  // ---- 3. B+ lifetime
  const T0 = 0.3; // ps, toy displacement requirement
  M({
    id: "bplus", kicker: "Weak interaction · vertexing", title: "Measure the B⁺ lifetime",
    goal: "Reconstruct B⁺ → J/ψ K⁺ (J/ψ → μ⁺μ⁻), find the mass peak, then measure how long the B⁺ lives from its flight distance.",
    newAcc: () => ({ c: [], gen: 0, hyp: "pi", toggled: false }),
    objectives: [
      ["Select 300 B⁺ candidates in the mass window", (a) => sel(a).length >= 300],
      ["Measure τ(B⁺) with statistical precision better than 5%", (a) => { const f = tauFit(a); return f && f.err / f.tau < 0.05; }],
      ["At CMS, switch the kaon mass hypothesis and watch the peak move", () => { const a = accOf("bplus", "CMS"); return a && a.toggled; }],
    ],
    notes: `<p>At quark level this is \\(\\bar b \\to \\bar c\\, c\\, \\bar s\\): a tree-level \\(W\\) emission proportional to \\(V_{cb}V_{cs}^*\\sim\\lambda^2\\). The small \\(|V_{cb}|\\approx 0.04\\) is why b hadrons live about 1.5 ps, longer than charm hadrons despite the larger phase space (\\(\\Gamma \\propto G_F^2 m_b^5/192\\pi^3\\) in the spectator picture).</p>
      <p>The decay time comes from the flight distance: \\(t = L\\,m/|\\vec p|\\) (with \\(c=1\\)). Boosted B mesons fly millimetres to centimetres. A vertex detector measures \\(L\\), and the resolution \\(\\sigma_t\\) is about 45 fs at LHCb.</p>
      <p>Requiring a displaced vertex (here \\(t > ${T0}\\) ps) removes prompt background but sculpts the decay-time distribution. Because the exponential is memoryless, fitting only \\(t>t_0\\) still gives \\(\\hat\\tau = \\langle t - t_0\\rangle\\).</p>
      <p>CMS has no K/π identification at these momenta, so the analyst assigns a mass to the extra track. With the pion mass the peak slides down.</p><p>PDG: \\(\\tau(B^+)/\\tau(B^0)\\) = <span id="bratio"></span>. The difference is a \\(1/m_b^3\\) effect (Pauli interference) in the heavy-quark expansion.</p>`,
    collide(n) {
      const a = acc("bplus");
      for (let i = 0; i < n; i++) {
        const parent = FL.rnd() < 0.5 ? "B+" : "B-";
        const ev = FL.simulate({ parent, decay: parent === "B+" ? ["Jpsi", "K+"] : ["Jpsi", "K-"] }, S.det, { hyp: { K: S.det === "CMS" ? a.hyp : "K" } });
        a.gen++; keep(ev, n);
        if (ev.reco) {
          const mus = ev.final.filter((f) => f.part.track === "mu"), k = ev.final.find((f) => f.part.track === "K");
          const mm = mus.reduce((s, f) => FL.add4(s, f.det.p4), FL.v4(0, 0, 0, 0));
          a.c.push({ mm, kp: [k.det.p4.px, k.det.p4.py, k.det.p4.pz], t: ev.tReco, sig: true });
          for (let j = FL.poisson(0.4); j > 0; j--) { // toy prompt combinatorial background: J/ψ + random track
            const m = 5.0 + Math.min(0.6, FL.expo() / 2.5);
            a.c.push({ mFixed: m, t: (S.det === "LHCb" ? 0.045 : 0.07) * FL.gauss() + (FL.rnd() < 0.08 ? 0.35 * FL.expo() : 0), sig: false });
          }
        }
      }
      evInfo(S.lastEv);
    },
    panel(el) {
      const a = acc("bplus"), hm = new Hist(5.0, 5.6, 60), ht = new Hist(-0.5, 10, 42);
      const hypMass = S.det === "LHCb" ? PDGm("K+") : PDGm(a.hyp === "K" ? "K+" : "pi+");
      for (const c of a.c) { const m = massOf(c, hypMass); hm.fill(m, c.sig); }
      const s = sel(a); for (const c of s) ht.fill(c.t, c.sig);
      const f = tauFit(a);
      const curve = f ? Array.from({ length: 60 }, (_, i) => { const t = T0 + i * (10 - T0) / 59; return [t, f.n * (10.5 / 42) / f.tau * Math.exp(-(t - T0) / f.tau)]; }) : null;
      el.innerHTML = `<h3>B⁺ candidate mass</h3><div class="hwrap short"><canvas id="h1"></canvas></div>
        ${S.det === "CMS" ? `<div class="row"><span class="hint">Mass hypothesis for the extra track:</span><div class="seg"><button id="hpi" aria-pressed="${a.hyp === "pi"}">π</button><button id="hK" aria-pressed="${a.hyp === "K"}">K</button></div></div>` : `<p class="hint">LHCb's RICH identifies the kaon, so its mass is used automatically.</p>`}
        <h3>Decay time (window 5.22–5.34 GeV, t &gt; ${T0} ps)</h3><div class="hwrap short"><canvas id="h2"></canvas></div>
        <table class="kv"><tr><td>Selected candidates</td><td class="num">${s.length}</td></tr>
        <tr><td>Fitted τ(B⁺)</td><td class="num">${f ? `${f.tau.toFixed(3)} ± ${f.err.toFixed(3)} ps` : "—"}</td></tr>
        <tr><td>PDG ${DATA.edition}</td><td class="num">${(DATA.particles["B+"].tau_s * 1e12).toFixed(3)} ps</td></tr></table>`;
      drawHist($("#h1"), hm, { xlabel: "m(J/ψ h⁺) [GeV]", truth: S.truth, vline: PDGm("B+"), vlabel: "PDG", band: [5.22, 5.34] });
      drawHist($("#h2"), ht, { xlabel: "t [ps]", truth: S.truth, logy: true, curve });
      if (S.det === "CMS") {
        $("#hpi").onclick = () => { a.hyp = "pi"; a.toggled = true; renderPanel(); refreshObjectives(); };
        $("#hK").onclick = () => { a.hyp = "K"; a.toggled = true; renderPanel(); refreshObjectives(); };
      }
    },
  });
  function massOf(c, mh) { if (c.mFixed != null) return c.mFixed; const [x, y, z] = c.kp; const E = Math.sqrt(x * x + y * y + z * z + mh * mh); return FL.mass4(FL.add4(c.mm, FL.v4(E, x, y, z))); }
  function sel(a) { const mh = a === accOf("bplus", "LHCb") ? PDGm("K+") : PDGm(a.hyp === "K" ? "K+" : "pi+"); return a.c.filter((c) => { const m = massOf(c, mh); return m > 5.22 && m < 5.34 && c.t > T0; }); }
  function tauFit(a) { const s = sel(a); if (s.length < 20) return null; const tau = s.reduce((x, c) => x + (c.t - T0), 0) / s.length; return { tau, err: tau / Math.sqrt(s.length), n: s.length }; }

  // ---- 4. Bs -> mu mu
  const SIG_BB_FB = 5e11; // σ(pp→bb̄) ≈ 500 μb = 5×10¹¹ fb
  const ROC_K = 4; // toy selection: ε_B = ε_S^4
  M({
    id: "bsmumu", kicker: "Rare FCNC · discovery", title: "Discover B⁰s → μ⁺μ⁻",
    goal: "One B⁰s in about 300 million decays to two muons. First simulate signal to learn your detector's efficiency and mass resolution, then choose luminosity and selection, and run the experiment.",
    newAcc: () => ({ gen: 0, reco: 0, m: [], L: S.det === "LHCb" ? 9 : 100, eps: 0.35, c10: 1, exp: null, c10Tried: false, discovered: false }),
    objectives: [
      ["Simulate 2000 signal events (your Monte Carlo)", (a) => a.gen >= 2000],
      ["Observe B⁰s → μ⁺μ⁻ at 5σ or more in a pseudo-experiment", (a) => a.discovered],
      ["Run an experiment with C<sub>10</sub> ≠ C<sub>10</sub><sup>SM</sup> (new physics)", (a) => a.c10Tried],
    ],
    notes: `<p>\\(b\\to s\\mu^+\\mu^-\\) has no tree-level diagram in the SM: it proceeds through \\(Z\\)-penguin and \\(W\\)-box loops dominated by the top quark (\\(V_{tb}V_{ts}^*\\sim\\lambda^2\\)). For a pseudoscalar going to two leptons, angular momentum also forces a chirality flip, giving a factor \\(m_\\mu^2\\):</p>
      $$\\mathcal{B}(B_s\\to\\mu^+\\mu^-) = \\tau_{B_s}\\,\\frac{G_F^2\\alpha^2}{16\\pi^3}\\,|V_{tb}V_{ts}^*|^2 f_{B_s}^2\\, m_{B_s} m_\\mu^2 \\sqrt{1-\\frac{4m_\\mu^2}{m_{B_s}^2}}\\;|C_{10}|^2$$
      <p>This is at \\(t=0\\); the measured, time-integrated rate carries an extra \\(1/(1-y_s)\\). The only hadronic input is the decay constant \\(f_{B_s}\\) from lattice QCD, which makes the mode theoretically clean. Left-handed semileptonic SMEFT operators shift \\(C_9 = -C_{10}\\), so this decay constrains them directly.</p>
      <p>SM prediction: \\((3.66\\pm0.14)\\times10^{-9}\\). PDG ${DATA.edition} average: <span id="bsBR"></span>. The game scales the rate by \\(|C_{10}/C_{10}^{\\rm SM}|^2\\).</p>
      <p class="src">Yield: \\(N = L\\,\\sigma_{b\\bar b}\\cdot 2 f_s\\cdot\\mathcal{B}\\cdot\\varepsilon\\), with \\(\\sigma_{b\\bar b}\\approx 500\\,\\mu\\)b and \\(f_s\\) from LHCb. Background is a <span class="toy">toy</span>, set so that 9 fb⁻¹ at LHCb gives about the 14% statistical precision of LHCb's 2021 result, B = (3.09<sup>+0.46</sup><sub>−0.43</sub>) × 10⁻⁹. SM value as quoted in that paper (arXiv:2108.09284).</p>`,
    collide(n) {
      const a = acc("bsmumu");
      for (let i = 0; i < n; i++) {
        const parent = FL.rnd() < 0.5 ? "Bs0" : "Bs0bar";
        const ev = FL.simulate({ parent, decay: ["mu+", "mu-"] }, S.det); a.gen++; keep(ev, n);
        if (ev.reco) { a.reco++; a.m.push(ev.mass); }
      }
      evInfo(S.lastEv);
    },
    panel(el) {
      const a = acc("bsmumu");
      const eff = a.gen ? a.reco / a.gen : 0, effErr = a.gen ? Math.sqrt(Math.max(eff * (1 - eff), 1e-9) / a.gen) : 0;
      const sm = robustSigma(a.m) || (S.det === "LHCb" ? 0.026 : 0.08);
      const BR = FL.findDecay("Bs0", ["mu+", "mu-"]).value * a.c10 ** 2;
      const nBs = a.L * SIG_BB_FB * 2 * FL.FRAG.s;
      const S0 = nBs * BR * eff, Sx = S0 * a.eps * 0.954;
      const W = 4 * sm * 1000; // MeV
      const Bx = FL.DET[S.det].bkgDensity * a.L * W * Math.pow(a.eps, ROC_K); // toy: per fb⁻¹ per MeV before selection
      const Z = FL.zAsimov(Sx, Bx);
      const ready = a.gen >= 200 && a.reco >= 5;
      el.innerHTML = `<h3>Your detector, from simulation</h3>
        <table class="kv"><tr><td>Signal events simulated</td><td class="num">${a.gen}</td></tr>
        <tr><td>Efficiency ε (trigger × acceptance × reco)</td><td class="num">${a.gen ? `${(100 * eff).toFixed(2)} ± ${(100 * effErr).toFixed(2)} %` : "—"}</td></tr>
        <tr><td>Mass resolution σ<sub>m</sub></td><td class="num">${a.m.length > 10 ? (1000 * sm).toFixed(1) + " MeV" : "—"}</td></tr></table>
        <h3>Plan the experiment</h3>
        <div class="slider"><label for="sL">Integrated luminosity</label><span class="num">${a.L < 1 ? a.L.toFixed(2) : a.L.toFixed(1)} fb⁻¹</span><input id="sL" type="range" min="-1" max="2.6" step="0.01" value="${Math.log10(a.L)}"></div>
        <div class="row"><button id="pL9">LHCb Run 1+2: 9 fb⁻¹</button></div>
        <div class="slider"><label for="sE">Selection: signal efficiency kept</label><span class="num">${(100 * a.eps).toFixed(0)} %</span><input id="sE" type="range" min="0.05" max="1" step="0.01" value="${a.eps}"></div>
        <div class="slider"><label for="sC">C<sub>10</sub> / C<sub>10</sub><sup>SM</sup> (new physics)</label><span class="num">${a.c10.toFixed(2)}</span><input id="sC" type="range" min="0.5" max="1.5" step="0.01" value="${a.c10}"></div>
        <table class="kv"><tr><td>B⁰s + B̄⁰s produced</td><td class="num">${sci(nBs, 2)}</td></tr>
        <tr><td>Branching fraction used</td><td class="num">${sci(BR, 2)}</td></tr>
        <tr><td>Expected signal in ±2σ<sub>m</sub></td><td class="num">${ready ? Sx.toFixed(1) : "—"}</td></tr>
        <tr><td>Expected background in ±2σ<sub>m</sub> <span class="toy">toy</span></td><td class="num">${ready ? Bx.toFixed(1) : "—"}</td></tr>
        <tr><td>Expected significance</td><td class="num"><b>${ready ? Z.toFixed(1) + " σ" : "—"}</b></td></tr></table>
        <button class="primary" id="runExp" ${ready ? "" : "disabled"}>Run the experiment</button>
        ${ready ? "" : `<p class="hint">Simulate at least 200 signal events first: you need to know your efficiency and resolution before you can plan.</p>`}
        <div id="expOut"></div>`;
      const upd = () => { renderPanel(); };
      $("#sL").oninput = (e) => { a.L = 10 ** +e.target.value; upd(); };
      $("#pL9").onclick = () => { a.L = 9; upd(); };
      $("#sE").oninput = (e) => { a.eps = +e.target.value; upd(); };
      $("#sC").oninput = (e) => { a.c10 = +e.target.value; upd(); };
      $("#runExp").onclick = () => {
        // pseudo-experiment in 5.0–5.8 GeV
        const dens = Bx / W; // per MeV
        const nb = FL.poisson(dens * 800), ns = FL.poisson(S0 * a.eps);
        const h = new Hist(5.0, 5.8, 40), mBs = PDGm("Bs0");
        for (let i = 0; i < nb; i++) h.fill(5.0 + 0.8 * FL.rnd(), false);
        for (let i = 0; i < ns; i++) h.fill(mBs + sm * FL.gauss(), true);
        let nObs = 0; for (let i = 0; i < h.nb; i++) { const x = h.x(i); if (Math.abs(x - mBs) < 2 * sm) nObs += h.s[i] + h.b[i]; }
        const bExp = dens * W, zObs = nObs > bExp ? FL.zAsimov(nObs - bExp, bExp) : 0;
        a.exp = { h, nObs, bExp, zObs, L: a.L };
        if (zObs >= 5) a.discovered = true;
        if (Math.abs(a.c10 - 1) > 0.02) a.c10Tried = true;
        renderExp(a); refreshObjectives();
      };
      if (a.exp) renderExp(a);
    },
  });
  function renderExp(a) {
    const out = $("#expOut"); if (!out) return;
    const e = a.exp;
    out.innerHTML = `<h3 style="margin-top:.6rem">Your data, ${e.L.toFixed(1)} fb⁻¹</h3><div class="hwrap short"><canvas id="h3"></canvas></div>
      <div class="callout ${e.zObs >= 5 ? "" : "bad"}"><span class="big">${e.zObs.toFixed(1)} σ</span><br>${e.nObs} candidates in the window, ${e.bExp.toFixed(1)} expected from background.
      ${e.zObs >= 5 ? "That is an observation." : e.zObs >= 3 ? "Evidence, not yet an observation." : "Not significant yet. More luminosity or a smarter selection?"}</div>`;
    drawHist($("#h3"), e.h, { xlabel: "m(μ⁺μ⁻) [GeV]", truth: S.truth, vline: PDGm("Bs0"), vlabel: "B⁰s" });
  }
  function robustSigma(m) { if (m.length < 10) return null; const s = [...m].sort((x, y) => x - y); const q = (p) => s[Math.floor(p * (s.length - 1))]; return (q(0.8413) - q(0.1587)) / 2; }

  // For single collisions show what happened; for batches show the last reconstructed event, if any.
  let batchShown = false;
  function keep(ev, n) { if (n === 1) { S.lastEv = ev; return; } if (ev.reco || !batchShown) { S.lastEv = ev; batchShown = !!ev.reco; } }

  /* ================= event info line ================= */
  function evInfo(ev) {
    if (!ev) return;
    const root = ev.parts[0], p = FL.pmag(root.p4), et = FL.eta(root.p4);
    const chain = root.children.map((i) => H(ev.parts[i].id)).join(" ");
    let why = "";
    if (!ev.reco) {
      const lost = ev.final.find((f) => f.part.track !== "nu" && f.det && !f.det.seen);
      if (lost) why = `${H(lost.id)} ${lost.det.why}`;
      else if (!ev.muOK) why = "a muon did not reach the muon system";
      else if (!ev.pidOK) why = "a hadron was misidentified by the RICH";
      else if (!ev.trigger) why = "the trigger did not fire";
      else if (ev.missing) why = "a neutrino escaped: the mass cannot be reconstructed";
    }
    $("#evinfo").innerHTML = `<b>${H(root.id)}</b> → ${chain} · p = ${p.toFixed(1)} GeV · η = ${f2(et)}${root.flight == null ? "" : root.part.ctau > 0 ? ` · flight ${root.flight.toFixed(2)} mm` : " · decays promptly"}<br>` +
      (ev.reco ? `Trigger: ${esc(ev.trigger)} · reconstructed m = <b class="num">${ev.mass.toFixed(4)} GeV</b>` : `<span style="color:var(--bad)">Not reconstructed:</span> ${why || "—"}`);
    $("#evd").setAttribute("aria-label", `Event display: ${root.id} decay, ${ev.reco ? "reconstructed" : "not reconstructed"}`);
  }

  /* ================= sandbox ================= */
  const PARENTS = [
    ["Beauty", ["B+", "B-", "B0", "B0bar", "Bs0", "Bs0bar", "Bc+", "Lambdab0", "Lambdab0bar", "Xib-", "Xib0"]],
    ["Charm", ["D0", "D0bar", "D+", "D-", "Ds+", "Ds-", "D*+", "D*0", "Ds*+", "Lambdac+", "Xic+", "Xic0", "Omegac0"]],
    ["Quarkonia", ["etac", "Jpsi", "chic1", "psi2S", "Upsilon1S", "Upsilon2S", "Upsilon3S"]],
    ["Light mesons", ["K+", "K-", "K0S", "K0L", "K*0", "K*+", "pi+", "pi0", "eta", "etap", "rho0", "omega", "phi"]],
    ["Hyperons & nucleons", ["Lambda", "Sigma+", "Sigma0", "Sigma-", "Xi0", "Xi-", "Omega-", "n", "p"]],
    ["Leptons", ["tau-", "mu-"]], ["Quarks (try it)", ["b", "c", "t"]]];
  const PALETTE = [
    ["Leptons", ["e-", "e+", "mu-", "mu+", "tau-", "tau+", "nu_e", "nu_ebar", "nu_mu", "nu_mubar", "nu_tau", "nu_taubar"]],
    ["Photon & light mesons", ["gamma", "pi+", "pi-", "pi0", "eta", "etap", "rho0", "rho+", "rho-", "omega", "phi"]],
    ["Strange mesons", ["K+", "K-", "K0S", "K0L", "K*0", "K*0bar", "K*+", "K*-"]],
    ["Baryons", ["p", "pbar", "n", "nbar", "Lambda", "Lambdabar", "Sigma+", "Sigma-", "Sigma0", "Xi-", "Xi0", "Omega-"]],
    ["Charm", ["D0", "D0bar", "D+", "D-", "Ds+", "Ds-", "D*+", "D*-", "D*0", "D*0bar", "Lambdac+", "Lambdacbar-"]],
    ["Quarkonia", ["etac", "Jpsi", "chic1", "psi2S", "Upsilon1S"]],
    ["Beauty", ["B+", "B-", "B0", "B0bar", "Bs0", "Bs0bar"]],
    ["Quarks & gluon (confinement test)", ["u", "ubar", "d", "dbar", "s", "sbar", "c", "cbar", "b", "bbar", "g"]],
  ];
  const EXAMPLES = [["Bs0", ["mu+", "mu-"]], ["B+", ["Jpsi", "K+"]], ["B+", ["K+", "e+", "mu-"]], ["Jpsi", ["gamma", "gamma"]], ["B+", ["bbar", "u"]], ["p", ["e+", "pi0"]], ["B0", ["K+", "pi-"]], ["D0", ["K+", "K-"]], ["tau-", ["mu-", "nu_mubar", "nu_tau"]], ["B+", ["K+", "nu_e", "nu_ebar"]], ["Jpsi", ["p", "pbar"]], ["pi0", ["gamma", "gamma", "gamma"]], ["Xi-", ["Lambda", "pi-"]], ["D*+", ["D0", "pi+"]], ["mu-", ["e-", "gamma"]], ["Lambdab0", ["Jpsi", "p", "K-"]]];

  function buildSandbox() {
    const sel = $("#sbParent");
    sel.innerHTML = PARENTS.map(([g, ids]) => `<optgroup label="${esc(g)}">${ids.map((id) => `<option value="${id}">${esc(plainName(id))}</option>`).join("")}</optgroup>`).join("");
    sel.value = S.sb.parent;
    sel.onchange = () => { S.sb.parent = sel.value; S.sb.acc = null; $("#sbFilter").value = ""; renderSandbox(); };
    $("#sbFilter").oninput = () => renderDecayList();
    $("#sbPalette").innerHTML = PALETTE.map(([g, ids]) => `<div class="grp">${esc(g)}</div><div class="chips">${ids.map((id) => `<button class="chip ${P[id].colour !== 1 ? "q" : ""}" data-add="${id}" aria-label="Add ${esc(plainName(id))}">${H(id)}</button>`).join("")}</div>`).join("");
    $("#sbPalette").onclick = (e) => { const b = e.target.closest("[data-add]"); if (!b) return; if (S.sb.ds.length >= 6) return; S.sb.ds.push(b.dataset.add); S.sb.acc = null; renderSandbox(); };
    $("#sbClear").onclick = () => { S.sb.ds = []; S.sb.acc = null; renderSandbox(); };
    $("#sbExamples").innerHTML = EXAMPLES.map(([p, d], i) => `<button data-ex="${i}">${H(p)} → ${d.map(H).join(" ")}</button>`).join("");
    $("#sbExamples").onclick = (e) => { const b = e.target.closest("[data-ex]"); if (!b) return; const [p, d] = EXAMPLES[+b.dataset.ex]; S.sb.parent = p; S.sb.ds = d.slice(); sel.value = p; S.sb.acc = null; $("#sbFilter").value = ""; renderSandbox(); };
  }
  const brShort = (d) => {
    if (d.value == null) return "";
    const v = d.value, e = Math.floor(Math.log10(Math.abs(v))), sup = (n) => minus(String(n)).replace(/[−0-9]/g, (ch) => "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"["−0123456789".indexOf(ch)]);
    const num = v >= 0.01 ? `${(100 * v).toPrecision(v >= 0.1 ? 3 : 2)}%` : `${(v / 10 ** e).toFixed(1)}×10${sup(e)}`;
    return (d.limit ? "< " : "") + num;
  };
  function renderDecayList() {
    const par = S.sb.parent, all = FL.decaysOf(par), q = ($("#sbFilter").value || "").trim().toLowerCase();
    const terms = q.split(/\s+/).filter(Boolean);
    const list = all.filter((d) => { if (!terms.length) return true; const txt = d.daughters.map(plainName).join(" ").toLowerCase() + " " + d.daughters.join(" ").toLowerCase(); return terms.every((t) => txt.includes(t)); });
    const show = list.slice(0, 80);
    $("#sbDecH").innerHTML = `Measured decays of ${H(par)}`;
    $("#sbDecays").innerHTML = show.length ? show.map((d, i) => `<button class="${d.limit ? "lim" : ""}" data-dec="${i}" title="PDG ${esc(d.pdgid)}${d.note ? " · " + esc(d.note) : ""}"><span>${d.daughters.map(H).join(" ")}</span><span class="br">${brShort(d)}</span></button>`).join("") : `<p class="hint">${all.length ? "No mode matches the filter." : "The PDG lists no exclusive mode for this parent that the game can show."}</p>`;
    $("#sbDecN").textContent = all.length ? `${list.length} of ${all.length} PDG modes${list.length > show.length ? `, first ${show.length} shown: type to filter` : ""}. Click one to load it; upper limits in amber.` : "";
    $("#sbDecays").onclick = (e) => { const b = e.target.closest("[data-dec]"); if (!b) return; S.sb.ds = show[+b.dataset.dec].daughters.slice(); S.sb.acc = null; renderSandbox(false); };
  }
  function plainName(id) { const d = document.createElement("div"); d.innerHTML = H(id).replace(/<span class="ovl">(.*?)<\/span>/g, "$1̄"); return d.textContent; }
  function renderSandbox(list = true) {
    if (list) renderDecayList();
    $("#sbChosen").innerHTML = `<b>${H(S.sb.parent)}</b><span class="arrow">→</span>` + (S.sb.ds.length ? S.sb.ds.map((id, i) => `<button data-rm="${i}" aria-label="Remove ${esc(plainName(id))}">${H(id)} ×</button>`).join("") : `<span class="hint">empty</span>`);
    $("#sbChosen").onclick = (e) => { const b = e.target.closest("[data-rm]"); if (!b) return; S.sb.ds.splice(+b.dataset.rm, 1); S.sb.acc = null; renderSandbox(); };
    renderPanel();
  }
  function sandboxPanel(el) {
    const r = FL.check(S.sb.parent, S.sb.ds);
    const V = { allowed: "Allowed", suppressed: "Allowed, but suppressed", forbidden: "Forbidden", "forbidden-sm": "Forbidden in the Standard Model: a new-physics search", incomplete: "Choose a final state" }[r.verdict];
    const canSim = r.verdict === "allowed" || r.verdict === "suppressed" || r.verdict === "forbidden-sm";
    const a = S.sb.acc;
    el.innerHTML = `<h3>Verdict</h3><div class="verdict ${r.verdict === "incomplete" ? "" : r.verdict}">${V}${r.tags.length ? `<div style="font-weight:500;font-size:.85rem;margin-top:2px">${r.tags.map(esc).join(" · ")}</div>` : ""}</div>
      ${r.verdict !== "incomplete" ? `<ul class="checks">${r.checks.map((c) => `<li><span class="ic ${c.ok ? "ok" : c.level}">${c.ok ? "✓" : "✗"}</span><span>${esc(c.name)}<small>${c.detail}</small></span></li>`).join("")}</ul>
      <table class="kv"><tr><td>Interaction</td><td>${esc(r.interaction || "—")}</td></tr></table>
      <p style="font-size:.9rem;margin:.4rem 0">${r.process || ""}</p>${r.notes.map((n) => `<p class="hint">${n}</p>`).join("")}
      <div class="callout" style="margin:.4rem 0">${r.pdg ? `PDG ${DATA.edition}: B = ${pdgBR(r.pdg)} <span class="hint">[${esc(r.pdg.pdgid)}${r.pdg.conjugate ? ", charge conjugate" : ""}]</span>${r.pdg.note ? `<br><span class="hint">${esc(r.pdg.note)}</span>` : ""}` : `Not among the ${FL.nDecays()} PDG ${DATA.edition} modes imported into this game.`}</div>` : ""}
      <div class="row"><button class="primary" id="sbSim1" ${canSim ? "" : "disabled"}>Simulate 1</button><button id="sbSim500" ${canSim ? "" : "disabled"}>Simulate 500</button></div>
      ${r.verdict === "forbidden-sm" ? `<p class="hint">Simulated as if new physics allowed it, to see what the signal would look like.</p>` : ""}
      ${a ? `<h3 style="margin-top:.5rem">Visible invariant mass</h3><div class="hwrap short"><canvas id="h1"></canvas></div>
      <table class="kv"><tr><td>Decays simulated</td><td class="num">${a.n}</td></tr><tr><td>${a.miss ? "Visible products reconstructed" : "Fully reconstructed"} (${S.det})</td><td class="num">${a.n ? (100 * a.reco / a.n).toFixed(1) : 0} %</td></tr>
      <tr><td>With an invisible neutrino</td><td class="num">${a.n ? (100 * a.miss / a.n).toFixed(0) : 0} %</td></tr></table>
      ${a.miss ? `<p class="hint">Neutrinos escape, so the visible mass falls short of the parent mass and the decay cannot be closed kinematically. At a hadron collider the initial momentum is unknown. At an e⁺e⁻ B factory such as Belle II, where the other B in the event can be reconstructed, decays like B → Kνν̄ become measurable.</p>` : ""}` : ""}`;
    if (canSim) { $("#sbSim1").onclick = () => sbRun(1); $("#sbSim500").onclick = () => sbRun(500); }
    if (a) drawHist($("#h1"), a.h, { xlabel: "visible mass [GeV]", vline: P[S.sb.parent].mass, vlabel: "parent mass" });
  }
  // For the display only: the same decay with the parent aimed into the detector's acceptance.
  function displayEvent(par) {
    const inAcc = (p4) => { const e = FL.eta(p4); return S.det === "LHCb" ? e > 2.3 && e < 4.6 : Math.abs(e) < 2.2; };
    for (let k = 0; k < 200; k++) {
      const p4 = FL.produce(par, FL.prodKind(par));
      if (!inAcc(p4) || FL.pt(p4) < 2) continue;
      const ev = FL.simulate({ parent: par, decay: S.sb.ds.slice(), forceDecay: true, p4 }, S.det, { hyp: { K: "K", p: "p" } });
      if (ev.final.length) return ev;
    }
    return null;
  }
  function sbRun(n) {
    const par = S.sb.parent, M0 = P[par].mass;
    if (!S.sb.acc) S.sb.acc = { n: 0, reco: 0, miss: 0, h: new Hist(0, Math.max(0.5, M0 * 1.15), 60) };
    const a = S.sb.acc;
    let shown = null;
    for (let i = 0; i < n; i++) {
      const ev = FL.simulate({ parent: par, decay: S.sb.ds.slice(), forceDecay: true }, S.det, { hyp: { K: "K", p: "p" } });
      if (n === 1 && ev.final.length && !ev.final.some((f) => f.det && f.det.seen)) shown = displayEvent(par);
      if (!ev.final.length) { $("#evinfo").innerHTML = ev.parts[0].blocked ? "Below threshold: the daughters are heavier than the parent." : "This decay cannot be simulated."; return; }
      a.n++; keep(ev, n);
      if (ev.missing) a.miss++;
      if (ev.allSeen && ev.mass != null) { a.h.fill(ev.mass, true); if (ev.reco) a.reco++; }
    }
    if (shown) S.lastEv = shown;
    evInfo(S.lastEv); renderPanel();
    if (shown) $("#evinfo").insertAdjacentHTML("beforeend", `<br><span class="hint">That decay missed the detector; the one shown was chosen inside its acceptance for the display and is not counted.</span>`);
    if (n === 1) startReplay(); else { S.anim = null; cancelAnimationFrame(anim); drawDisplay(); const t = SND.now(); if (t != null) SND.batch(t); }
  }

  /* ================= sound (Web Audio, synthesised: no audio files) ================= */
  const SND = (() => {
    let ac = null, out = null, dest = null, nbuf = null, on = store.get("sound", true);
    function ctx() {
      if (!on) return null;
      try {
        if (!ac) {
          const AC = window.AudioContext || window.webkitAudioContext; if (!AC) return null;
          ac = new AC(); out = ac.createGain(); out.gain.value = 0.6;
          const comp = ac.createDynamicsCompressor(); out.connect(comp); comp.connect(ac.destination);
        }
        if (ac.state === "suspended") ac.resume();
        return ac;
      } catch (e) { return null; }
    }
    const env = (g, t, a, d, pk) => { g.gain.setValueAtTime(0.0001, t); g.gain.exponentialRampToValueAtTime(Math.max(pk, 0.0002), t + a); g.gain.exponentialRampToValueAtTime(0.0001, t + a + d); };
    function tone(f, t, a, d, pk, type = "sine", f2) {
      const o = ac.createOscillator(), g = ac.createGain(); o.type = type; o.frequency.setValueAtTime(f, t);
      if (f2) o.frequency.exponentialRampToValueAtTime(f2, t + a + d);
      env(g, t, a, d, pk); o.connect(g); g.connect(out); o.start(t); o.stop(t + a + d + 0.05);
    }
    function noise(t, dur, pk, freq, q = 1, type = "bandpass", f2) {
      if (!nbuf) { nbuf = ac.createBuffer(1, ac.sampleRate, ac.sampleRate); const d = nbuf.getChannelData(0); for (let i = 0; i < d.length; i++) d[i] = Math.random() * 2 - 1; }
      const src = ac.createBufferSource(), bq = ac.createBiquadFilter(), g = ac.createGain(); src.buffer = nbuf;
      bq.type = type; bq.frequency.setValueAtTime(freq, t); if (f2) bq.frequency.exponentialRampToValueAtTime(f2, t + dur); bq.Q.value = q;
      env(g, t, 0.006, dur, pk); src.connect(bq); bq.connect(g); g.connect(out); src.start(t); src.stop(t + dur + 0.05);
    }
    const play = (fn) => (...a) => { if (ctx()) try { fn(...a); } catch (e) { /* audio is optional */ } };
    return {
      get on() { return on; },
      set(v) { on = v; store.set("sound", v); if (ac) (v ? ac.resume() : ac.suspend()); },
      now() { const a = ctx(); return a ? a.currentTime : null; },
      stream() { const a = ctx(); if (!a) return null; if (!dest) { dest = a.createMediaStreamDestination(); out.connect(dest); } return dest.stream; },
      // bunches approaching, then the collision: a rising hiss, a filtered burst and a low thump
      collide: play((t) => { noise(Math.max(ac.currentTime, t - 0.3), 0.3, 0.035, 500, 0.8, "bandpass", 3000); noise(t, 0.55, 0.16, 2200, 0.6, "lowpass", 110); tone(72, t, 0.004, 0.5, 0.32, "sine", 36); }),
      hit: play((t, k = 0) => tone(1450 + 230 * (k % 5), t, 0.002, 0.04, 0.03, "triangle")),
      rich: play((t) => tone(2300, t, 0.01, 0.2, 0.016, "sine", 3100)),
      calo: play((t, big) => { noise(t, big ? 0.34 : 0.22, big ? 0.13 : 0.08, big ? 240 : 450, 0.8, "lowpass", 90); tone(big ? 92 : 140, t, 0.004, 0.26, big ? 0.11 : 0.07, "sine", 58); }),
      muon: play((t, i) => { const f = [659.25, 783.99, 987.77, 1318.51][i % 4]; tone(f, t, 0.004, 0.75, 0.06); tone(f * 2.01, t, 0.004, 0.35, 0.018); }),
      trigger: play((t, ok) => { if (ok) { tone(783.99, t, 0.01, 0.5, 0.07, "triangle"); tone(1174.66, t + 0.12, 0.01, 0.75, 0.07, "triangle"); } else tone(196, t, 0.01, 0.3, 0.05, "square", 150); }),
      // the detector hall: a low two-oscillator hum under the replay
      hum: play((t, dur) => { [55, 55.35, 110.2].forEach((f, i) => { const o = ac.createOscillator(), g = ac.createGain(), pk = i === 2 ? 0.008 : 0.022; o.frequency.value = f; g.gain.setValueAtTime(0.0001, t); g.gain.exponentialRampToValueAtTime(pk, t + 0.35); g.gain.setValueAtTime(pk, t + dur - 0.6); g.gain.exponentialRampToValueAtTime(0.0001, t + dur); o.connect(g); g.connect(out); o.start(t); o.stop(t + dur + 0.05); }); }),
      stretch: play((t, dur) => tone(98, t, dur * 0.92, 0.08, 0.05, "sawtooth", 294)),
      snap: play((t) => { noise(t, 0.12, 0.11, 2600, 1.2); tone(523.25, t, 0.005, 0.55, 0.06, "triangle"); tone(659.25, t + 0.06, 0.005, 0.5, 0.04, "triangle"); }),
      batch: play((t) => noise(t, 0.25, 0.05, 900, 0.6, "lowpass", 200)),
    };
  })();

  /* ================= replay ================= */
  const reduced = () => matchMedia("(prefers-reduced-motion: reduce)").matches;
  function scheduleSounds(ev) {
    const t0 = SND.now(); if (t0 == null) return;
    const T = (u) => t0 + 0.04 + u * ANIM_MS / 1000;
    SND.hum(T(0), ANIM_MS / 1000 + 0.4);
    SND.collide(T(U_COLL));
    const geos = ev._geo ? ev._geo.list : [];
    const hits = []; geos.forEach((g) => g.hits.forEach((hh) => hits.push(hh)));
    hits.sort((a, b) => a.u - b.u);
    const trk = hits.filter((hh) => hh.kind === "trk"), keep = Math.max(1, Math.ceil(trk.length / 30));
    trk.forEach((hh, i) => { if (i % keep === 0) SND.hit(T(hh.u), i); });
    let lastRich = -1;
    hits.forEach((hh) => {
      if (hh.kind === "rich" && hh.u - lastRich > 0.03) { SND.rich(T(hh.u)); lastRich = hh.u; }
      else if (hh.kind === "ecal" || hh.kind === "hcal") SND.calo(T(hh.u), hh.kind === "hcal");
      else if (hh.kind === "mu") SND.muon(T(hh.u), hh.ord || 0);
    });
    SND.trigger(T(0.8), !!ev.trigger);
  }
  function startReplay(done) {
    cancelAnimationFrame(anim);
    if (!S.lastEv) { if (done) done(); return; }
    if (reduced()) { S.anim = null; drawDisplay(); const t = SND.now(); if (t != null) SND.trigger(t + 0.05, !!S.lastEv.trigger); if (done) done(); return; }
    S.anim = { u: 0, spray: makeSpray(), rec: !!(done && done.rec) }; S.trigShown = null;
    drawDisplay(); // builds the track geometry and hit times for this canvas
    const ev = S.lastEv;
    if (ev._geo) ev._geo.list.forEach((g) => { let n = 0; g.hits.forEach((hh) => { if (hh.kind === "mu") hh.ord = n++; }); });
    scheduleSounds(ev);
    const t0 = performance.now();
    const step = (now) => {
      if (S.lastEv !== ev || !S.anim) { S.anim = null; return; }
      S.anim.u = Math.min(1, (now - t0) / ANIM_MS);
      drawDisplay();
      if (S.anim.u < 1) anim = requestAnimationFrame(step);
      else { S.anim = null; S.trigShown = ev; drawDisplay(); if (done) done(); }
    };
    anim = requestAnimationFrame(step);
  }
  // Inside a Claude artifact the page saves files through the downloads capability; on the website, a plain link.
  let DL = null;
  try { if (window.claude && typeof window.claude.use === "function") window.claude.use("downloads").then((d) => { DL = d; }, () => {}); } catch (e) { /* not in an artifact */ }
  // Record the replay of the current event as a short video (canvas + synthesised sound), where the browser allows it.
  function recordClip() {
    const link = $("#clipLink"), note = (m) => { $("#evinfo").innerHTML = m; };
    if (!S.lastEv) { note("Record an event first: press <b>Collide</b> or <b>Simulate</b>."); return; }
    const cv = $("#evd");
    if (!window.MediaRecorder || !cv.captureStream) { note("This browser cannot record the display. Use a screen recorder instead."); return; }
    let stream, rec;
    try {
      stream = cv.captureStream(30);
      const as = SND.on ? SND.stream() : null; if (as) as.getAudioTracks().forEach((tr) => stream.addTrack(tr));
      const mime = ["video/webm;codecs=vp9,opus", "video/webm;codecs=vp8,opus", "video/webm"].find((m) => MediaRecorder.isTypeSupported(m));
      rec = new MediaRecorder(stream, mime ? { mimeType: mime } : undefined);
    } catch (e) { note("Recording is blocked here (for example inside an embedded preview). Open the game in its own tab to record."); return; }
    const chunks = [];
    rec.ondataavailable = (e) => { if (e.data && e.data.size) chunks.push(e.data); };
    rec.onstop = () => {
      const blob = new Blob(chunks, { type: "video/webm" });
      if (link.href && link.href.startsWith("blob:")) URL.revokeObjectURL(link.href);
      link.href = URL.createObjectURL(blob); link.download = `flavour-lab-${S.det}-${plainName(S.lastEv.parts[0].id).replace(/[^A-Za-z0-9]+/g, "")}.webm`;
      link.textContent = `Save clip (${Math.max(1, Math.round(blob.size / 1024))} KB)`; link.hidden = false;
      link.onclick = DL ? (e) => {
        e.preventDefault();
        const name = link.download;
        DL.save({ filename: name, data: blob }).catch(() => blob.arrayBuffer().then((buf) => DL.save({ filename: name, data: new Uint8Array(buf) }))).catch(() => { $("#evinfo").textContent = "The clip was not saved."; });
      } : null;
      $("#recBtn").disabled = false;
    };
    $("#recBtn").disabled = true; link.hidden = true;
    rec.start();
    const fin = () => setTimeout(() => { try { rec.stop(); } catch (e) { $("#recBtn").disabled = false; } }, 700);
    fin.rec = true;
    startReplay(fin);
  }

  /* ================= rendering & wiring ================= */
  function currentMission() { return MISSIONS.find((m) => m.id === S.mission) || MISSIONS[0]; }
  function renderMissionList() {
    $("#mlist").innerHTML = MISSIONS.map((m, i) => `<button class="mcard ${S.done[m.id] ? "done" : ""}" data-m="${m.id}" aria-current="${m.id === S.mission}"><span class="st">${S.done[m.id] ? "✓" : i + 1}</span><span class="k">${esc(m.kicker)}</span><span class="t">${esc(m.title)}</span></button>`).join("");
  }
  function renderMissionView() {
    const m = currentMission(), a = acc(m.id);
    $("#mview").innerHTML = `<div class="kick">${esc(m.kicker)}</div><h2>${esc(m.title)}</h2><p class="goal">${esc(m.goal)}</p>
      <ul class="objs" id="objs">${m.objectives.map(([t, f]) => `<li class="${f(a) ? "done" : ""}"><span>${t}</span></li>`).join("")}</ul>
      <details class="notes" ${matchMedia("(max-width: 760px)").matches ? "" : "open"}><summary>Physics notes</summary><div class="body">${m.notes}</div></details>`;
    const fill = (id, v) => { const el = document.getElementById(id); if (el) el.innerHTML = v; };
    fill("jpsiW", `${(1e6 * DATA.particles.Jpsi.width).toFixed(1)} keV`);
    const jm = FL.findDecay("Jpsi", ["mu+", "mu-"]), je = FL.findDecay("Jpsi", ["e+", "e-"]);
    fill("jpsiBR", `B(μμ) = ${(100 * jm.value).toFixed(2)}%, B(ee) = ${(100 * je.value).toFixed(2)}%`);
    fill("bratio", (DATA.particles["B+"].tau_s / DATA.particles.B0.tau_s).toFixed(3));
    fill("bsBR", pdgBR(FL.findDecay("Bs0", ["mu+", "mu-"])));
    math($("#mview"));
  }
  function refreshObjectives() {
    const m = currentMission(), a = acc(m.id), ul = $("#objs"); if (!ul) return;
    let all = true;
    m.objectives.forEach(([, f], i) => { const d = !!f(a); ul.children[i].classList.toggle("done", d); if (!d) all = false; });
    if (all && !S.done[m.id]) { S.done[m.id] = true; store.set("done", S.done); renderMissionList(); }
  }
  function renderPanel() {
    const el = $("#analysis");
    if (S.mode === "sandbox") sandboxPanel(el); else currentMission().panel(el);
  }
  function updateCount() {
    if (S.mode === "sandbox") { const a = S.sb.acc; $("#count").textContent = a ? `${a.n} decays simulated` : ""; return; }
    const m = currentMission(), a = acc(m.id);
    $("#count").textContent = m.id === "hadron" ? `${a.pairs} b b̄ pairs` : `${a.gen} events · ${S.det}`;
  }
  let anim = null;
  function playString() {
    cancelAnimationFrame(anim);
    const t = SND.now(); if (t != null) { SND.stretch(t + 0.02, 0.6); SND.snap(t + 0.65); }
    if (reduced()) { S.hadT = 1; drawDisplay(); return; }
    const t0 = performance.now();
    const step = (now) => { S.hadT = Math.min(1, (now - t0) / 1400); drawDisplay(); if (S.hadT < 1) anim = requestAnimationFrame(step); };
    anim = requestAnimationFrame(step);
  }
  function replayCurrent() { if (S.mode === "missions" && S.mission === "hadron") { if (S.lastHad) playString(); } else startReplay(); }
  function run(n) {
    if (S.mode === "sandbox") { batchShown = false; const r = FL.check(S.sb.parent, S.sb.ds); if (["allowed", "suppressed", "forbidden-sm"].includes(r.verdict)) sbRun(n); else $("#evinfo").innerHTML = "This decay is forbidden, so there is nothing to simulate. Change the final state."; updateCount(); return; }
    const m = currentMission();
    batchShown = false;
    m.collide(n);
    if (m.animate) { if (n === 1) playString(); else { S.hadT = 1; drawDisplay(); const t = SND.now(); if (t != null) SND.batch(t); } }
    else if (n === 1) startReplay();
    else { S.anim = null; cancelAnimationFrame(anim); drawDisplay(); const t = SND.now(); if (t != null) SND.batch(t); }
    renderPanel(); refreshObjectives(); updateCount();
  }
  function setDet(d) {
    S.det = d; store.set("det", d); S.anim = null;
    $("#detLHCb").setAttribute("aria-pressed", d === "LHCb"); $("#detCMS").setAttribute("aria-pressed", d === "CMS");
    S.lastEv = null; if (S.mode === "sandbox") S.sb.acc = null;
    $("#evinfo").innerHTML = `Switched to the ${d}-like detector. Each detector keeps its own data.`;
    drawDisplay(); renderPanel(); if (S.mode === "missions") refreshObjectives(); updateCount();
  }
  function setMode(mode) {
    S.mode = mode; S.lastEv = null; S.anim = null;
    $("#tabM").setAttribute("aria-selected", mode === "missions"); $("#tabS").setAttribute("aria-selected", mode === "sandbox");
    $("#missionsPane").hidden = mode !== "missions"; $("#sandboxPane").hidden = mode !== "sandbox";
    $("#run1").textContent = mode === "sandbox" ? "Simulate" : "Collide";
    if (mode === "sandbox") renderSandbox(); else { renderMissionView(); renderPanel(); }
    $("#evinfo").innerHTML = mode === "sandbox" ? "Build a decay: the verdict updates as you add particles." : "Press <b>Collide</b> (or the space bar) to record an event.";
    drawDisplay(); updateCount();
  }

  // wiring
  $("#legend").innerHTML = legendHTML();
  $("#pdgEd").textContent = DATA.edition;
  $("#detLHCb").onclick = () => setDet("LHCb");
  $("#detCMS").onclick = () => setDet("CMS");
  $("#tabM").onclick = () => setMode("missions");
  $("#tabS").onclick = () => setMode("sandbox");
  $("#mlist").onclick = (e) => { const b = e.target.closest("[data-m]"); if (!b) return; S.mission = b.dataset.m; store.set("mission", S.mission); S.lastEv = null; S.anim = null; S.lastHad = null; renderMissionList(); renderMissionView(); renderPanel(); drawDisplay(); updateCount(); $("#evinfo").innerHTML = "Press <b>Collide</b> (or the space bar) to record an event."; };
  $("#run1").onclick = () => run(1);
  $("#run100").onclick = () => run(100);
  $("#run1000").onclick = () => run(1000);
  $("#run10k").onclick = () => run(10000);
  $("#replayBtn").onclick = () => replayCurrent();
  $("#recBtn").onclick = () => recordClip();
  const sndLabel = () => { $("#sndBtn").textContent = SND.on ? "Sound on" : "Sound off"; $("#sndBtn").setAttribute("aria-pressed", SND.on); };
  $("#sndBtn").onclick = () => { SND.set(!SND.on); sndLabel(); };
  sndLabel();
  $("#nDec").textContent = FL.nDecays();
  $("#resetBtn").onclick = () => { if (S.mode === "sandbox") S.sb.acc = null; else if (S.acc[S.mission]) delete S.acc[S.mission][dkey(S.mission, S.det)]; S.lastEv = null; S.anim = null; S.lastHad = null; drawDisplay(); renderPanel(); if (S.mode === "missions") refreshObjectives(); updateCount(); };
  // The history-tour video is optional: the button appears only if play/flavour-history.mp4 exists next to this page.
  if (location.protocol.startsWith("http")) try { fetch("flavour-history.mp4", { method: "HEAD" }).then((r) => { if (r.ok) $("#histBtn").hidden = false; }, () => {}); } catch (e) { /* offline */ }
  $("#histBtn").onclick = () => { const v = $("#histVideo"); if (!v.src) v.src = "flavour-history.mp4"; $("#hist").hidden = false; $("#histClose").focus(); };
  const closeHist = () => { $("#hist").hidden = true; $("#histVideo").pause(); $("#histBtn").focus(); };
  $("#histClose").onclick = closeHist;
  $("#hist").onclick = (e) => { if (e.target.id === "hist") closeHist(); };
  $("#aboutBtn").onclick = () => { $("#about").hidden = false; $("#aboutClose").focus(); };
  $("#aboutClose").onclick = () => { $("#about").hidden = true; $("#aboutBtn").focus(); };
  $("#about").onclick = (e) => { if (e.target.id === "about") $("#about").hidden = true; };
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape" && !$("#about").hidden) { $("#about").hidden = true; return; }
    if (e.key === "Escape" && !$("#hist").hidden) { $("#hist").hidden = true; $("#histVideo").pause(); return; }
    if (e.code === "Space" && document.body.dataset.view !== "results" && !e.target.closest("input,select,textarea,button,[contenteditable]")) { e.preventDefault(); run(1); }
  });
  // "Simulate in the Lab" buttons on the Recent results cards load a decay into the sandbox.
  window.addEventListener("fl:try", (e) => {
    const { parent, ds, from } = e.detail || {};
    if (!P[parent] || !Array.isArray(ds) || !ds.every((d) => P[d])) return;
    if (S.mode !== "sandbox") setMode("sandbox");
    S.sb.parent = parent; S.sb.ds = ds.slice(); S.sb.acc = null; S.lastEv = null; S.anim = null;
    $("#sbParent").value = parent; $("#sbFilter").value = "";
    renderSandbox();
    $("#evinfo").innerHTML = `Loaded from <b>Recent results</b>${from ? ` (${esc(from)})` : ""}. Press <b>Simulate</b> to see the decay in the detector.`;
    drawDisplay(); updateCount();
  });
  const ro = new ResizeObserver(() => { drawDisplay(); if (S.mode === "missions" || S.sb.acc) renderPanel(); });
  ro.observe($("#display"));
  window.addEventListener("load", () => { if (S.mode === "missions") math($("#mview")); });
  if (!MISSIONS.some((m) => m.id === S.mission)) S.mission = "hadron";
  buildSandbox(); renderMissionList(); setDet(S.det); setMode("missions");
}
