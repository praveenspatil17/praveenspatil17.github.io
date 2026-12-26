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

  function drawDisplay() {
    const cv = $("#evd"); const { c, w, h } = ctxFor(cv);
    c.fillStyle = "#0b0e19"; c.fillRect(0, 0, w, h);
    const had = S.mode === "missions" && S.mission === "hadron";
    $("#legend").hidden = had;
    if (had) { drawString(c, w, h, S.lastHad, S.hadT ?? 1); $("#dtag").textContent = "Lund string picture · schematic"; return; }
    if (S.det === "LHCb") drawLHCb(c, w, h, S.lastEv); else drawCMS(c, w, h, S.lastEv);
    $("#dtag").innerHTML = S.det === "LHCb" ? "LHCb-like · top view (x–z) · toy geometry" : "CMS-like · transverse view (x–y) · toy geometry";
    if (S.lastEv) drawVertexInset(c, w, h, S.lastEv);
  }

  function drawLHCb(c, w, h, ev) {
    const z0 = -0.8, z1 = 20.6, xr = 5.6;
    const s = Math.min((w - 20) / (z1 - z0), (h - 40) / (2 * xr));
    const ox = 10 - z0 * s, oy = h / 2;
    const Z = (z) => ox + z * s, Xp = (x) => oy - x * s;
    const box = (za, zb, xa, label, fill, stroke) => {
      c.fillStyle = fill; c.fillRect(Z(za), Xp(xa), (zb - za) * s, 2 * xa * s);
      if (stroke) { c.strokeStyle = stroke; c.lineWidth = 1; c.strokeRect(Z(za), Xp(xa), (zb - za) * s, 2 * xa * s); }
      if (label && (zb - za) * s > 26) { c.fillStyle = "#7d859c"; c.font = `11px ${FONT}`; c.textAlign = "center"; c.fillText(label, Z((za + zb) / 2), Xp(xa) - 5); }
    };
    // acceptance cone (300 mrad and 15 mrad)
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
    for (let k = 0; k < 4; k++) { const za = 15.3 + k * 1.2; box(za, za + 0.25, 4.2 + k * 0.3, k === 0 ? "" : "", "rgba(255,111,168,.25)"); if (k < 3) box(za + 0.3, za + 1.1, 4.2 + k * 0.3, "", "rgba(255,255,255,.04)"); }
    c.fillStyle = "#7d859c"; c.font = `11px ${FONT}`; c.textAlign = "center"; c.fillText("Muon", Z(17.2), Xp(5.1) - 5);
    c.fillStyle = "#59607a"; c.textAlign = "left"; c.fillText("z →  (beam axis, m)", Z(0.2), h - 8 > Xp(-5.6) ? Xp(-5.6) + 14 : h - 8);
    if (!ev) return;
    const zm = 5.3;
    for (const f of ev.final) {
      const p = f.p4, pp = FL.pmag(p), col = colorOf(f), seen = f.det && f.det.seen, t = f.part.track;
      const zA = f.vtx[2] / 1000, xA = f.vtx[0] / 1000;
      c.globalAlpha = seen ? 1 : 0.28; c.strokeStyle = col; c.lineWidth = seen ? 2 : 1.4;
      c.setLineDash(t === "gamma" || t === "n" ? [5, 4] : t === "nu" ? [1.5, 4] : []);
      let pts = [];
      if (p.pz <= 0) { const L = 1.5; pts = [[zA, xA], [zA + L * p.pz / pp, xA + L * p.px / pp]]; }
      else {
        const tx = p.px / p.pz, q = Math.abs(f.part.charge) > 0.5 ? Math.sign(f.part.charge) : 0;
        const zEnd = t === "mu" ? (f.det && f.det.muonId ? 19.9 : 15.6) : t === "e" || t === "gamma" ? 12.9 : t === "nu" ? 20.5 : 14.2;
        if (q && zEnd > zm && zA < zm) {
          const xk = xA + tx * (zm - zA), tx2 = tx - q * 0.3 * 4.0 / Math.max(pp, 0.3);
          pts = [[zA, xA], [zm, xk], [zEnd, xk + tx2 * (zEnd - zm)]];
        } else pts = [[zA, xA], [zEnd, xA + tx * (zEnd - zA)]];
      }
      c.beginPath(); pts.forEach(([z, x], i) => { const X0 = Z(z), Y0 = Xp(Math.max(-xr, Math.min(xr, x))); i ? c.lineTo(X0, Y0) : c.moveTo(X0, Y0); }); c.stroke();
      c.setLineDash([]); c.globalAlpha = 1;
    }
  }

  function drawCMS(c, w, h, ev) {
    const R = 7.6, s = (Math.min(w * 0.72, h) - 24) / (2 * R), cx = Math.min(w * 0.38, w / 2), cy = h / 2;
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
    // r–z inset (wide screens only)
    const showRZ = w > 540;
    const iw = Math.min(210, w * 0.3), ih = iw * 0.62, ix = w - iw - 12, iy = h - ih - 30;
    const zs = iw / 22, ZZ = (z) => ix + iw / 2 + z * zs, RR = (r) => iy + ih - 6 - r * zs;
    if (showRZ) {
      c.strokeStyle = "rgba(255,255,255,.15)"; c.strokeRect(ix, iy, iw, ih);
      c.fillStyle = "rgba(142,164,255,.13)"; c.fillRect(ZZ(-2.8), RR(1.1), 5.6 * zs, 1.1 * zs);
      c.fillStyle = "rgba(255,111,168,.18)"; c.fillRect(ZZ(-6.6), RR(7.4), 13.2 * zs, 3.4 * zs);
      c.fillStyle = "#7d859c"; c.fillText("r–z view: |η| < 2.5 tracker", ix + 4, iy + 13);
    }
    if (!ev) return;
    for (const f of ev.final) {
      const p = f.p4, col = colorOf(f), seen = f.det && f.det.seen, t = f.part.track;
      const q = Math.abs(f.part.charge) > 0.5 ? Math.sign(f.part.charge) : 0, ptv = FL.pt(p);
      c.globalAlpha = seen ? 1 : 0.28; c.strokeStyle = col; c.lineWidth = seen ? 2 : 1.4;
      c.setLineDash(t === "gamma" || t === "n" ? [5, 4] : t === "nu" ? [1.5, 4] : []);
      const rStop = t === "mu" ? (f.det && f.det.muonId ? 7.35 : 3.3) : t === "e" || t === "gamma" ? 1.5 : t === "nu" ? 7.6 : 2.4;
      let x = f.vtx[0] / 1000, y = f.vtx[1] / 1000, ph = Math.atan2(p.py, p.px), sTot = 0;
      c.beginPath(); c.moveTo(cx + x * s, cy - y * s);
      const ds = 0.02;
      while (sTot < 14) {
        const r = Math.hypot(x, y); if (r >= rStop) break;
        const B = r < 2.95 ? 3.8 : r < 3.15 ? 0 : -1.8;
        if (q && ptv > 0) ph += -q * 0.3 * B / ptv * ds;
        x += Math.cos(ph) * ds; y += Math.sin(ph) * ds; sTot += ds;
        c.lineTo(cx + x * s, cy - y * s);
        if (q && ptv > 0 && B && sTot > 2 * Math.PI * ptv / (0.3 * 3.8) + 0.05) break; // looper
      }
      c.stroke();
      // r–z inset
      const th = 2 * Math.atan(Math.exp(-FL.eta(p))), dirz = Math.cos(th), dirr = Math.sin(th);
      const Lmax = Math.min(dirr > 1e-6 ? Math.min(rStop, 7.4) / dirr : 99, Math.abs(dirz) > 1e-6 ? 10.5 / Math.abs(dirz) : 99);
      if (showRZ) { c.beginPath(); c.moveTo(ZZ(0), RR(0)); c.lineTo(ZZ(dirz * Lmax), RR(dirr * Lmax)); c.stroke(); }
      c.setLineDash([]); c.globalAlpha = 1;
    }
  }

  function drawVertexInset(c, w, h, ev) {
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
      const [x0, y0] = PT(f.vtx), p = f.p4; const [dx, dy] = lhcb ? [p.pz, p.px] : [p.px, p.py]; const n = Math.hypot(dx, dy) || 1;
      c.strokeStyle = colorOf(f); c.globalAlpha = f.det && f.det.seen ? 0.95 : 0.3; c.lineWidth = 1.5;
      c.beginPath(); c.moveTo(x0, y0); c.lineTo(x0 + (dx / n) * iw * 0.45, y0 - (dy / n) * iw * 0.45); c.stroke();
    }
    c.globalAlpha = 1;
    for (const x of heavy) { const [a0, b0] = PT(x.vtx), [a1, b1] = PT(x.end); c.strokeStyle = "#fff"; c.setLineDash([3, 3]); c.beginPath(); c.moveTo(a0, b0); c.lineTo(a1, b1); c.stroke(); c.setLineDash([]); c.fillStyle = "#fff"; c.beginPath(); c.arc(a1, b1, 2.6, 0, 7); c.fill(); }
    c.fillStyle = "#ffd6e6"; c.beginPath(); const [px, py] = PT([0, 0, 0]); c.arc(px, py, 3, 0, 7); c.fill();
    c.restore();
    const root = ev.parts[0];
    c.fillStyle = "#c9cfdd"; c.font = `11px ${FONT}`; c.textAlign = "left";
    c.fillText(`vertex zoom (${lhcb ? "z–x" : "x–y"}, mm)`, ix + 6, iy + 13);
    if (root.flight != null) c.fillText(`flight ${root.flight.toFixed(2)} mm · t = ${root.tTrue.toFixed(2)} ps`, ix + 6, iy + ih - 6);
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
  const PARENTS = [["Beauty", ["B+", "B-", "B0", "B0bar", "Bs0", "Bs0bar", "Lambdab0", "Lambdab0bar", "Bc+"]], ["Charm & charmonium", ["D0", "D0bar", "D+", "D-", "Ds+", "Lambdac+", "Jpsi", "psi2S", "Upsilon1S"]], ["Light", ["K+", "K-", "K0S", "pi+", "pi0", "rho0", "omega", "phi", "eta", "Lambda", "n", "p"]], ["Leptons", ["tau-", "mu-"]], ["Quarks (try it)", ["b", "c", "t"]]];
  const PALETTE = [
    ["Leptons", ["e-", "e+", "mu-", "mu+", "tau-", "tau+", "nu_e", "nu_ebar", "nu_mu", "nu_mubar", "nu_tau", "nu_taubar"]],
    ["Photon & light mesons", ["gamma", "pi+", "pi-", "pi0", "K+", "K-", "K0S", "eta", "rho0", "omega", "phi", "K*0", "K*0bar"]],
    ["Baryons", ["p", "pbar", "n", "nbar", "Lambda", "Lambdabar"]],
    ["Charm & charmonium", ["D0", "D0bar", "D+", "D-", "Ds+", "Ds-", "Lambdac+", "Lambdacbar-", "Jpsi", "psi2S"]],
    ["Beauty", ["B+", "B-", "B0", "B0bar", "Bs0", "Bs0bar"]],
    ["Quarks & gluon (confinement test)", ["u", "ubar", "d", "dbar", "s", "sbar", "c", "cbar", "b", "bbar", "g"]],
  ];
  const EXAMPLES = [["Bs0", ["mu+", "mu-"]], ["B+", ["Jpsi", "K+"]], ["B+", ["K+", "e+", "mu-"]], ["Jpsi", ["gamma", "gamma"]], ["B+", ["bbar", "u"]], ["p", ["e+", "pi0"]], ["B0", ["K+", "pi-"]], ["D0", ["K+", "K-"]], ["tau-", ["mu-", "nu_mubar", "nu_tau"]], ["B+", ["K+", "nu_e", "nu_ebar"]], ["Jpsi", ["p", "pbar"]], ["pi0", ["gamma", "gamma", "gamma"]]];

  function buildSandbox() {
    const sel = $("#sbParent");
    sel.innerHTML = PARENTS.map(([g, ids]) => `<optgroup label="${esc(g)}">${ids.map((id) => `<option value="${id}">${esc(plainName(id))}</option>`).join("")}</optgroup>`).join("");
    sel.value = S.sb.parent;
    sel.onchange = () => { S.sb.parent = sel.value; S.sb.acc = null; renderSandbox(); };
    $("#sbPalette").innerHTML = PALETTE.map(([g, ids]) => `<div class="grp">${esc(g)}</div><div class="chips">${ids.map((id) => `<button class="chip ${P[id].colour !== 1 ? "q" : ""}" data-add="${id}" aria-label="Add ${esc(plainName(id))}">${H(id)}</button>`).join("")}</div>`).join("");
    $("#sbPalette").onclick = (e) => { const b = e.target.closest("[data-add]"); if (!b) return; if (S.sb.ds.length >= 6) return; S.sb.ds.push(b.dataset.add); S.sb.acc = null; renderSandbox(); };
    $("#sbClear").onclick = () => { S.sb.ds = []; S.sb.acc = null; renderSandbox(); };
    $("#sbExamples").innerHTML = EXAMPLES.map(([p, d], i) => `<button data-ex="${i}">${H(p)} → ${d.map(H).join(" ")}</button>`).join("");
    $("#sbExamples").onclick = (e) => { const b = e.target.closest("[data-ex]"); if (!b) return; const [p, d] = EXAMPLES[+b.dataset.ex]; S.sb.parent = p; S.sb.ds = d.slice(); sel.value = p; S.sb.acc = null; renderSandbox(); };
  }
  function plainName(id) { const d = document.createElement("div"); d.innerHTML = H(id).replace(/<span class="ovl">(.*?)<\/span>/g, "$1̄"); return d.textContent; }
  function renderSandbox() {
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
      <div class="callout" style="margin:.4rem 0">${r.pdg ? `PDG ${DATA.edition}: B = ${pdgBR(r.pdg)} <span class="hint">[${esc(r.pdg.pdgid)}${r.pdg.conjugate ? ", charge conjugate" : ""}]</span>` : "Not in this game's table of measured decays (v0.1 lists 36)."}</div>` : ""}
      <div class="row"><button class="primary" id="sbSim1" ${canSim ? "" : "disabled"}>Simulate 1</button><button id="sbSim500" ${canSim ? "" : "disabled"}>Simulate 500</button></div>
      ${r.verdict === "forbidden-sm" ? `<p class="hint">Simulated as if new physics allowed it, to see what the signal would look like.</p>` : ""}
      ${a ? `<h3 style="margin-top:.5rem">Visible invariant mass</h3><div class="hwrap short"><canvas id="h1"></canvas></div>
      <table class="kv"><tr><td>Decays simulated</td><td class="num">${a.n}</td></tr><tr><td>${a.miss ? "Visible products reconstructed" : "Fully reconstructed"} (${S.det})</td><td class="num">${a.n ? (100 * a.reco / a.n).toFixed(1) : 0} %</td></tr>
      <tr><td>With an invisible neutrino</td><td class="num">${a.n ? (100 * a.miss / a.n).toFixed(0) : 0} %</td></tr></table>
      ${a.miss ? `<p class="hint">Neutrinos escape, so the visible mass falls short of the parent mass and the decay cannot be closed kinematically. At a hadron collider the initial momentum is unknown. At an e⁺e⁻ B factory such as Belle II, where the other B in the event can be reconstructed, decays like B → Kνν̄ become measurable.</p>` : ""}` : ""}`;
    if (canSim) { $("#sbSim1").onclick = () => sbRun(1); $("#sbSim500").onclick = () => sbRun(500); }
    if (a) drawHist($("#h1"), a.h, { xlabel: "visible mass [GeV]", vline: P[S.sb.parent].mass, vlabel: "parent mass" });
  }
  function sbRun(n) {
    const par = S.sb.parent, M0 = P[par].mass;
    if (!S.sb.acc) S.sb.acc = { n: 0, reco: 0, miss: 0, h: new Hist(0, Math.max(0.5, M0 * 1.15), 60) };
    const a = S.sb.acc;
    for (let i = 0; i < n; i++) {
      const ev = FL.simulate({ parent: par, decay: S.sb.ds.slice(), forceDecay: true }, S.det, { hyp: { K: "K", p: "p" } });
      if (!ev.final.length) { $("#evinfo").innerHTML = ev.parts[0].blocked ? "Below threshold: the daughters are heavier than the parent." : "This decay cannot be simulated."; return; }
      a.n++; keep(ev, n);
      if (ev.missing) a.miss++;
      if (ev.allSeen && ev.mass != null) { a.h.fill(ev.mass, true); if (ev.reco) a.reco++; }
    }
    evInfo(S.lastEv); drawDisplay(); renderPanel();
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
  function run(n) {
    if (S.mode === "sandbox") { batchShown = false; const r = FL.check(S.sb.parent, S.sb.ds); if (["allowed", "suppressed", "forbidden-sm"].includes(r.verdict)) sbRun(n); else $("#evinfo").innerHTML = "This decay is forbidden, so there is nothing to simulate. Change the final state."; updateCount(); return; }
    const m = currentMission();
    batchShown = false;
    m.collide(n);
    if (m.animate && n === 1 && !matchMedia("(prefers-reduced-motion: reduce)").matches) {
      cancelAnimationFrame(anim); const t0 = performance.now();
      const step = (now) => { S.hadT = Math.min(1, (now - t0) / 1400); drawDisplay(); if (S.hadT < 1) anim = requestAnimationFrame(step); };
      anim = requestAnimationFrame(step);
    } else { S.hadT = 1; drawDisplay(); }
    renderPanel(); refreshObjectives(); updateCount();
  }
  function setDet(d) {
    S.det = d; store.set("det", d);
    $("#detLHCb").setAttribute("aria-pressed", d === "LHCb"); $("#detCMS").setAttribute("aria-pressed", d === "CMS");
    S.lastEv = null; if (S.mode === "sandbox") S.sb.acc = null;
    $("#evinfo").innerHTML = `Switched to the ${d}-like detector. Each detector keeps its own data.`;
    drawDisplay(); renderPanel(); if (S.mode === "missions") refreshObjectives(); updateCount();
  }
  function setMode(mode) {
    S.mode = mode; S.lastEv = null;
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
  $("#mlist").onclick = (e) => { const b = e.target.closest("[data-m]"); if (!b) return; S.mission = b.dataset.m; store.set("mission", S.mission); S.lastEv = null; S.lastHad = null; renderMissionList(); renderMissionView(); renderPanel(); drawDisplay(); updateCount(); $("#evinfo").innerHTML = "Press <b>Collide</b> (or the space bar) to record an event."; };
  $("#run1").onclick = () => run(1);
  $("#run100").onclick = () => run(100);
  $("#run1000").onclick = () => run(1000);
  $("#run10k").onclick = () => run(10000);
  $("#resetBtn").onclick = () => { if (S.mode === "sandbox") S.sb.acc = null; else if (S.acc[S.mission]) delete S.acc[S.mission][dkey(S.mission, S.det)]; S.lastEv = null; S.lastHad = null; drawDisplay(); renderPanel(); if (S.mode === "missions") refreshObjectives(); updateCount(); };
  $("#aboutBtn").onclick = () => { $("#about").hidden = false; $("#aboutClose").focus(); };
  $("#aboutClose").onclick = () => { $("#about").hidden = true; $("#aboutBtn").focus(); };
  $("#about").onclick = (e) => { if (e.target.id === "about") $("#about").hidden = true; };
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape" && !$("#about").hidden) { $("#about").hidden = true; return; }
    if (e.code === "Space" && !e.target.closest("input,select,textarea,button,[contenteditable]")) { e.preventDefault(); run(1); }
  });
  const ro = new ResizeObserver(() => { drawDisplay(); if (S.mode === "missions" || S.sb.acc) renderPanel(); });
  ro.observe($("#display"));
  window.addEventListener("load", () => { if (S.mode === "missions") math($("#mview")); });
  if (!MISSIONS.some((m) => m.id === S.mission)) S.mission = "hadron";
  buildSandbox(); renderMissionList(); setDet(S.det); setMode("missions");
}
