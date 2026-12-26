/* Flavour Lab — Recent results: paper cards and slide decks.
   Data: results.toml, inlined as JSON by build.py. Needs FL (engine.js) for PDG masses. */
{
  "use strict";
  const $ = (s, r = document) => r.querySelector(s);
  const R = JSON.parse(document.getElementById("fl-results").textContent);
  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const math = (el) => {
    if (el && window.renderMathInElement) {
      try { window.renderMathInElement(el, { delimiters: [{ left: "$$", right: "$$", display: true }, { left: "\\(", right: "\\)", display: false }], throwOnError: false }); } catch (e) { /* keep raw TeX */ }
    }
  };
  const MON = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
  const fmtDate = (d) => { const [y, m, dd] = d.split("-"); return `${dd ? +dd + " " : ""}${MON[+m - 1]} ${y}`; };
  const minus = (s) => String(s).replace(/-/g, "−");
  const SUP = (s) => String(s).replace(/[-0-9]/g, (c) => "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"["-0123456789".indexOf(c)]);
  const K = { exp: "#ff6fa8", sm: "#8ea4ff", np: "#5fd39a", ref: "#a3a9ba", broad: "#f0b35a" };
  const PEOPLE = Object.values(R.people).map((p) => p.name);
  const papers = R.papers.slice().sort((a, b) => (b.featured ? 1 : 0) - (a.featured ? 1 : 0) || b.date.localeCompare(a.date));
  const byId = Object.fromEntries(papers.map((p) => [p.id, p]));
  let uid = 0;
  const massGeV = (id) => (FL.P[id] ? FL.P[id].mass : NaN);
  const massMeV = (m) => (typeof m === "number" ? m : massGeV(m) * 1000);

  /* ================= figures ================= */
  const ndec = (x) => { if (x == null) return 0; const s = String(x); return s.includes("e") ? 0 : (s.split(".")[1] || "").length; };
  const fnum = (x, d) => minus(x.toFixed(d));
  function valText(f, r) {
    const d = Math.max(f.dec || 0, ndec(r.v), ndec(r.ep), ndec(r.em));
    if (f.type === "limits") return `${r.dir === ">" ? "≳" : "≲"} ${fnum(r.v, d)}`;
    if (r.ep == null) return fnum(r.v, d);
    if (r.ep === r.em) return `${fnum(r.v, d)} ± ${fnum(r.ep, d)}`;
    return `${fnum(r.v, d)}<span class="pm"><sup>+${fnum(r.ep, d)}</sup><sub>−${fnum(r.em, d)}</sub></span>`;
  }
  function rowsFig(f) {
    const P = (v) => Math.max(0, Math.min(100, (100 * (v - f.min)) / (f.max - f.min)));
    const rows = f.rows.map((r, i) => {
      const c = K[r.kind] || K.sm, dim = f.highlight != null && f.highlight !== i ? " dim" : "", x = P(r.v);
      let mk = "";
      if (f.type === "interval" || f.type === "band") {
        const a = P(r.v - (r.em || 0)), b = P(r.v + (r.ep || 0));
        mk = `<i class="${f.type === "band" ? "fx-band" : "fx-err"}" style="left:${a}%;width:${b - a}%"></i><i class="fx-dot" style="left:${x}%"></i>`;
      } else if (f.type === "bars") mk = `<i class="fx-bar" style="left:0;width:${x}%"></i>`;
      else if (f.type === "limits") mk = r.dir === ">" ? `<i class="fx-ok" style="left:${x}%;width:${100 - x}%"></i><i class="fx-edge" style="left:${x}%"></i>` : `<i class="fx-ex" style="left:0;width:${x}%"></i><i class="fx-edge" style="left:${x}%"></i>`;
      return `<div class="fx-l${dim}">${r.label}${r.ref ? `<small>${esc(r.ref)}</small>` : ""}</div><div class="fx-tr${dim}" style="--c:${c};--d:${120 + i * 110}ms">${mk}</div><div class="fx-v${dim}" style="--c:${c}">${valText(f, r)}</div>`;
    }).join("");
    const ticks = (f.ticks || []).map((t) => `<span style="left:${P(t)}%">${minus(t)}</span>`).join("");
    return `<div class="fx-grid">${rows}<div></div><div class="fx-ax">${ticks}</div><div></div></div>`;
  }
  const T = (x, y, s, cls = "", extra = "") => `<text x="${x.toFixed(1)}" y="${y.toFixed(1)}" class="${cls}" ${extra}>${s}</text>`;
  function q2Fig(f, o = {}) {
    const id = "q" + ++uid, W = 640, H = 222, x0 = 34, x1 = 616, lo = -10, hi = 20, yA = 168, yT = 40;
    const X = (q) => x0 + ((q - lo) / (hi - lo)) * (x1 - x0);
    const qmin = 4 * massGeV("mu-") ** 2, qmax = (massGeV("Bs0") - massGeV("phi")) ** 2, thr = 4 * massGeV("D0") ** 2;
    const NAME = { phi: "φ", Jpsi: "J/ψ", psi2S: "ψ(2S)" }, yP = yA - 34;
    let s = `<svg viewBox="0 0 ${W} ${H}" class="fx-svg" role="img" aria-label="q squared map: sum-rule points below zero, the phi, J/psi and psi(2S) poles, and the decay region up to ${qmax.toFixed(1)} GeV squared">
      <defs><pattern id="${id}h" width="7" height="7" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="7" stroke="${K.broad}" stroke-opacity=".32" stroke-width="2.2"/></pattern>
      <marker id="${id}a" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" fill="#c9cfdd"/></marker></defs>
      <rect x="${X(lo)}" y="${yT}" width="${X(0) - X(lo)}" height="${yA - yT}" fill="${K.sm}" fill-opacity=".10"/>
      <rect x="${X(qmin)}" y="${yT}" width="${X(qmax) - X(qmin)}" height="${yA - yT}" fill="${K.np}" fill-opacity=".09"/>
      <rect x="${X(thr)}" y="${yT}" width="${X(hi) - X(thr)}" height="${yA - yT}" fill="url(#${id}h)"/>
      ${T((X(lo) + X(0)) / 2, yT + 18, "LCSR region, q² &lt; 0", "fl c")}
      ${T((X(qmin) + X(9)) / 2, yA - 8, "decay region", "fl c g")}
      ${T(X(hi) - 4, yT + 18, o.compact ? "DD̄" : "D D̄ continuum", "fl e a")}
      <path d="M${X(-1)} ${yP - 14} C ${X(0.6)} ${yT - 20}, ${X(4.6)} ${yT - 20}, ${X(6.6)} ${yP - 34}" fill="none" stroke="#c9cfdd" stroke-width="1.6" stroke-dasharray="5 4" marker-end="url(#${id}a)" class="fx-fade"/>
      ${T(X(2.8), yT - 6, "dispersion relation", "fl c")}`;
    f.res.forEach((r, i) => {
      const x = X(massGeV(r) ** 2);
      s += `<line x1="${x}" y1="${yT + 26}" x2="${x}" y2="${yA}" stroke="${K.broad}" stroke-opacity=".25" stroke-width="9"/><line x1="${x}" y1="${yT + 26}" x2="${x}" y2="${yA}" stroke="${K.broad}" stroke-width="2.2" class="fx-pop" style="--d:${300 + i * 140}ms"/>${T(x, yT + 22, NAME[r] || r, "fl c b", `fill="${K.broad}"`)}`;
    });
    f.points.forEach((q, i) => { s += `<circle cx="${X(q)}" cy="${yP}" r="5.5" fill="${K.sm}" class="fx-pop" style="--d:${80 + i * 90}ms"/>`; });
    s += `<circle cx="${X(f.sub)}" cy="${yP}" r="11" fill="none" stroke="${K.exp}" stroke-width="2"/>` + (o.compact ? "" : T(X(f.sub) - 4, yP + 27, "subtraction at q₀² = " + minus(f.sub), "fl e", `fill="${K.exp}"`));
    s += `<line x1="${x0}" y1="${yA}" x2="${x1}" y2="${yA}" stroke="#6b7390" stroke-width="1.4"/>`;
    for (let t = lo; t <= hi; t += 5) s += `<line x1="${X(t)}" y1="${yA}" x2="${X(t)}" y2="${yA + 5}" stroke="#6b7390"/>${T(X(t), yA + 20, minus(t), "fl c m")}`;
    s += T(x1, yA + 44, "q² (GeV²)", "fl e m");
    return s + "</svg>";
  }
  function levelsFig(f) {
    const id = "l" + ++uid, W = 560, H = 262, top = 18, bot = 214, ax = 58, n = f.cols.length, cw = (W - ax - 8) / n;
    const Y = (v) => bot - ((v - f.min) / (f.max - f.min)) * (bot - top);
    let s = `<svg viewBox="0 0 ${W} ${H}" class="fx-svg" role="img" aria-label="Charm-meson mass levels"><defs><linearGradient id="${id}g" x1="0" x2="0" y1="0" y2="1"><stop offset="0" stop-color="${K.broad}" stop-opacity="0"/><stop offset=".5" stop-color="${K.broad}" stop-opacity=".5"/><stop offset="1" stop-color="${K.broad}" stop-opacity="0"/></linearGradient></defs>`;
    for (let t = Math.ceil(f.min / 100) * 100; t <= f.max; t += 100) s += `<line x1="${ax}" y1="${Y(t)}" x2="${W - 8}" y2="${Y(t)}" stroke="#2a3150" stroke-width="1"/>${T(ax - 8, Y(t) + 4, t, "fl e m")}`;
    s += T(8, top + 2, "MeV", "fl m");
    f.cols.forEach((c, k) => { s += T(ax + cw * (k + 0.5), H - 12, esc(c), "fl c m"); });
    const byCol = {};
    f.states.forEach((st) => (byCol[st.col] = byCol[st.col] || []).push({ ...st, mv: massMeV(st.m) }));
    Object.entries(byCol).forEach(([col, list]) => {
      list.sort((a, b) => a.mv - b.mv);
      const cx = ax + cw * (+col + 0.5), hw = Math.min(cw * 0.4, 70);
      list.forEach((st, i) => {
        // two states closer than 60 MeV sit side by side, so both stay visible
        const near = (j) => list[j] && Math.abs(list[j].mv - st.mv) < 60;
        const side = near(i + 1) ? -1 : near(i - 1) ? 1 : 0, w = side ? hw * 0.5 : hw, x = cx + side * hw * 0.6;
        const y = Y(st.mv), c = K[st.kind] || K.sm;
        if (st.kind === "broad") s += `<rect x="${x - w}" y="${y - 30}" width="${2 * w}" height="60" fill="url(#${id}g)" class="fx-pop" style="--d:${200 + i * 120}ms"/>`;
        s += `<line x1="${x - w}" y1="${y}" x2="${x + w}" y2="${y}" stroke="${c}" stroke-width="${st.kind === "ref" ? 1.6 : 2.6}" ${st.kind === "ref" ? 'stroke-dasharray="4 3"' : ""} class="fx-grow" style="--d:${120 + i * 120}ms"/>`;
        s += T(x, y - 7 - (side === 1 ? 0 : 0), esc(st.label), "fl c b", `fill="${c}"`);
      });
    });
    return s + "</svg>";
  }
  function loglogFig(f, o = {}) {
    const id = "g" + ++uid, W = 560, H = 256, x0 = 66, x1 = 540, y0 = 206, y1 = 16, L = Math.log10;
    const X = (x) => x0 + ((L(x) - L(f.xmin)) / (L(f.xmax) - L(f.xmin))) * (x1 - x0), Y = (y) => y0 - ((L(y) - L(f.ymin)) / (L(f.ymax) - L(f.ymin))) * (y0 - y1);
    let s = `<svg viewBox="0 0 ${W} ${H}" class="fx-svg" role="img" aria-label="${esc(f.ylabel)} against ${esc(f.xlabel)}"><defs><marker id="${id}a" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" fill="#c9cfdd"/></marker></defs>`;
    for (let e = Math.round(L(f.xmin)); e <= Math.round(L(f.xmax)); e++) s += `<line x1="${X(10 ** e)}" y1="${y1}" x2="${X(10 ** e)}" y2="${y0}" stroke="#2a3150"/>` + (e % 2 === 0 ? T(X(10 ** e), y0 + 18, "10" + SUP(e), "fl c m") : "");
    for (let e = Math.round(L(f.ymin)); e <= Math.round(L(f.ymax)); e++) s += `<line x1="${x0}" y1="${Y(10 ** e)}" x2="${x1}" y2="${Y(10 ** e)}" stroke="#2a3150"/>` + (e % 2 === 0 ? T(x0 - 8, Y(10 ** e) + 4, "10" + SUP(e), "fl e m") : "");
    s += `<rect x="${x0}" y="${y1}" width="${x1 - x0}" height="${y0 - y1}" fill="none" stroke="#6b7390"/>`;
    s += T(x1, y0 + 40, esc(f.xlabel), "fl e m") + T(16, y1 + 6, esc(f.ylabel), "fl m", `transform="rotate(-90 16 ${y1 + 6})" text-anchor="end"`);
    const pts = f.points.map((p) => [X(p.x), Y(p.y), p]);
    if (pts.length === 2) {
      const [[ax, ay], [bx, by]] = pts.slice().sort((a, b) => b[0] - a[0]);
      const dx = bx - ax, dy = by - ay, l = Math.hypot(dx, dy), u = [dx / l, dy / l];
      s += `<line x1="${ax + 18 * u[0]}" y1="${ay + 18 * u[1]}" x2="${bx - 18 * u[0]}" y2="${by - 18 * u[1]}" stroke="#c9cfdd" stroke-width="1.5" stroke-dasharray="5 4" marker-end="url(#${id}a)" class="fx-fade"/>`;
      const tx = (ax + bx) / 2 - 16 * u[1], ty = (ay + by) / 2 + 16 * u[0] + 4;
      if (!o.compact) s += T(tx, ty, "lighter RHNs: more degenerate", "fl m", `transform="rotate(${(Math.atan2(dy, dx) * 180 / Math.PI + 180).toFixed(1)} ${tx.toFixed(1)} ${ty.toFixed(1)})" text-anchor="middle"`);
    }
    pts.forEach(([x, y, p], i) => {
      s += `<circle cx="${x}" cy="${y}" r="15" fill="${K.np}" fill-opacity=".16" class="fx-pop" style="--d:${200 + i * 160}ms"/><circle cx="${x}" cy="${y}" r="6" fill="${K.np}" class="fx-pop" style="--d:${200 + i * 160}ms"/>`;
      const right = x > (x0 + x1) / 2, high = y < (y0 + y1) / 2;
      s += T(x + (right ? -16 : 16), high ? Math.max(y1 + 14, y - 16) : Math.min(y0 - 6, y + 26), esc(p.label), "fl b " + (right ? "e" : ""), `fill="${K.np}"`);
    });
    return s + "</svg>";
  }
  function freezeFig() {
    const W = 560, H = 250, x0 = 56, x1 = 540, y0 = 204, y1 = 16, L = Math.log10, xmin = 0.1, xmax = 1000, ymin = 1e-13, ymax = 30;
    const X = (x) => x0 + ((L(x) - L(xmin)) / (L(xmax) - L(xmin))) * (x1 - x0), Y = (y) => y0 - ((L(Math.max(y, ymin)) - L(ymin)) / (L(ymax) - L(ymin))) * (y0 - y1);
    const eq = (x) => 0.4 * Math.max(1, x) ** 1.5 * Math.exp(-x), xf = 25, Yinf = eq(xf);
    const path = (fn) => { let d = ""; for (let k = 0; k <= 160; k++) { const x = xmin * (xmax / xmin) ** (k / 160), y = fn(x); d += (k ? "L" : "M") + X(x).toFixed(1) + " " + Y(y).toFixed(1); } return d; };
    const fo = (x) => (x < xf ? eq(x) : Yinf), fi = (x) => Yinf * (1 - Math.exp(-((x / 2.5) ** 2.2)));
    let s = `<svg viewBox="0 0 ${W} ${H}" class="fx-svg" role="img" aria-label="Schematic comoving yield against m over T for freeze-out and freeze-in">`;
    s += `<rect x="${x0}" y="${y1}" width="${x1 - x0}" height="${y0 - y1}" fill="none" stroke="#6b7390"/>`;
    s += `<path d="${path((x) => (x < 40 ? eq(x) : 0))}" fill="none" stroke="#a3a9ba" stroke-dasharray="4 4" stroke-width="1.5"/>`;
    s += `<path d="${path(fo)}" fill="none" stroke="${K.sm}" stroke-width="2.6" pathLength="1" class="fx-draw"/><path d="${path(fi)}" fill="none" stroke="${K.np}" stroke-width="2.6" pathLength="1" class="fx-draw" style="--d:300ms"/>`;
    s += T(X(31) + 6, Y(3e-12), "equilibrium", "fl m") + T(X(150), Y(Yinf) - 10, "same relic yield", "fl c") + T(X(0.5), Y(eq(0.5)) - 12, "freeze-out", "fl b", `fill="${K.sm}"`) + T(X(0.35), Y(fi(0.35)) + 20, "freeze-in", "fl b", `fill="${K.np}"`);
    s += T(x1, y0 + 22, "x = m / T", "fl e m") + T(14, y1 + 6, "comoving yield (log)", "fl m", `transform="rotate(-90 14 ${y1 + 6})" text-anchor="end"`) + T(x1 - 8, y0 - 8, "schematic", "fl e m i");
    return s + "</svg>";
  }
  function anglesFig() {
    const W = 560, H = 236, cx = 280, cy = 128, L = [176, cy], Rr = [386, cy];
    const sub = (a, b) => `${a}<tspan dy="4" font-size="11">${b}</tspan>`;
    let s = `<svg viewBox="0 0 ${W} ${H}" class="fx-svg" role="img" aria-label="Schematic of the angles theta K, theta l and phi in B to K star l l">`;
    s += `<polygon points="70,168 250,168 282,100 102,100" fill="${K.sm}" fill-opacity=".10" stroke="${K.sm}" stroke-opacity=".5"/>`;
    s += `<polygon points="318,52 478,74 478,206 318,184" fill="${K.np}" fill-opacity=".09" stroke="${K.np}" stroke-opacity=".5"/>`;
    s += `<line x1="40" y1="${cy}" x2="520" y2="${cy}" stroke="#6b7390" stroke-dasharray="6 4"/>`;
    s += `<line x1="${L[0]}" y1="${cy}" x2="118" y2="99" stroke="${K.sm}" stroke-width="2.6" pathLength="1" class="fx-draw"/><line x1="${L[0]}" y1="${cy}" x2="236" y2="146" stroke="${K.sm}" stroke-width="2.6" pathLength="1" class="fx-draw"/>`;
    s += `<line x1="${Rr[0]}" y1="${cy}" x2="452" y2="84" stroke="${K.np}" stroke-width="2.6" pathLength="1" class="fx-draw"/><line x1="${Rr[0]}" y1="${cy}" x2="336" y2="172" stroke="${K.np}" stroke-width="2.6" pathLength="1" class="fx-draw"/>`;
    s += `<circle cx="${cx}" cy="${cy}" r="7" fill="${K.broad}" class="fx-pop"/>` + T(cx, cy - 14, "B", "fl c b", `fill="${K.broad}"`);
    s += `<circle cx="${L[0]}" cy="${cy}" r="4" fill="#e8ebf4"/><circle cx="${Rr[0]}" cy="${cy}" r="4" fill="#e8ebf4"/>`;
    s += T(110, 98, "K", "fl b e", `fill="${K.sm}"`) + T(244, 160, "π", "fl b", `fill="${K.sm}"`) + T(L[0], cy + 22, "K*", "fl c m") + T(460, 82, "ℓ⁺", "fl b", `fill="${K.np}"`) + T(328, 186, "ℓ⁻", "fl b e", `fill="${K.np}"`) + T(Rr[0] + 6, cy + 22, "ℓℓ", "fl m");
    s += `<path d="M ${L[0] - 40} ${cy} A 40 40 0 0 1 ${L[0] - 35.8} ${cy - 17.9}" fill="none" stroke="#e8ebf4"/>` + T(L[0] - 76, cy - 7, sub("θ", "K"), "fl");
    s += `<path d="M ${Rr[0] + 36} ${cy} A 36 36 0 0 0 ${Rr[0] + 25} ${cy - 26}" fill="none" stroke="#e8ebf4"/>` + T(Rr[0] + 46, cy - 6, sub("θ", "ℓ"), "fl");
    s += `<path d="M 300 96 C 312 76, 330 72, 344 76" fill="none" stroke="${K.broad}" stroke-width="1.8"/>` + T(318, 66, "φ", "fl c b", `fill="${K.broad}"`);
    s += T(W - 10, H - 8, "schematic", "fl e m i");
    return s + "</svg>";
  }
  const FIG = { interval: rowsFig, band: rowsFig, bars: rowsFig, limits: rowsFig, q2: q2Fig, levels: levelsFig, loglog: loglogFig, freeze: freezeFig, angles: anglesFig };
  function fig(f, o = {}) {
    if (!f || !FIG[f.type]) return "";
    return `<figure class="fx fx-${f.type}${o.compact ? " compact" : ""}"><figcaption class="fx-t">${f.title || ""}${f.unit ? ` <span class="fx-u">${f.unit}</span>` : ""}</figcaption>${FIG[f.type](f, o)}${!o.compact && f.note ? `<p class="fx-n">${f.note}</p>` : ""}</figure>`;
  }
  const rings = () => `<svg class="rings" viewBox="0 0 400 400" aria-hidden="true">${[60, 96, 132, 170, 210].map((r, i) => `<circle cx="200" cy="200" r="${r}" fill="none" stroke="${["#8ea4ff", "#5fd39a", "#f0b35a", "#ff6fa8", "#8ea4ff"][i]}" stroke-opacity="${0.5 - i * 0.07}" stroke-width="${i % 2 ? 1 : 2}" stroke-dasharray="${i % 2 ? "3 7" : "none"}"/>`).join("")}${[18, 64, 131, 200, 247, 300].map((a, i) => { const t = (a * Math.PI) / 180; return `<path d="M200 200 Q ${200 + 120 * Math.cos(t + 0.3)} ${200 + 120 * Math.sin(t + 0.3)} ${200 + 205 * Math.cos(t)} ${200 + 205 * Math.sin(t)}" fill="none" stroke="${["#5fd39a", "#ff6fa8", "#8ea4ff", "#f0b35a", "#5fd39a", "#8ea4ff"][i]}" stroke-width="1.6" stroke-opacity=".7" pathLength="1" class="fx-draw" style="--d:${i * 120}ms"/>`; }).join("")}</svg>`;

  /* ================= gallery ================= */
  const authorsHTML = (p) => p.authors.map((a) => (PEOPLE.includes(a) ? `<b>${esc(a)}</b>` : esc(a))).join(", ");
  const F = { who: "all", topic: null };
  const visible = () => papers.filter((p) => (F.who === "all" || p.people.includes(F.who)) && (!F.topic || p.topics.includes(F.topic)));
  function cardHTML(p, i) {
    const feat = p.featured && F.who === "all" && !F.topic;
    return `<article class="rcard${feat ? " feature" : ""}" style="--i:${i}" data-id="${esc(p.id)}">
      <div class="rc-fig"><span class="rc-yr">${esc(fmtDate(p.date).replace(/^\d+ /, ""))}</span>${feat ? Object.values(p.figs).map((f) => fig(f)).join("") : fig(p.figs.main, { compact: true })}</div>
      <div class="rc-body">
        <div class="rc-venue">${esc(p.venue)}</div>
        <h3 class="rc-title"><a href="#results/${esc(p.id)}">${p.title}</a></h3>
        <p class="rc-auth">${authorsHTML(p)}</p>
        <div class="rc-sec">Motivation</div><p class="rc-hook">${p.hook}</p>
        <div class="rc-key"><div class="v">${p.key.value}</div><div class="l">${p.key.label}</div></div>
        <div class="rc-sec">Key results</div><ul class="rc-pts">${p.points.map((x) => `<li>${x}</li>`).join("")}</ul>
        <div class="rc-tags">${p.topics.map((t) => `<button class="tg" data-topic="${esc(t)}">${esc(R.topics[t] || t)}</button>`).join("")}</div>
      </div>
      <div class="rc-foot">
        <a class="btn primary" href="#results/${esc(p.id)}">Slides ▶</a>
        <a class="btn" href="https://arxiv.org/abs/${esc(p.arxiv)}" target="_blank" rel="noopener">arXiv</a>
        ${p.doi ? `<a class="btn" href="https://doi.org/${esc(p.doi)}" target="_blank" rel="noopener">Journal</a>` : ""}
        <a class="btn" href="https://inspirehep.net/literature?q=arxiv:${esc(p.arxiv)}" target="_blank" rel="noopener">INSPIRE</a>
      </div>
      ${p.lab ? `<div class="rc-lab"><span>Simulate in the Lab:</span>${p.lab.map((l, k) => `<button data-try="${esc(p.id)}" data-k="${k}">${esc(l.label)}</button>`).join("")}</div>` : ""}
      <p class="rc-src">Numbers: ${esc(p.source)}</p>
    </article>`;
  }
  function renderFilters() {
    const who = [["all", "Everyone"], ...Object.entries(R.people).map(([k, v]) => [k, v.name])];
    $("#resFilters").innerHTML = `<div class="seg" role="group" aria-label="Author">${who.map(([k, n]) => `<button data-who="${k}" aria-pressed="${F.who === k}">${esc(n)}</button>`).join("")}</div>
      <div class="tchips" role="group" aria-label="Topic">${Object.entries(R.topics).filter(([k]) => papers.some((p) => p.topics.includes(k))).map(([k, n]) => `<button class="tg" data-topic="${k}" aria-pressed="${F.topic === k}">${esc(n)}</button>`).join("")}</div>`;
  }
  function renderGrid() {
    const list = visible();
    $("#rgrid").innerHTML = list.map(cardHTML).join("") || `<p class="hint">No paper matches this filter.</p>`;
    $("#resCount").textContent = `${list.length} of ${papers.length} papers`;
    math($("#rgrid"));
  }
  let built = false;
  function buildGallery() {
    if (built) return; built = true;
    const nP = papers.filter((p) => p.people.includes("patil")).length, years = papers.map((p) => +p.date.slice(0, 4));
    $("#resStats").innerHTML = [`<b>${papers.length}</b> papers`, `<b>${nP}</b> with Praveen S. Patil`, `<b>${(R.talks || []).length}</b> talks`, `<b>${Math.min(...years)}–${Math.max(...years)}</b>`].map((x) => `<span>${x}</span>`).join("");
    $("#resUpd").textContent = fmtDate(R.updated);
    $("#resRings").innerHTML = rings();
    renderFilters(); renderGrid();
    $("#talks").innerHTML = (R.talks || []).map((t) => {
      const [y, m, d] = t.date.split("-");
      return `<a class="talk" href="${esc(t.url)}" target="_blank" rel="noopener"><div class="td"><b>${+d}${t.end ? "–" + +t.end.split("-")[2] : ""}</b><span>${MON[+m - 1]}${t.end && t.end.split("-")[1] !== m ? "–" + MON[+t.end.split("-")[1] - 1] : ""} ${y}</span></div>
        <div class="tb"><div class="tt">${esc(t.title)}</div><div class="te">${esc(t.event)} · ${esc(t.place)}</div><div class="ts">${t.speakers.map((n) => (PEOPLE.includes(n) ? `<b>${esc(n)}</b>` : esc(n))).join(", ")}</div>${t.note ? `<p>${esc(t.note)}</p>` : ""}<span class="tl">Indico ↗</span></div></a>`;
    }).join("");
    $("#resFilters").onclick = (e) => {
      const w = e.target.closest("[data-who]"), t = e.target.closest("[data-topic]");
      if (w) F.who = w.dataset.who; else if (t) F.topic = F.topic === t.dataset.topic ? null : t.dataset.topic; else return;
      renderFilters(); renderGrid();
    };
    $("#rgrid").onclick = (e) => {
      const t = e.target.closest("[data-topic]");
      if (t) { F.topic = t.dataset.topic; renderFilters(); renderGrid(); $("#resFilters").scrollIntoView({ block: "nearest", behavior: "smooth" }); return; }
      const b = e.target.closest("[data-try]"); if (!b) return;
      const l = byId[b.dataset.try].lab[+b.dataset.k];
      setView("lab"); history.pushState(null, "", "#lab");
      window.dispatchEvent(new CustomEvent("fl:try", { detail: { parent: l.parent, ds: l.ds.slice(), from: byId[b.dataset.try].short } }));
    };
    $("#presentAll").onclick = () => { location.hash = "#results/all/1"; };
  }

  /* ================= slides ================= */
  function titleSlide(p) {
    return `<div class="sl sl-title"><div class="sl-rings">${rings()}</div>
      <p class="sl-kick">${esc(p.venue)} · arXiv:${esc(p.arxiv)}</p>
      <h1>${p.title}</h1>
      <p class="sl-auth">${authorsHTML(p)}</p>
      <div class="sl-key"><div class="v">${p.key.value}</div><div class="l">${p.key.label}</div></div>
      <p class="sl-hook">${p.hook}</p>
      <p class="sl-foot">arxiv.org/abs/${esc(p.arxiv)}${p.doi ? ` · doi.org/${esc(p.doi)}` : ""}</p></div>`;
  }
  function contentSlide(p, s, k, n) {
    const f = s.fig && p.figs && p.figs[s.fig], lay = f ? (s.layout === "full" ? "full" : "split") : "text";
    return `<div class="sl lay-${lay}"><p class="sl-kick">${esc(p.short)}<span> · ${k} / ${n}</span></p><h2>${s.h}</h2>
      <div class="sl-cols"><div class="sl-text">${s.body}</div>${f ? `<div class="sl-fig">${fig(f)}</div>` : ""}</div>
      <p class="sl-foot">${esc(p.venue)} · arXiv:${esc(p.arxiv)} · numbers: ${esc(p.source)}</p></div>`;
  }
  const paperSlides = (p) => [titleSlide(p), ...(p.slides || []).map((s, k) => contentSlide(p, s, k + 1, p.slides.length))];
  function agendaSlide(list) {
    return `<div class="sl sl-agenda"><div class="sl-rings">${rings()}</div><p class="sl-kick">Flavour Lab · Recent results</p><h2>Recent results</h2>
      <ol>${list.map((p) => `<li><span>${esc(p.short)}</span><em>${esc(p.venue)}</em></li>`).join("")}</ol>
      <p class="sl-foot">${PEOPLE.map(esc).join(" · ")} · IIT Gandhinagar</p></div>`;
  }
  const D = { open: false, id: null, slides: [], i: 0, title: "" };
  function fitDeck() {
    if (!D.open) return;
    const v = $("#deckView"), st = $("#stage"), fit = $("#deckFit");
    const small = window.innerWidth < 700;
    st.classList.toggle("reflow", small); $("#deck").classList.toggle("small", small);
    if (small) { fit.style.width = fit.style.height = ""; st.style.transform = ""; return; }
    const k = Math.min((v.clientWidth - 120) / 1280, (v.clientHeight - 24) / 720);
    fit.style.width = `${1280 * k}px`; fit.style.height = `${720 * k}px`; st.style.transform = `scale(${k})`;
  }
  function show(dir = 0) {
    const st = $("#stage");
    st.innerHTML = D.slides[D.i];
    st.dataset.dir = dir > 0 ? "next" : dir < 0 ? "prev" : "none";
    st.classList.remove("go"); void st.offsetWidth; st.classList.add("go");
    math(st); fitText(st);
    $("#deckN").textContent = `${D.i + 1} / ${D.slides.length}`;
    $("#deckBar").style.width = `${(100 * (D.i + 1)) / D.slides.length}%`;
    $("#deckPrev").disabled = D.i === 0; $("#deckNext").disabled = D.i === D.slides.length - 1;
    history.replaceState(null, "", `#results/${D.id}/${D.i + 1}`);
    if (st.classList.contains("reflow")) $("#deckView").scrollTop = 0;
  }
  // Shrink the text of a dense slide until it fits its column (layout units, so the stage scale does not matter).
  function fitText(root) {
    if (root.classList.contains("reflow")) return;
    root.querySelectorAll(".lay-text .sl-text, .lay-split .sl-text").forEach((t) => {
      const avail = t.parentElement.clientHeight;
      let fs = parseFloat(getComputedStyle(t).fontSize);
      while (t.scrollHeight > avail + 4 && fs > 15) { fs -= 1; t.style.fontSize = fs + "px"; }
    });
  }
  function go(d) { const j = Math.max(0, Math.min(D.slides.length - 1, D.i + d)); if (j !== D.i) { D.i = j; show(d); } }
  function openDeck(id, i) {
    let slides, title;
    if (id === "all") { const list = visible(); slides = [agendaSlide(list), ...list.flatMap(paperSlides)]; title = `Recent results · ${list.length} papers`; }
    else if (byId[id]) { slides = paperSlides(byId[id]); title = byId[id].short; }
    else return false;
    const same = D.open && D.id === id;
    Object.assign(D, { open: true, id, slides, title, i: Math.max(0, Math.min(slides.length - 1, i)) });
    if (!same) {
      $("#deck").hidden = false; document.documentElement.classList.add("deck-open");
      $("#deckTitle").textContent = title; D.ret = document.activeElement;
      $("#deckClose").focus({ preventScroll: true });
    }
    fitDeck(); show(0);
    return true;
  }
  function closeDeck(fromRoute) {
    if (!D.open) return;
    D.open = false; $("#deck").hidden = true; document.documentElement.classList.remove("deck-open");
    if (document.fullscreenElement) document.exitFullscreen().catch(() => {});
    if (!fromRoute) location.hash = "#results";
    const card = D.id !== "all" && document.querySelector(`.rcard[data-id="${D.id}"] .rc-title a`);
    (card || D.ret || $("#presentAll")).focus({ preventScroll: false });
  }
  function printDeck() {
    const pd = $("#printDeck");
    pd.innerHTML = D.slides.map((s) => `<div class="sstage">${s}</div>`).join("");
    math(pd); document.documentElement.classList.add("printing"); pd.querySelectorAll(".sstage").forEach(fitText);
    document.documentElement.classList.add("printing");
    const done = () => { document.documentElement.classList.remove("printing"); pd.innerHTML = ""; window.removeEventListener("afterprint", done); };
    window.addEventListener("afterprint", done);
    setTimeout(() => { try { window.print(); } catch (e) { done(); } }, 80);
  }

  /* ================= views and routing ================= */
  function setView(v) {
    if (document.body.dataset.view === v) return;
    document.body.dataset.view = v;
    $("#lab").hidden = v !== "lab"; $("#results").hidden = v !== "results";
    $("#detSeg").hidden = v !== "lab";
    $("#vLab").setAttribute("aria-current", v === "lab" ? "page" : "false"); $("#vRes").setAttribute("aria-current", v === "results" ? "page" : "false");
    if (v === "results") buildGallery();
    window.scrollTo(0, 0);
  }
  function route() {
    const parts = decodeURIComponent(location.hash.replace(/^#/, "")).split("/");
    if (parts[0] === "results") {
      setView("results");
      if (parts[1]) { if (!openDeck(parts[1], (parseInt(parts[2], 10) || 1) - 1)) closeDeck(true); } else closeDeck(true);
    } else { closeDeck(true); setView("lab"); }
  }
  $("#deckPrev").onclick = () => go(-1);
  $("#deckNext").onclick = () => go(1);
  $("#deckClose").onclick = () => closeDeck(false);
  $("#deckPrint").onclick = printDeck;
  if (document.fullscreenEnabled) { $("#deckFull").hidden = false; $("#deckFull").onclick = () => (document.fullscreenElement ? document.exitFullscreen() : $("#deck").requestFullscreen()).catch(() => {}); }
  document.addEventListener("fullscreenchange", () => setTimeout(fitDeck, 60));
  let px = null;
  $("#deckView").addEventListener("pointerdown", (e) => { px = e.pointerType === "mouse" ? null : e.clientX; });
  $("#deckView").addEventListener("pointerup", (e) => { if (px == null) return; const dx = e.clientX - px; px = null; if (Math.abs(dx) > 50) go(dx < 0 ? 1 : -1); });
  document.addEventListener("keydown", (e) => {
    if (e.target.closest("input,select,textarea,[contenteditable]")) return;
    if (D.open) {
      const k = e.key;
      if (k === "ArrowRight" || k === "PageDown" || (k === " " && !e.target.closest("button,a"))) { e.preventDefault(); go(1); }
      else if (k === "ArrowLeft" || k === "PageUp") { e.preventDefault(); go(-1); }
      else if (k === "Home") { e.preventDefault(); D.i = 0; show(-1); }
      else if (k === "End") { e.preventDefault(); D.i = D.slides.length - 1; show(1); }
      else if (k === "Escape" && !document.fullscreenElement) { e.preventDefault(); closeDeck(false); }
      else if (k === "Tab") { const f = [...$("#deck").querySelectorAll("button:not([disabled]):not([hidden])")]; const a = f.indexOf(document.activeElement); if (e.shiftKey && a <= 0) { e.preventDefault(); f[f.length - 1].focus(); } else if (!e.shiftKey && a === f.length - 1) { e.preventDefault(); f[0].focus(); } }
      return;
    }
    if (document.body.dataset.view === "results" && (e.key === "p" || e.key === "P") && !e.metaKey && !e.ctrlKey) { location.hash = "#results/all/1"; }
  });
  window.addEventListener("resize", fitDeck);
  window.addEventListener("hashchange", route);
  window.addEventListener("load", () => { if (built) math($("#rgrid")); if (D.open) math($("#stage")); });
  route();
}
