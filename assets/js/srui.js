/* Shared interface code for the sum-rule pages: formatting, line and interval plots, derivation steps, exports, live Python. */
var SRUI = (() => {
  const SRC = document.currentScript ? document.currentScript.src : location.href;
  const PYODIDE_BASE = "https://cdn.jsdelivr.net/pyodide/v0.29.5/full/"; // full distribution: SymPy is needed
  const url = (p) => new URL("../../" + p, SRC).href;
  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const minus = (s) => String(s).replace(/^-/, "−");
  const num = (v) => { const x = parseFloat(String(v).trim().replace(",", ".").replace("−", "-")); return Number.isFinite(x) ? x : NaN; };
  /* f_+ , M_H, D_s0* ... -> HTML with subscripts */
  const sub = (s) => esc(s).replace(/([A-Za-zηχμ])_([A-Za-z0-9+]+)/g, "$1<sub>$2</sub>");
  const svgSub = (s) => esc(s).replace(/([A-Za-zηχμ])_([A-Za-z0-9+]+)/g, '$1<tspan dy="3" font-size="10">$2</tspan><tspan dy="-3">&#8203;</tspan>');

  function ticks(a, b, n) { const r = (b - a) / n, p = 10 ** Math.floor(Math.log10(r)), s = [1, 2, 2.5, 5, 10].map((k) => k * p).find((k) => k >= r * 0.999), o = []; for (let t = Math.ceil(a / s - 1e-9) * s; t <= b + 1e-9 * s; t += s) o.push(+t.toFixed(10)); return o; }

  /* line plot with crosshair. o: {x0,x1,y0?,y1?,xl,yl,curves:[{name,x,y,main,dash,color}],points:[{x,y,e}],band:[a,b],mark,fmtx,fmty} */
  function linePlot(svg, tip) {
    let o = null, geo = null;
    function draw() {
      const W = svg.clientWidth, H = svg.clientHeight; geo = null; tip.hidden = true; if (!o || !W || !H) { svg.innerHTML = ""; return; }
      const ys = o.curves.flatMap((c) => c.y.filter(Number.isFinite)).concat((o.points || []).flatMap((p) => [p.y - p.e, p.y + p.e])); if (!ys.length) { svg.innerHTML = ""; return; }
      let y0 = Math.min(...ys), y1 = Math.max(...ys); if (o.ymax) y1 = Math.min(y1, o.ymax); const pad = 0.08 * (y1 - y0 || 1); y0 = Math.max(0, y0 - pad); y1 += pad; if (o.y0 != null) y0 = o.y0;
      const named = o.curves.filter((c) => c.end), l = 52, r = named.length ? (o.right || 74) : 16, t = 26, b = 42, X = (x) => l + (x - o.x0) / (o.x1 - o.x0) * (W - l - r), Y = (y) => H - b - (y - y0) / (y1 - y0) * (H - t - b), id = svg.id + "-clip";
      let h = `<defs><clipPath id="${id}"><rect x="${l}" y="${t}" width="${W - l - r}" height="${H - t - b}"/></clipPath></defs>`;
      if (o.band) h += `<rect x="${X(o.band[0])}" y="${t}" width="${Math.max(2, X(o.band[1]) - X(o.band[0]))}" height="${H - t - b}" style="fill:var(--field)"/>`;
      for (const y of ticks(y0, y1, 6)) h += `<line x1="${l}" x2="${W - r}" y1="${Y(y)}" y2="${Y(y)}" style="stroke:var(--line);stroke-width:1"/><text x="${l - 8}" y="${Y(y) + 4}" text-anchor="end" class="m">${+y.toFixed(4)}</text>`;
      for (const x of ticks(o.x0, o.x1, W < 420 ? 4 : 7)) h += `<text x="${X(x)}" y="${H - b + 18}" text-anchor="middle" class="m">${+x.toFixed(4)}</text>`;
      h += `<line x1="${l}" x2="${W - r}" y1="${H - b}" y2="${H - b}" style="stroke:var(--muted);stroke-width:1"/><text x="6" y="14">${svgSub(o.yl)}</text><text x="${(l + W - r) / 2}" y="${H - 5}" text-anchor="middle">${esc(o.xl)}</text>`;
      if (o.mark != null) h += `<line x1="${X(o.mark)}" x2="${X(o.mark)}" y1="${t}" y2="${H - b}" style="stroke:var(--muted);stroke-width:1;stroke-dasharray:2 3"/>`;
      const ends = [];
      for (const c of o.curves) {
        let d = "", pen = false, last = null; c.y.forEach((y, i) => { if (Number.isFinite(y)) { d += `${pen ? "L" : "M"}${X(c.x[i]).toFixed(1)} ${Y(y).toFixed(1)}`; pen = true; if (y <= y1) last = y; } else pen = false; });
        h += `<path d="${d}" clip-path="url(#${id})" style="fill:none;stroke:var(${c.color || (c.main ? "--accent" : "--muted")});stroke-width:${c.main ? 2.5 : 1.75};stroke-linejoin:round${c.dash ? `;stroke-dasharray:${c.dash}` : ""}"/>`;
        if (c.end && last != null) ends.push({ c, y: Y(last) });
      }
      for (const p of o.points || []) h += `<line x1="${X(p.x)}" x2="${X(p.x)}" y1="${Y(p.y - p.e)}" y2="${Y(p.y + p.e)}" style="stroke:var(--pole);stroke-width:2"/><circle cx="${X(p.x)}" cy="${Y(p.y)}" r="4.5" style="fill:var(--pole);stroke:var(--surface);stroke-width:2"/>`;
      ends.sort((a, b2) => a.y - b2.y); for (let i = 1; i < ends.length; i++) ends[i].y = Math.max(ends[i].y, ends[i - 1].y + 15);
      for (const e of ends) h += `<text x="${W - r + 6}" y="${e.y + 4}"${e.c.main ? ' style="font-weight:600"' : ' class="m"'}>${svgSub(e.c.end)}</text>`;
      svg.innerHTML = h + `<g class="cross"></g>`; geo = { X, Y, l, r, t, b, W, H, y0, y1 };
    }
    function hover(ev) {
      if (!geo) return; const bx = svg.getBoundingClientRect(), f = (ev.clientX - bx.left - geo.l) / (geo.W - geo.l - geo.r), x = o.x0 + Math.max(0, Math.min(1, f)) * (o.x1 - o.x0), rows = []; let cx = geo.X(x), dots = "";
      for (const c of o.curves) { let i = 0; c.x.forEach((v, k) => { if (Math.abs(v - x) < Math.abs(c.x[i] - x)) i = k; }); if (Math.abs(c.x[i] - x) > (o.x1 - o.x0) * 0.04) continue; const y = c.y[i]; rows.push(`<span>${sub(c.name)}: ${Number.isFinite(y) ? o.fmty(y) : "no solution"}</span>`); if (Number.isFinite(y) && y <= geo.y1) dots += `<circle cx="${geo.X(c.x[i])}" cy="${geo.Y(y)}" r="4" style="fill:var(${c.color || (c.main ? "--accent" : "--muted")});stroke:var(--surface);stroke-width:2"/>`; }
      svg.querySelector(".cross").innerHTML = `<line x1="${cx}" x2="${cx}" y1="${geo.t}" y2="${geo.H - geo.b}" style="stroke:var(--ink);stroke-width:1"/>` + dots;
      tip.hidden = false; tip.innerHTML = `<strong>${o.fmtx(x)}</strong>` + rows.join(""); tip.style.left = `${Math.max(0, Math.min(geo.W - tip.offsetWidth, cx > geo.W / 2 ? cx - tip.offsetWidth - 12 : cx + 12))}px`;
    }
    svg.addEventListener("pointermove", hover); svg.addEventListener("pointerdown", hover);
    svg.addEventListener("pointerleave", () => { tip.hidden = true; const c = svg.querySelector(".cross"); if (c) c.innerHTML = ""; });
    new ResizeObserver(draw).observe(svg);
    return (opt) => { o = opt; draw(); };
  }

  /* interval ("forest") plot as HTML rows, so that names and numbers are real text. rows: {name, v, up, dn, kind, url, note} or {head} */
  function forest(el, rows, fmt) {
    const R = rows.filter((r) => Number.isFinite(r.v)); if (!R.length) { el.innerHTML = ""; return; }
    const key = R.filter((r) => r.kind === "avg" || r.kind === "me"), wide = R.filter((r) => (r.up || 0) < 0.12 * r.v);
    let a = Math.min(...(wide.length ? wide : R).map((r) => r.v - (r.dn || 0))), b = Math.max(...(wide.length ? wide : R).map((r) => r.v + (r.up || 0))); for (const r of key) { a = Math.min(a, r.v - (r.dn || 0)); b = Math.max(b, r.v + (r.up || 0)); } const p = 0.06 * (b - a || b * 0.1); a -= p; b += p;
    const X = (x) => 100 * Math.max(0, Math.min(1, (x - a) / (b - a))), ref = R.find((r) => r.kind === "avg");
    const T = ticks(a, b, 5);
    el.innerHTML = rows.map((r) => r.head ? `<div class="fh">${esc(r.head)}</div>` : (() => {
      const lo = X(r.v - (r.dn || 0)), hi = X(r.v + (r.up || 0)), out = r.v > b || r.v < a;
      return `<div class="fr ${r.kind}"><span class="fn">${r.url ? `<a href="${esc(r.url)}" target="_blank" rel="noopener">${sub(r.name)}</a>` : sub(r.name)}</span><span class="fp">${T.map((t) => `<i class="g" style="left:${X(t)}%"></i>`).join("")}${ref ? `<i class="ref" style="left:${X(ref.v - ref.dn)}%;width:${Math.max(0.4, X(ref.v + ref.up) - X(ref.v - ref.dn))}%"></i>` : ""}${out ? "" : `<i class="bar" style="left:${lo}%;width:${Math.max(0, hi - lo)}%"></i><i class="dot2" style="left:${X(r.v)}%"></i>`}</span><span class="fv">${fmt(r)}</span></div>`;
    })()).join("") + `<div class="fr axis"><span class="fn"></span><span class="fp">${T.map((t) => `<b style="left:${X(t)}%">${+t.toFixed(4)}</b>`).join("")}</span><span class="fv"></span></div>`;
  }

  /* derivation steps */
  let queue = Promise.resolve();
  function typeset(el) { // MathJax 3 or 4; waits until the page's own copy is ready
    queue = queue.then(async () => {
      for (let k = 0; k < 150 && !(window.MathJax && MathJax.typesetPromise); k++) await new Promise((r) => setTimeout(r, 100));
      if (window.MathJax && MathJax.startup) await MathJax.startup.promise;
      if (window.MathJax && MathJax.typesetPromise) { if (MathJax.typesetClear) MathJax.typesetClear([el]); await MathJax.typesetPromise([el]); }
    }).catch((e) => console.warn("[sumrules] MathJax:", e)); return queue;
  }
  function stepList(el, btn, open0) {
    const open = new Set(open0); let cur = "";
    const sync = () => { const d = [...el.querySelectorAll("details")]; d.forEach((x) => (x.open ? open.add(x.dataset.key) : open.delete(x.dataset.key))); btn.textContent = d.length && d.every((x) => x.open) ? "Close all steps" : "Open all steps"; };
    el.addEventListener("toggle", sync, true);
    btn.addEventListener("click", () => { const d = [...el.querySelectorAll("details")], o = !d.every((x) => x.open); d.forEach((x) => { x.open = o; }); });
    return (steps, id, force) => {
      if (id === cur && !force) return; cur = id;
      el.innerHTML = steps.map((s, i) => `<details data-key="${esc(s.key)}"${open.has(s.key) ? " open" : ""}><summary><span class="n">${i + 1}</span><span class="t">${s.title}</span><span class="chip">${esc(s.status)}</span></summary><div class="body">${s.html}</div></details>`).join("");
      sync(); typeset(el);
    };
  }

  /* exports */
  function toolbar(say) {
    const copy = async (text, ok) => { try { await navigator.clipboard.writeText(text); say(ok); } catch (e) { say("Copying is blocked here. Use the download buttons, or select the text by hand."); } };
    const download = (name, text) => { const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], { type: "text/plain" })); a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); };
    return { copy, download };
  }
  const sayer = (el) => { let t; return (m) => { el.textContent = m; clearTimeout(t); t = setTimeout(() => { el.textContent = ""; }, 6000); }; };

  /* live Python: loads Pyodide, SymPy and the package once */
  let py = null;
  const script = (src) => new Promise((ok, no) => { const s = document.createElement("script"); s.src = src; s.onload = ok; s.onerror = () => no(new Error("could not load " + src)); document.head.appendChild(s); });
  async function python(note) {
    if (py) return py;
    note("Loading Python and SymPy (several MB, first time only)…");
    if (typeof window.loadPyodide !== "function") await script(PYODIDE_BASE + "pyodide.js");
    const p = await window.loadPyodide({ indexURL: PYODIDE_BASE }); await p.loadPackage("sympy"); p.FS.mkdirTree("/home/pyodide/sumrulelab");
    for (const f of ["__init__.py", "engine.py", "steps.py", "twopoint.py", "channels.py", "lcsr.py", "nlo_tables.json"]) { const r = await fetch(url("sumrulelab/" + f)); if (!r.ok) throw new Error(`HTTP ${r.status} for ${f}`); p.FS.writeFile("/home/pyodide/sumrulelab/" + f, await r.text()); }
    p.runPython("import sys\nif '/home/pyodide' not in sys.path: sys.path.insert(0, '/home/pyodide')"); return (py = p);
  }
  const why = (e) => (String(e.message).trim().split("\n").filter((x) => /Error|could not|HTTP|disagree/.test(x)).pop() || "unknown error").slice(0, 160);
  return { esc, sub, minus, num, linePlot, forest, stepList, typeset, toolbar, sayer, python, why, url };
})();
