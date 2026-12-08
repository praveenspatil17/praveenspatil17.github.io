/* z-map prototype (tools/unitarity): Python computes, JavaScript draws.
 *
 * The physics lives in assets/py/zmap.py, executed in the browser by Pyodide.
 * jsCompute() below is a reference implementation of the same formulas. It is used
 * while Pyodide downloads, or if it cannot load, and doubles as a cross-check:
 * the two must agree before the Python engine is switched on.
 *
 * To use numpy/scipy later, switch PYODIDE_BASE to the full distribution:
 *   https://cdn.jsdelivr.net/pyodide/v<version>/full/
 */
{
  const PYODIDE_VERSION = "0.29.5";
  const PYODIDE_BASE = `https://cdn.jsdelivr.net/npm/pyodide@${PYODIDE_VERSION}/`;
  const SCRIPT_URL = document.currentScript ? document.currentScript.src : location.href;
  const PY_URL = new URL("../py/zmap.py", SCRIPT_URL).href;

  const $ = (id) => document.getElementById(id);
  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const minus = (s) => s.replace(/^-/, "−");
  const fz = (x) => minus(x.toFixed(6));
  const ft = (x) => minus(x.toFixed(4));

  /* ---------- JavaScript reference implementation (mirrors zmap.py) ---------- */
  function zOf(t, tp, t0) {
    if (!(t < tp)) throw new Error("the real map needs t < t_+ (points on the cut map to |z| = 1)");
    if (!(t0 < tp)) throw new Error("t_0 must lie below t_+");
    const a = Math.sqrt(tp - t), b = Math.sqrt(tp - t0);
    return (a - b) / (a + b);
  }
  const t0Opt = (tp, tm) => tp * (1 - Math.sqrt(1 - tm / tp));

  function jsCompute(s) {
    try {
      const mB = s.mB, mM = s.mM;
      if (!(Number.isFinite(mB) && Number.isFinite(mM) && mB > 0 && mM > 0 && mM < mB)) throw new Error("need 0 < m_M < m_B");
      const tm = (mB - mM) ** 2;
      const tp = s.tp == null ? (mB + mM) ** 2 : s.tp;
      if (!(Number.isFinite(tp) && tp > tm)) throw new Error("need t_+ > t_-");
      let t0;
      if (s.t0mode === "tm") t0 = tm;
      else if (s.t0mode === "opt") t0 = t0Opt(tp, tm);
      else if (s.t0mode === "zero") t0 = 0;
      else if (s.t0mode === "custom") { if (!Number.isFinite(s.t0)) throw new Error("custom t_0 needs a value"); t0 = s.t0; }
      else throw new Error("unknown t_0 choice");
      if (!(t0 < tp)) throw new Error("t_0 must lie below t_+");
      const z0 = zOf(0, tp, t0), ztm = zOf(tm, tp, t0);
      const n = 41, segment = [];
      for (let k = 0; k < n; k++) segment.push(zOf((tm * k) / (n - 1), tp, t0));
      const poles = s.poles.map((m) => {
        const t = m * m;
        if (t >= tp) return { m, t, z: null, note: "at or above t+ (on the cut)" };
        return { m, t, z: zOf(t, tp, t0), note: t >= 0 && t <= tm ? "inside the semileptonic region" : "" };
      });
      return { ok: true, tp, tm, t0, z0, ztm, zmax: Math.max(Math.abs(z0), Math.abs(ztm)), segment, poles };
    } catch (e) {
      return { ok: false, error: e.message };
    }
  }

  const root = $("zmap");
  if (root) {
    const el = {
      mB: $("zm-mB"), mM: $("zm-mM"), tpmode: $("zm-tpmode"), tp: $("zm-tp"),
      t0mode: $("zm-t0mode"), t0: $("zm-t0"), poles: $("zm-poles"),
      dot: $("zm-dot"), engine: $("zm-engine"), disk: $("zm-disk"), strip: $("zm-strip"),
      results: $("zm-results"), snipBtn: $("zm-snippet-btn"), copyBtn: $("zm-copy-btn"),
      linkBtn: $("zm-link-btn"), copied: $("zm-copied"), snippet: $("zm-snippet"),
    };
    let pyCompute = null;
    let last = null;

    const num = (v) => { const x = parseFloat(String(v).trim().replace(",", ".")); return Number.isFinite(x) ? x : NaN; };

    function readState() {
      const s = { mB: num(el.mB.value), mM: num(el.mM.value), tpmode: el.tpmode.value, t0mode: el.t0mode.value };
      s.tp = s.tpmode === "custom" ? num(el.tp.value) : null;
      s.t0 = s.t0mode === "custom" ? num(el.t0.value) : null;
      s.poles = el.poles.value.split(/[,;\s]+/).filter(Boolean).map(Number).filter((x) => Number.isFinite(x) && x > 0);
      return s;
    }

    function compute(s) {
      if (pyCompute) {
        try { return JSON.parse(pyCompute(JSON.stringify(s))); }
        catch (e) { console.warn("[zmap] Python call failed, using JS reference:", e); }
      }
      return jsCompute(s);
    }

    /* ---------- drawing ---------- */
    const cross = (x, y, r) => `<path d="M${x - r} ${y - r} L${x + r} ${y + r} M${x + r} ${y - r} L${x - r} ${y + r}" style="stroke:var(--pole);stroke-width:2.2"/>`;

    function drawDisk(res) {
      const svg = el.disk, W = svg.clientWidth, H = svg.clientHeight;
      if (!W || !H) return;
      const cx = W / 2, cy = H / 2, R = Math.min(W, H) * 0.4, X = (z) => cx + R * z;
      let h = "";
      h += `<line x1="${cx - R - 16}" y1="${cy}" x2="${cx + R + 16}" y2="${cy}" style="stroke:var(--muted);stroke-width:1"/>`;
      h += `<line x1="${cx}" y1="${cy - R - 12}" x2="${cx}" y2="${cy + R + 12}" style="stroke:var(--line);stroke-width:1"/>`;
      h += `<circle cx="${cx}" cy="${cy}" r="${R}" style="fill:none;stroke:var(--ink);stroke-width:2"/>`;
      if (res && res.ok) {
        h += `<line x1="${X(res.z0)}" y1="${cy}" x2="${X(res.ztm)}" y2="${cy}" style="stroke:var(--accent);stroke-width:7;stroke-linecap:round"/>`;
        for (const p of res.poles) if (p.z != null) h += cross(X(p.z), cy, 6);
      }
      h += `<circle cx="${X(-1)}" cy="${cy}" r="4.5" style="fill:var(--ink)"/>`;
      h += `<circle cx="${cx}" cy="${cy}" r="3" style="fill:var(--ink)"/>`;
      h += `<text x="${X(-1) - 8}" y="${cy + 22}" text-anchor="end">t₊</text>`;
      h += `<text x="${cx + 6}" y="${cy + 22}">t₀</text>`;
      h += `<text x="${cx + R * 0.72 + 8}" y="${cy - R * 0.72 - 8}" class="m">|z| = 1</text>`;
      svg.innerHTML = h;
    }

    function drawStrip(res) {
      const svg = el.strip, W = svg.clientWidth, H = svg.clientHeight;
      if (!W || !H) return;
      if (!res || !res.ok) { svg.innerHTML = ""; return; }
      const span = Math.max(Math.abs(res.z0), Math.abs(res.ztm), 1e-12) * 1.25;
      const pad = 30, y = Math.round(H * 0.56), X = (z) => pad + ((z + span) / (2 * span)) * (W - 2 * pad);
      const tick = (z) => minus(Number(z.toPrecision(2)).toString());
      let h = `<text x="${pad}" y="16" class="m">Zoom on the semileptonic region (real axis)</text>`;
      h += `<line x1="${pad}" y1="${y}" x2="${W - pad}" y2="${y}" style="stroke:var(--muted);stroke-width:1"/>`;
      for (const z of [-span, 0, span]) {
        h += `<line x1="${X(z)}" y1="${y - 5}" x2="${X(z)}" y2="${y + 5}" style="stroke:var(--muted);stroke-width:1"/>`;
        h += `<text x="${X(z)}" y="${y + 24}" text-anchor="middle" class="m">${z === 0 ? "0" : tick(z)}</text>`;
      }
      h += `<line x1="${X(res.z0)}" y1="${y}" x2="${X(res.ztm)}" y2="${y}" style="stroke:var(--accent);stroke-width:8;stroke-linecap:round"/>`;
      for (const p of res.poles) if (p.z != null && Math.abs(p.z) <= span) h += cross(X(p.z), y, 6);
      h += `<text x="${X(res.z0)}" y="${y - 14}" text-anchor="middle">z(0)</text>`;
      h += `<text x="${X(res.ztm)}" y="${y - 14}" text-anchor="middle">z(t₋)</text>`;
      svg.innerHTML = h;
    }

    function renderResults(res) {
      if (!res.ok) { el.results.innerHTML = `<p class="hint">Check the inputs: ${esc(res.error)}.</p>`; return; }
      const rows = [
        ["t₊", `${ft(res.tp)} GeV²`], ["t₋", `${ft(res.tm)} GeV²`], ["t₀", `${ft(res.t0)} GeV²`],
        ["z(0)", fz(res.z0)], ["z(t₋)", fz(res.ztm)], ["max |z| on [0, t₋]", fz(res.zmax)],
      ];
      let h = `<table><tbody>${rows.map(([k, v]) => `<tr><th scope="row">${k}</th><td class="num">${v}</td></tr>`).join("")}</tbody></table>`;
      if (res.poles.length) {
        h += `<table><thead><tr><th>Pole m [GeV]</th><th>t = m² [GeV²]</th><th>z<sub>p</sub></th><th>Note</th></tr></thead><tbody>`;
        h += res.poles.map((p) => `<tr><td class="num">${esc(p.m)}</td><td class="num">${ft(p.t)}</td><td class="num">${p.z == null ? "—" : fz(p.z)}</td><td>${esc(p.note)}</td></tr>`).join("");
        h += `</tbody></table>`;
      }
      el.results.innerHTML = h;
    }

    /* ---------- reproducibility ---------- */
    function snippet(s) {
      const t0line = { tm: "t0 = tm", opt: "t0 = tp * (1 - sqrt(1 - tm / tp))  # symmetric choice", zero: "t0 = 0.0" }[s.t0mode] || `t0 = ${s.t0}  # custom`;
      const L = [
        "# Reproduces the numbers above. Standalone: no packages needed.",
        "from math import sqrt",
        "",
        `mB, mM = ${s.mB}, ${s.mM}  # GeV`,
        "tm = (mB - mM)**2  # t_- [GeV^2]",
        s.tpmode === "custom" ? `tp = ${s.tp}  # t_+ [GeV^2], custom` : "tp = (mB + mM)**2  # t_+ [GeV^2]",
        t0line,
        "",
        "def z(t):",
        "    a, b = sqrt(tp - t), sqrt(tp - t0)",
        "    return (a - b) / (a + b)",
        "",
        'print(f"t+ = {tp:.4f}, t- = {tm:.4f}, t0 = {t0:.4f}  [GeV^2]")',
        'print(f"z(0) = {z(0.0):.6f}, z(t-) = {z(tm):.6f}")',
      ];
      if (s.poles.length) {
        L.push(`for m in [${s.poles.join(", ")}]:`, "    if m * m < tp:", '        print(f"pole m = {m} GeV: z_p = {z(m * m):.6f}")');
      }
      return L.join("\n");
    }

    function permalink(s) {
      const p = new URLSearchParams();
      p.set("mB", s.mB); p.set("mM", s.mM);
      if (s.tpmode === "custom") p.set("tp", s.tp);
      p.set("t0", s.t0mode === "custom" ? s.t0 : s.t0mode);
      if (s.poles.length) p.set("poles", s.poles.join(","));
      return `${location.href.split(/[?#]/)[0]}?${p.toString()}`;
    }

    function restoreFromURL() {
      let p;
      try { p = new URLSearchParams(location.search); } catch (e) { return; }
      if (p.has("mB")) el.mB.value = p.get("mB");
      if (p.has("mM")) el.mM.value = p.get("mM");
      if (p.has("tp")) { el.tpmode.value = "custom"; el.tp.value = p.get("tp"); }
      if (p.has("t0")) {
        const v = p.get("t0");
        if (["tm", "opt", "zero"].includes(v)) el.t0mode.value = v;
        else { el.t0mode.value = "custom"; el.t0.value = v; }
      }
      if (p.has("poles")) el.poles.value = p.get("poles");
    }

    let msgTimer = null;
    function say(msg) {
      el.copied.textContent = msg;
      clearTimeout(msgTimer);
      msgTimer = setTimeout(() => { el.copied.textContent = ""; }, 5000);
    }
    async function copy(text, ok, fallback) {
      try { await navigator.clipboard.writeText(text); say(ok); }
      catch (e) { fallback(); }
    }

    /* ---------- wiring ---------- */
    function syncCustomFields() {
      const s = readState();
      el.tp.hidden = el.tpmode.value !== "custom";
      el.t0.hidden = el.t0mode.value !== "custom";
      if (!el.tp.hidden && el.tp.value === "" && Number.isFinite(s.mB + s.mM)) el.tp.value = ((s.mB + s.mM) ** 2).toFixed(4);
      if (!el.t0.hidden && el.t0.value === "" && last && last.res.ok) el.t0.value = last.res.t0.toFixed(4);
    }

    function update() {
      const s = readState();
      const res = compute(s);
      last = { s, res };
      renderResults(res);
      drawDisk(res);
      drawStrip(res);
      if (!el.snippet.hidden) el.snippet.firstElementChild.textContent = snippet(s);
    }

    for (const k of ["mB", "mM", "tp", "t0", "poles"]) el[k].addEventListener("input", update);
    for (const k of ["tpmode", "t0mode"]) el[k].addEventListener("change", () => { syncCustomFields(); update(); });
    el.snipBtn.addEventListener("click", () => {
      el.snippet.hidden = !el.snippet.hidden;
      el.snipBtn.setAttribute("aria-expanded", String(!el.snippet.hidden));
      el.snipBtn.textContent = el.snippet.hidden ? "Show Python snippet" : "Hide Python snippet";
      if (!el.snippet.hidden) el.snippet.firstElementChild.textContent = snippet(readState());
    });
    el.copyBtn.addEventListener("click", () => {
      const text = snippet(readState());
      copy(text, "Snippet copied.", () => {
        el.snippet.hidden = false; el.snippet.firstElementChild.textContent = text;
        el.snipBtn.textContent = "Hide Python snippet"; el.snipBtn.setAttribute("aria-expanded", "true");
        say("Copying is blocked here: select the snippet and copy it by hand.");
      });
    });
    el.linkBtn.addEventListener("click", () => {
      const url = permalink(readState());
      copy(url, "Permalink copied.", () => say(url));
    });

    const ro = new ResizeObserver(() => { if (last) { drawDisk(last.res); drawStrip(last.res); } });
    ro.observe(el.disk);
    ro.observe(el.strip);

    restoreFromURL();
    syncCustomFields();
    update();

    /* ---------- Python engine ---------- */
    const loadScript = (src) => new Promise((resolve, reject) => {
      const sc = document.createElement("script");
      sc.src = src; sc.async = true;
      sc.onload = resolve;
      sc.onerror = () => reject(new Error(`could not load ${src}`));
      document.head.appendChild(sc);
    });

    (async () => {
      try {
        if (typeof window.loadPyodide !== "function") await loadScript(`${PYODIDE_BASE}pyodide.js`);
        const py = await window.loadPyodide({ indexURL: PYODIDE_BASE });
        const resp = await fetch(PY_URL);
        if (!resp.ok) throw new Error(`HTTP ${resp.status} for ${PY_URL}`);
        py.runPython(await resp.text());
        const fn = py.globals.get("compute_json");
        // Cross-check before switching engines: Python and JS must agree.
        const s = readState();
        const a = JSON.parse(fn(JSON.stringify(s))), b = jsCompute(s);
        if (a.ok && b.ok && (Math.abs(a.z0 - b.z0) > 1e-12 || Math.abs(a.ztm - b.ztm) > 1e-12)) throw new Error("Python and JS results disagree");
        pyCompute = fn;
        el.dot.classList.add("ready");
        el.engine.textContent = `Computed in Python (Pyodide ${py.version}) in your browser; JavaScript only draws.`;
        update();
      } catch (e) {
        console.warn("[zmap] Python runtime unavailable:", e);
        el.engine.textContent = "The Python runtime could not load here, so the JavaScript reference implementation (same formulas) is computing the results.";
      }
    })();
  }
}
