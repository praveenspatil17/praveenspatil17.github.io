/* Sum-rule widget (tools/sumrules).
 *
 * The derivation steps and the functions SUMRULES_FN come from sumrules-data.js, which _sumrules/build.py
 * generates from the Python package in sumrulelab/. This file integrates, scans and draws. The button
 * "Re-derive in Python" runs the package itself in the browser (Pyodide + SymPy) and compares.
 */
{
  const node = typeof document === "undefined";
  const D = node ? require("./sumrules-data.js").SUMRULES_DATA : SUMRULES_DATA;
  const F = node ? require("./sumrules-data.js").SUMRULES_FN : SUMRULES_FN;

  /* ---------- numerics ---------- */
  const GL = (() => { // Gauss-Legendre nodes and weights on [-1, 1]
    const n = 48, x = [], w = [];
    for (let i = 0; i < n; i++) {
      let z = Math.cos(Math.PI * (i + 0.75) / (n + 0.5)), dp = 1;
      for (let it = 0; it < 100; it++) {
        let p0 = 1, p1 = z;
        for (let k = 2; k <= n; k++) [p0, p1] = [p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k];
        dp = n * (z * p1 - p0) / (z * z - 1);
        const dz = p1 / dp; z -= dz;
        if (Math.abs(dz) < 1e-15) break;
      }
      x.push(z); w.push(2 / ((1 - z * z) * dp * dp));
    }
    return { x, w };
  })();
  const integrate = (f, a, b) => { const h = (b - a) / 2, m = (a + b) / 2; let s = 0; for (let i = 0; i < GL.x.length; i++) s += GL.w[i] * f(m + h * GL.x[i]); return s * h; };

  function twoPoint(c, v) {
    const f = F[c], T = 1 / v.M2, th = v.MQ ** 2, a = [T, v.MQ, v.qq, v.GG, v.m02];
    if (!(v.MQ > 0 && v.M2 > 0)) throw new Error("the quark mass and M² must be positive");
    if (!(v.s0 > th)) throw new Error("s₀ must lie above the threshold m_Q²");
    const g = (s) => f.rho(s, v.MQ) * Math.exp(-s * T);
    const pert = integrate(g, th, v.s0), dpert = -integrate((s) => s * g(s), th, v.s0);
    let tail = 0; for (let k = 0; k < 10; k++) tail += integrate(g, v.s0 + 5 * k * v.M2, v.s0 + 5 * (k + 1) * v.M2);
    const t = { pert, qq: f.qq(...a), GG: f.GG(...a), mix: f.mix(...a) };
    const P = t.pert + t.qq + t.GG + t.mix, dP = dpert + f.dqq(...a) + f.dGG(...a) + f.dmix(...a);
    if (!(P > 0)) throw new Error("the sum rule is negative here, so f² < 0: no hadron can be extracted at this point");
    if (!(-dP / P > 0)) throw new Error("the mass sum rule gives M_H² < 0 at this point");
    const M_H = Math.sqrt(-dP / P), m = Number.isFinite(v.MH) && v.MH > 0 ? v.MH : M_H;
    const share = {}; for (const k in t) share[k] = t[k] / P;
    return { f_H: Math.sqrt(P * Math.exp(m * m * T) / m ** D[c].power), M_H, pole: P / (P + tail), share };
  }

  const phi = (u, a2, a4) => { const x = 2 * u - 1; return 6 * u * (1 - u) * (1 + a2 * 1.5 * (5 * x * x - 1) + a4 * 1.875 * (21 * x ** 4 - 14 * x * x + 1)); };
  function fplus(v, q2) {
    if (!(v.mb > 0 && v.M2 > 0 && v.fB > 0 && v.mB > 0)) throw new Error("masses, f_B and M² must be positive");
    if (!(v.s0 > v.mb ** 2)) throw new Error("s₀ must lie above m_b²");
    if (!(q2 < v.mb ** 2)) throw new Error("q² must stay below m_b² (and well below it for the light-cone expansion)");
    const u0 = (v.mb ** 2 - q2) / (v.s0 - q2);
    return v.fpi * v.mb ** 2 / (2 * v.fB * v.mB ** 2) * integrate((u) => phi(u, v.a2, v.a4) / u * Math.exp(v.mB ** 2 / v.M2 - (v.mb ** 2 - (1 - u) * q2) / (u * v.M2)), u0, 1);
  }

  if (node) module.exports = { twoPoint, fplus };
  else {
    const PYODIDE_BASE = "https://cdn.jsdelivr.net/pyodide/v0.29.5/full/"; // full distribution: SymPy is needed
    const SRC = document.currentScript ? document.currentScript.src : location.href;
    const PKG = new URL("../../sumrulelab/", SRC).href;
    const root = document.getElementById("sumrules");
    if (root) start();

    function start() {
      const $ = (id) => document.getElementById("sr-" + id);
      const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
      const minus = (s) => String(s).replace(/^-/, "−");
      const num = (v) => { const x = parseFloat(String(v).trim().replace(",", ".")); return Number.isFinite(x) ? x : NaN; };
      const NAME = { P: "pseudoscalar", S: "scalar", V: "vector", A: "axial vector" };

      const COMMON = { qq: -0.0206, GG: 0.012, m02: 0.8 };
      const START = { // illustrative starting values, GeV units
        b: { MQ: 4.18, lo: 3, hi: 10, ds: 1.5, P: { s0: 35.6, M2: 5, MH: 5.279 }, V: { s0: 35.6, M2: 5, MH: 5.325 }, S: { s0: 39, M2: 7, MH: "" }, A: { s0: 39, M2: 7, MH: "" } },
        c: { MQ: 1.27, lo: 1, hi: 4, ds: 0.5, P: { s0: 6, M2: 2, MH: 1.867 }, V: { s0: 6.5, M2: 2, MH: 2.010 }, S: { s0: 8, M2: 3, MH: "" }, A: { s0: 8, M2: 3, MH: "" } },
        L: { mb: 4.18, mB: 5.279, fB: 0.1894, fpi: 0.1302, s0: 35.75, M2: 16, a2: 0.16, a4: 0.04 },
      };
      const FIELDS = {
        two: [["MQ", "m<sub>Q</sub> [GeV]", 0.01], ["MH", "M<sub>H</sub> used in f<sub>H</sub> [GeV]", 0.001], ["s0", "s₀ [GeV²]", 0.1], ["M2", "Borel M² [GeV²]", 0.1], ["qq", "⟨q̄q⟩ [GeV³]", 0.0001], ["GG", "⟨α<sub>s</sub>G²/π⟩ [GeV⁴]", 0.001], ["m02", "m₀² [GeV²]", 0.05]],
        L: [["mb", "m<sub>b</sub> [GeV]", 0.01], ["mB", "m<sub>B</sub> [GeV]", 0.001], ["fB", "f<sub>B</sub> [GeV]", 0.001], ["fpi", "f<sub>π</sub> [GeV]", 0.0001], ["s0", "s₀ [GeV²]", 0.1], ["M2", "Borel M² [GeV²]", 0.5], ["a2", "a₂(φ<sub>π</sub>)", 0.01], ["a4", "a₄(φ<sub>π</sub>)", 0.01]],
      };
      let live = {}, scan = null, py = null, busy = false;

      const isL = () => $("rule").value === "L";
      const fields = () => (isL() ? FIELDS.L : FIELDS.two);
      function buildForm(vals) {
        const st = isL() ? START.L : { ...COMMON, MQ: START[$("flav").value].MQ, ...START[$("flav").value][$("rule").value] };
        $("flavrow").hidden = isL(); $("ykindrow").hidden = isL();
        $("fields").innerHTML = fields().map(([k, l, step]) => `<div><label for="sr-f-${k}">${l}</label><input id="sr-f-${k}" type="number" step="${step}" inputmode="decimal" value="${esc(vals && vals[k] != null ? vals[k] : st[k])}"${k === "MH" ? ' placeholder="from the sum rule"' : ""}></div>`).join("");
        for (const [k] of fields()) $("f-" + k).addEventListener("input", update);
      }
      const read = () => Object.fromEntries(fields().map(([k]) => [k, num($("f-" + k).value)]));

      /* ---------- results ---------- */
      function update() {
        const v = read(), L = isL(), c = $("rule").value; scan = null;
        const bad = fields().find(([k]) => k !== "MH" && !Number.isFinite(v[k]));
        try {
          if (bad) throw new Error("one of the inputs is empty");
          if (L) {
            const q = [0, 5, 10].filter((x) => x < v.mb ** 2 - 1);
            $("results").innerHTML = `<table><tbody>${q.map((x) => `<tr><th scope="row">f₊(${x} GeV²), twist 2</th><td class="num">${fplus(v, x).toFixed(4)}</td></tr>`).join("")}</tbody></table>`;
            const hi = Math.min(12, v.mb ** 2 - 2), xs = Array.from({ length: 49 }, (_, i) => hi * i / 48);
            scan = { x: xs, xl: "q² [GeV²]", yl: "f₊(q²), twist 2 only", d: 3, unit: "", curves: [{ name: "f₊", main: true, y: xs.map((x) => fplus(v, x)) }], ok: null };
          } else {
            const r = twoPoint(c, v), pc = (x) => minus((100 * x).toFixed(1)) + "%";
            const rows = [["Decay constant f<sub>H</sub>", `${(1000 * r.f_H).toFixed(1)} MeV`], ["Mass M<sub>H</sub> from the sum rule", `${r.M_H.toFixed(3)} GeV`], ["Pole contribution", pc(r.pole)],
              ["Perturbative share", pc(r.share.pert)], ["⟨q̄q⟩ share", pc(r.share.qq)], ["⟨G²⟩ share", pc(r.share.GG)], ["⟨q̄Gq⟩ share", pc(r.share.mix)]];
            $("results").innerHTML = `<table><tbody>${rows.map(([k, x]) => `<tr><th scope="row">${k}</th><td class="num">${x}</td></tr>`).join("")}</tbody></table>`;
            const S = START[$("flav").value], lo = Math.min(S.lo, 0.8 * v.M2), hi = Math.max(S.hi, 1.3 * v.M2), n = 57;
            const xs = Array.from({ length: n }, (_, i) => lo + (hi - lo) * i / (n - 1)), mass = $("ykind").value === "M";
            const at = (s0, M2) => { try { return twoPoint(c, { ...v, s0, M2 }); } catch (e) { return null; } };
            const mk = (s0, main) => { const R = xs.map((x) => at(s0, x)); return { name: `s₀ = ${+s0.toFixed(2)}`, main, R, y: R.map((q) => (q ? (mass ? q.M_H : 1000 * q.f_H) : NaN)) }; };
            const cs = [mk(v.s0 + S.ds, false), mk(v.s0, true), mk(v.s0 - S.ds, false)].filter((q) => q.y.some(Number.isFinite));
            scan = { x: xs, xl: "Borel parameter M² [GeV²]", yl: mass ? "M_H [GeV]" : "f_H [MeV]", d: mass ? 3 : 1, unit: mass ? " GeV" : " MeV", curves: cs, mark: v.M2,
              ok: cs.find((q) => q.main).R.map((q) => !!q && q.pole >= 0.5 && Math.abs(q.share.mix) <= 0.1) };
          }
        } catch (e) { $("results").innerHTML = `<p class="hint">Check the inputs: ${esc(e.message)}.</p>`; scan = null; }
        draw(); table();
        if (!$("snippet").hidden) $("snippet").firstElementChild.textContent = snippet();
      }

      /* ---------- plot ---------- */
      let geo = null;
      function ticks(a, b, n) { const r = (b - a) / n, p = 10 ** Math.floor(Math.log10(r)), s = [1, 2, 2.5, 5, 10].map((k) => k * p).find((k) => k >= r), o = []; for (let t = Math.ceil(a / s - 1e-9) * s; t <= b + 1e-9 * s; t += s) o.push(+t.toFixed(10)); return o; }
      const label = (s) => s.replace("f_H", "f<tspan dy='3' font-size='10'>H</tspan><tspan dy='-3'> </tspan>").replace("M_H", "M<tspan dy='3' font-size='10'>H</tspan><tspan dy='-3'> </tspan>");
      function draw() {
        const svg = $("plot"), W = svg.clientWidth, H = svg.clientHeight; geo = null; $("tip").hidden = true;
        const ys = scan ? scan.curves.flatMap((c) => c.y.filter(Number.isFinite)) : [];
        $("window").textContent = "";
        if (!W || !H || !ys.length) { svg.innerHTML = ""; return; }
        const mid = scan.curves.find((c) => c.main).y.filter(Number.isFinite).sort((a, b) => a - b), med = mid[mid.length >> 1];
        let y0 = Math.min(...ys), y1 = Math.min(Math.max(...ys), 2.2 * med); const pad = 0.08 * (y1 - y0 || 1); y0 = Math.max(0, y0 - pad); y1 += pad;
        const l = 52, r = scan.curves.length > 1 ? 74 : 16, t = 26, b = 42, x0 = scan.x[0], x1 = scan.x[scan.x.length - 1];
        const X = (x) => l + (x - x0) / (x1 - x0) * (W - l - r), Y = (y) => H - b - (y - y0) / (y1 - y0) * (H - t - b);
        let h = `<defs><clipPath id="sr-clip"><rect x="${l}" y="${t}" width="${W - l - r}" height="${H - t - b}"/></clipPath></defs>`;
        if (scan.ok) {
          const on = scan.x.filter((_, i) => scan.ok[i]);
          if (on.length) {
            h += `<rect x="${X(on[0])}" y="${t}" width="${Math.max(2, X(on[on.length - 1]) - X(on[0]))}" height="${H - t - b}" style="fill:var(--field)"/>`;
            $("window").textContent = `Shaded: pole contribution at least 50% and ⟨q̄Gq⟩ share at most 10% for the central s₀, here M² = ${on[0].toFixed(1)} to ${on[on.length - 1].toFixed(1)} GeV²${on[on.length - 1] === x1 ? " (edge of the plot)" : ""}.`;
          } else $("window").textContent = "No M² in this range has both a pole contribution of at least 50% and a ⟨q̄Gq⟩ share of at most 10%.";
        } else $("window").textContent = "Leading twist only. Twist 3 is of similar size, so this curve is not the full form factor.";
        for (const y of ticks(y0, y1, 6)) h += `<line x1="${l}" x2="${W - r}" y1="${Y(y)}" y2="${Y(y)}" style="stroke:var(--line);stroke-width:1"/><text x="${l - 8}" y="${Y(y) + 4}" text-anchor="end" class="m">${+y.toFixed(4)}</text>`;
        for (const x of ticks(x0, x1, W < 420 ? 4 : 7)) h += `<text x="${X(x)}" y="${H - b + 18}" text-anchor="middle" class="m">${+x.toFixed(4)}</text>`;
        h += `<line x1="${l}" x2="${W - r}" y1="${H - b}" y2="${H - b}" style="stroke:var(--muted);stroke-width:1"/>`;
        h += `<text x="${l - 44}" y="14">${label(scan.yl)}</text><text x="${(l + W - r) / 2}" y="${H - 5}" text-anchor="middle">${scan.xl}</text>`;
        if (scan.mark) h += `<line x1="${X(scan.mark)}" x2="${X(scan.mark)}" y1="${t}" y2="${H - b}" style="stroke:var(--muted);stroke-width:1;stroke-dasharray:2 3"/>`;
        const ends = [];
        for (const c of scan.curves) {
          let d = "", pen = false; c.y.forEach((y, i) => { if (Number.isFinite(y)) { d += `${pen ? "L" : "M"}${X(scan.x[i]).toFixed(1)} ${Y(y).toFixed(1)}`; pen = true; } else pen = false; });
          h += `<path d="${d}" clip-path="url(#sr-clip)" style="fill:none;stroke:var(${c.main ? "--accent" : "--muted"});stroke-width:${c.main ? 2.5 : 1.5};stroke-linejoin:round${c.main ? "" : ";stroke-dasharray:6 4"}"/>`;
          ends.push({ c, y: Y(c.y[c.y.length - 1]) });
        }
        if (scan.curves.length > 1) {
          ends.sort((a, b2) => a.y - b2.y); for (let i = 1; i < ends.length; i++) ends[i].y = Math.max(ends[i].y, ends[i - 1].y + 15);
          for (const e of ends) h += `<text x="${W - r + 6}" y="${e.y + 4}"${e.c.main ? ' style="font-weight:600"' : ' class="m"'}>${e.c.name}</text>`;
        }
        h += `<g id="sr-cross"></g>`; svg.innerHTML = h; geo = { X, Y, l, r, t, b, W, H, x0, x1 };
      }
      function hover(ev) {
        if (!geo || !scan) return;
        const box = $("plot").getBoundingClientRect(), px = ev.clientX - box.left, n = scan.x.length;
        const i = Math.max(0, Math.min(n - 1, Math.round((px - geo.l) / (geo.W - geo.l - geo.r) * (n - 1)))), x = geo.X(scan.x[i]);
        $("cross").innerHTML = `<line x1="${x}" x2="${x}" y1="${geo.t}" y2="${geo.H - geo.b}" style="stroke:var(--ink);stroke-width:1"/>` + scan.curves.filter((c) => Number.isFinite(c.y[i]) && geo.Y(c.y[i]) >= geo.t).map((c) => `<circle cx="${x}" cy="${geo.Y(c.y[i])}" r="4" style="fill:var(${c.main ? "--accent" : "--muted"});stroke:var(--surface);stroke-width:2"/>`).join("");
        const tip = $("tip"); tip.hidden = false;
        tip.innerHTML = `<strong>${scan.mark ? "M²" : "q²"} = ${scan.x[i].toFixed(2)} GeV²</strong>` + scan.curves.map((c) => `<span>${c.name}: ${Number.isFinite(c.y[i]) ? c.y[i].toFixed(scan.d) + scan.unit : "no solution"}</span>`).join("");
        tip.style.left = `${Math.max(0, Math.min(geo.W - tip.offsetWidth, x > geo.W / 2 ? x - tip.offsetWidth - 12 : x + 12))}px`;
      }
      const leave = () => { $("tip").hidden = true; if ($("cross")) $("cross").innerHTML = ""; };
      function table() {
        $("scan").innerHTML = !scan ? "" : `<table><thead><tr><th>${scan.xl}</th>${scan.curves.map((c) => `<th>${c.name}${scan.unit ? ` [${scan.unit.trim()}]` : ""}</th>`).join("")}</tr></thead><tbody>${scan.x.map((x, i) => (i % 4 ? "" : `<tr><td class="num">${x.toFixed(2)}</td>${scan.curves.map((c) => `<td class="num">${Number.isFinite(c.y[i]) ? c.y[i].toFixed(scan.d) : "—"}</td>`).join("")}</tr>`)).join("")}</tbody></table>`;
      }

      /* ---------- derivation ---------- */
      let typesetting = Promise.resolve();
      function typeset(el) { // MathJax 3 or 4; waits until the page's own copy is ready
        const go = async () => {
          for (let k = 0; k < 150 && !(window.MathJax && MathJax.typesetPromise); k++) await new Promise((r) => setTimeout(r, 100));
          if (window.MathJax && MathJax.startup) await MathJax.startup.promise;
          if (window.MathJax && MathJax.typesetPromise) { MathJax.typesetClear && MathJax.typesetClear([el]); await MathJax.typesetPromise([el]); }
        };
        typesetting = typesetting.then(go).catch((e) => console.warn("[sumrules] MathJax:", e));
        return typesetting;
      }
      const open = new Set(["correlator", "wick", "sumrule"]); // steps the reader has open; kept when the sum rule changes
      const steps = () => live[$("rule").value] || D[$("rule").value].steps;
      function renderSteps() {
        $("steps").innerHTML = steps().map((s, i) => `<details data-key="${esc(s.key)}"${open.has(s.key) ? " open" : ""}><summary><span class="n">${i + 1}</span><span class="t">${esc(s.title)}</span><span class="chip">${esc(s.status)}</span></summary><div class="body">${s.html}</div></details>`).join("");
        syncAll(); typeset($("steps"));
      }
      const syncAll = () => { const d = [...$("steps").querySelectorAll("details")]; d.forEach((x) => (x.open ? open.add(x.dataset.key) : open.delete(x.dataset.key))); $("all").textContent = d.every((x) => x.open) ? "Close all steps" : "Open all steps"; };

      /* ---------- export ---------- */
      function snippet() {
        const v = read(), L = isL(), n = (x) => (Number.isFinite(x) ? x : "None");
        const head = "# Needs the sumrulelab/ folder from https://github.com/praveenspatil17/praveenspatil17.github.io\n# and: pip install sympy mpmath\n";
        if (L) return `${head}from sumrulelab import PionLCSR\n\nL = PionLCSR(a2=${n(v.a2)}, a4=${n(v.a4)})\nL.show()                         # every step, as LaTeX\nfor q2 in (0, 5, 10):            # LO, twist 2 only\n    print(q2, L.fplus(q2, mb=${n(v.mb)}, mB=${n(v.mB)}, fB=${n(v.fB)}, fpi=${n(v.fpi)}, s0=${n(v.s0)}, M2=${n(v.M2)}))\n`;
        return `${head}from sumrulelab import TwoPoint\n\nT = TwoPoint("${$("rule").value}")                # derives the OPE\nT.show()                         # every step, as LaTeX\nT.to_latex("derivation.tex")\nprint(T.numerics(MQ=${n(v.MQ)}, s0=${n(v.s0)}, M2=${n(v.M2)}, qq=${n(v.qq)}, GG=${n(v.GG)}, m0sq=${n(v.m02)}, MH=${n(v.MH)}))   # GeV units, LO\n`;
      }
      let timer = null;
      const say = (m) => { $("copied").textContent = m; clearTimeout(timer); timer = setTimeout(() => { $("copied").textContent = ""; }, 5000); };
      async function copy(text, ok) { try { await navigator.clipboard.writeText(text); say(ok); } catch (e) { say("Copying is blocked here. Use the download buttons, or select the snippet by hand."); } }
      function download(name, text) { const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], { type: "text/plain" })); a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); }
      function permalink() {
        const p = new URLSearchParams({ rule: $("rule").value }); if (!isL()) { p.set("flav", $("flav").value); p.set("y", $("ykind").value); }
        for (const [k] of fields()) p.set(k, $("f-" + k).value); return `${location.href.split(/[?#]/)[0]}?${p}`;
      }
      function restore() {
        const p = new URLSearchParams(location.search); if (!p.has("rule") || !D[p.get("rule")]) return null;
        $("rule").value = p.get("rule"); if (START[p.get("flav")]?.P) $("flav").value = p.get("flav"); if (["f", "M"].includes(p.get("y"))) $("ykind").value = p.get("y");
        return Object.fromEntries([...p].filter(([k]) => fields().some(([q]) => q === k)));
      }

      /* ---------- live Python ---------- */
      const PY = `
import json, sys, time, importlib
if '/home/pyodide' not in sys.path: sys.path.insert(0, '/home/pyodide')
import sympy
from sumrulelab import TwoPoint, PionLCSR
from sumrulelab.steps import to_html
def sr_run(arg):
    a = json.loads(arg); v = a['v']; t0 = time.time(); r = {}
    if a['rule'] == 'L':
        o = PionLCSR(v['a2'], v['a4'])
        r['num'] = [float(o.fplus(0, v['mb'], v['mB'], v['fB'], v['fpi'], v['s0'], v['M2']))]
    else:
        o = TwoPoint(a['rule']); n = o.numerics(v['MQ'], v['s0'], v['M2'], v['qq'], v['GG'], v['m02'], MH=v['MH'])
        r['num'] = [float(n['f_H']), float(n['M_H'])]
    r['steps'] = [{'key': s.key, 'title': s.title, 'status': s.status, 'html': to_html(s.latex)} for s in o.steps()]
    r['t'] = time.time() - t0; r['sympy'] = sympy.__version__
    return json.dumps(r)
`;
      const loadScript = (src) => new Promise((ok, no) => { const s = document.createElement("script"); s.src = src; s.onload = ok; s.onerror = () => no(new Error("could not load " + src)); document.head.appendChild(s); });
      async function runPython() {
        if (busy) return; busy = true; $("py").disabled = true;
        const note = (m, ready) => { $("engine").textContent = m; $("dot").classList.toggle("ready", !!ready); };
        try {
          if (!py) {
            note("Loading Python and SymPy (several MB, first time only)…");
            if (typeof window.loadPyodide !== "function") await loadScript(PYODIDE_BASE + "pyodide.js");
            const p = await window.loadPyodide({ indexURL: PYODIDE_BASE });
            await p.loadPackage("sympy");
            p.FS.mkdirTree("/home/pyodide/sumrulelab");
            for (const f of ["__init__.py", "engine.py", "steps.py", "twopoint.py", "lcsr.py"]) {
              const r = await fetch(PKG + f); if (!r.ok) throw new Error(`HTTP ${r.status} for ${f}`);
              p.FS.writeFile("/home/pyodide/sumrulelab/" + f, await r.text());
            }
            p.runPython(PY); py = p;
          }
          const rule = $("rule").value, v = read(); if (!Number.isFinite(v.MH)) v.MH = null;
          note("Deriving in Python…"); await new Promise((r) => setTimeout(r, 30));
          const r = JSON.parse(py.globals.get("sr_run")(JSON.stringify({ rule, v })));
          const js = rule === "L" ? [fplus(v, 0)] : ((q) => [q.f_H, q.M_H])(twoPoint(rule, v));
          const worst = Math.max(...js.map((x, i) => Math.abs(x / r.num[i] - 1)));
          if (!(worst < 1e-6)) throw new Error("Python and the page disagree: please report this");
          live[rule] = r.steps; renderSteps();
          note(rule === "L" ? `Computed in Python (SymPy ${r.sympy}) in your browser. f₊(0) agrees with the value above. This formula was worked out by hand; the engine checks its trace.`
            : `Re-derived in Python (SymPy ${r.sympy}) in your browser in ${r.t.toFixed(1)} s. The decay constant and mass agree with the values above. The ⟨G²⟩ coefficient is the stored result of a longer calculation.`, true);
        } catch (e) { console.warn("[sumrules]", e); const why = String(e.message).trim().split("\n").filter((x) => /Error|could not|HTTP|disagree/.test(x)).pop() || "unknown error"; note(`The live run failed: ${why.slice(0, 160)}. The stored derivation is still shown.`); }
        busy = false; $("py").disabled = false;
      }

      /* ---------- wiring ---------- */
      const file = () => (isL() ? "Bpi_tw2" : $("rule").value);
      function changed(vals) { buildForm(vals); $("wl").hidden = isL(); $("pdf").href = new URL(`../../examples/derivation_${file()}.pdf`, SRC).href; update(); }
      $("rule").addEventListener("change", () => { changed(); renderSteps(); });
      $("flav").addEventListener("change", () => changed());
      $("ykind").addEventListener("change", update);
      $("reset").addEventListener("click", () => changed());
      $("plot").addEventListener("pointermove", hover); $("plot").addEventListener("pointerdown", hover); $("plot").addEventListener("pointerleave", leave);
      $("steps").addEventListener("toggle", syncAll, true);
      $("all").addEventListener("click", () => { const d = [...$("steps").querySelectorAll("details")], o = !d.every((x) => x.open); d.forEach((x) => { x.open = o; }); if (o) D.P.steps.forEach((s) => open.add(s.key)); else open.clear(); });
      $("py").addEventListener("click", runPython);
      $("texcopy").addEventListener("click", () => copy(D[$("rule").value].tex, "LaTeX copied: a complete document."));
      $("tex").addEventListener("click", () => download(`derivation_${file()}.tex`, D[$("rule").value].tex));
      $("wl").addEventListener("click", () => download(`sumrule_${file()}.wl`, D[$("rule").value].wl));
      $("snipbtn").addEventListener("click", () => { const s = $("snippet"); s.hidden = !s.hidden; $("snipbtn").setAttribute("aria-expanded", String(!s.hidden)); $("snipbtn").textContent = s.hidden ? "Show Python snippet" : "Hide Python snippet"; if (!s.hidden) s.firstElementChild.textContent = snippet(); });
      $("link").addEventListener("click", () => { const u = permalink(); navigator.clipboard?.writeText(u).then(() => say("Permalink copied."), () => say(u)) ?? say(u); });
      new ResizeObserver(draw).observe($("plot"));
      changed(restore()); renderSteps();
    }
  }
}
