/* Light-cone sum rules page (tools/lcsr). Numerics: srcore.js. Shared interface: srui.js. */
(() => {
  const root = document.getElementById("lcsr"); if (!root) return;
  const D = SUMRULES_DATA, { LCSR, Channel, DEF, bcl } = SRCORE, U = SRUI, { esc, sub, num } = U, $ = (id) => document.getElementById("lc-" + id), P = D.lc.proc;
  const NAME = { "B->pi": "B → π", "B->K": "B → K", "Bs->K": "Bₛ → K", "D->pi": "D → π", "D->K": "D → K" }, FF = { fp: "f₊", f0: "f₀", fT: "f_T" }, HN = { B: "f_B", Bs: "f_Bs", D: "f_D" };
  const MUD = 0.00345, say = U.sayer($("copied")), bar = U.toolbar(say), plot = U.linePlot($("plot"), $("tip")), renderSteps = U.stepList($("steps"), $("all"), ["correlator", "ope", "sumrule"]);
  const lo = {}; let last = null, live = null;
  $("proc").innerHTML = Object.keys(P).map((k) => `<option value="${k}">${NAME[k]}</option>`).join("");
  const proc = () => $("proc").value, val = (k) => num($("f-" + k).value);
  const fields = () => { const c = P[proc()], l = D.lc.lcda[c.P], q = c.Q; return [["s0", "s₀ [GeV²]", 0.25, c.s0], ["M2", "Borel M² [GeV²]", 0.5, c.M2], ["mu", "Scale μ [GeV]", 0.1, c.mu], ["mQ0", `m<sub>${q}</sub>(m<sub>${q}</sub>) [GeV]`, 0.01, DEF["m" + q]], ["a1", "a₁(1 GeV)", 0.01, l.a1], ["a2", "a₂(1 GeV)", 0.01, l.a2], ["a4", "a₄(1 GeV)", 0.01, l.a4], ["f", `f<sub>${c.P === "pi" ? "π" : "K"}</sub> [GeV]`, 0.0001, l.f], ["fH", `${sub(HN[c.H])} [GeV]`, 0.001, ""]]; };
  function build(vals) {
    $("fields").innerHTML = fields().map(([k, l, d, v]) => `<div><label for="lc-f-${k}">${l}</label><input id="lc-f-${k}" type="number" step="${d}" inputmode="decimal" value="${esc(vals && vals[k] != null ? vals[k] : v)}"></div>`).join("");
    for (const i of $("fields").querySelectorAll("input")) i.addEventListener("input", update);
    update();
  }
  function fHof() { // decay constant of the heavy meson
    const c = P[proc()], m = $("fhmode").value; if (m === "hand") return val("fH"); if (m === "flag") return D.lc.fH[c.H];
    const key = [c.H, val("mu"), val("mQ0")].join(); if (!(key in lo)) { const r = new Channel(c.Q + c.q + "P", { order: 0, ["m" + c.Q]: val("mQ0") }).result(c.mH, c.Q === "b" ? 5.5 : 2, val("mu")); lo[key] = r ? r.f : NaN; } return lo[key];
  }
  function update() {
    const k = proc(), c = P[k], fq = $("ff").value; last = null; $("f-fH").disabled = $("fhmode").value !== "hand"; renderSteps(live || D.der.lc.steps, live ? "lc*" : "lc");
    try {
      for (const [x] of fields()) if (x !== "fH" && !Number.isFinite(val(x))) throw new Error("one of the inputs is empty");
      if (!(val("mu") >= 1 && val("mu") <= 10)) throw new Error("μ must lie between 1 and 10 GeV");
      const fH = fHof(); if (!(fH > 0)) throw new Error("the decay constant must be positive"); if ($("fhmode").value !== "hand") $("f-fH").value = fH.toFixed(4);
      const L = new LCSR({ ...c, s0: val("s0"), M2: val("M2"), mu: val("mu") }, { f: val("f"), a1: val("a1"), a2: val("a2"), a4: val("a4") }, { ...DEF, ["m" + c.Q]: val("mQ0"), mud: MUD }, fH), pts = c.Q === "b" ? [0, 5, 10] : [0, 0.2, 0.4], T = pts.map((q) => L.ff(q));
      last = { L, k, c, fH };
      $("results").innerHTML = `<table><thead><tr><th>q² [GeV²]</th>${pts.map((q) => `<th class="num">${q}</th>`).join("")}</tr></thead><tbody>${Object.keys(FF).map((f) => `<tr><th scope="row">${sub(FF[f])}</th>${T.map((t) => `<td class="num">${t[f].toFixed(3)}</td>`).join("")}</tr>`).join("")}<tr><th scope="row">f₊, twist 2 only</th>${pts.map((q) => `<td class="num">${L.ff(q, 2).fp.toFixed(3)}</td>`).join("")}</tr></tbody></table><p class="hint">At μ = ${val("mu")} GeV: m<sub>${c.Q}</sub> = ${L.mQ.toFixed(3)} GeV, μ<sub>${c.P === "pi" ? "π" : "K"}</sub> = ${L.muP.toFixed(2)} GeV.</p>`;
      draw(fq); compare(T[0].fp);
    } catch (e) { $("results").innerHTML = `<p class="hint">Check the inputs: ${esc(e.message)}.</p>`; plot(null); $("cmp").innerHTML = ""; $("note").textContent = ""; }
    if (!$("snippet").hidden) $("snippet").firstElementChild.textContent = snippet();
  }
  const range = (a, b, n) => Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
  function draw(f) {
    const { L, k, c } = last, b = c.Q === "b", qm = b ? 12 : 0.5, qmax = (c.mH - c.mP) ** 2, xs = range(0, qm, 41), B = D.lattice.bcl[k], E = D.eos[k], cs = [];
    if (f !== "f0") cs.push({ name: `${FF[f]} here, twist 2`, x: xs, y: xs.map((q) => L.ff(q, 2)[f]), dash: "2 3" });
    cs.push({ name: `${FF[f]} here, twist 2 and 3`, main: true, x: xs, y: xs.map((q) => L.ff(q)[f]) });
    if (E) cs.push({ name: `EOS, O(αₛ)`, dash: "7 4", x: D.eos.q2, y: E[f] });
    let x1 = b ? 12 : qm; const pts = [];
    if (B && f !== "fT") { const g = bcl(B, c.mH, c.mP)[f], hi = Math.min(20, 0.985 * qmax); cs.push({ name: "FLAG fit, extrapolated", color: "--pole", dash: "2 4", x: range(0, B.q2[0], 41), y: range(0, B.q2[0], 41).map(g) }, { name: "FLAG fit", color: "--pole", x: range(B.q2[0], hi, 25), y: range(B.q2[0], hi, 25).map(g) }); x1 = hi; }
    if (!b && f !== "fT") { const a = D.lattice.ff0[k][0]; pts.push({ x: 0, y: a[1], e: a[2] }); } if (k === "B->K" && f !== "fT") pts.push({ x: 0, y: 0.332, e: 0.012 });
    plot({ x0: 0, x1, xl: "q² [GeV²]", yl: `${FF[f]}(q²)`, curves: cs, points: pts, y0: 0, fmtx: (x) => `q² = ${x.toFixed(b ? 1 : 2)} GeV²`, fmty: (y) => y.toFixed(3) });
    $("legend").innerHTML = cs.map((q) => `<span><i style="border-top-color:var(${q.color || (q.main ? "--accent" : "--muted")});border-top-style:${q.dash ? (q.dash[0] === "2" ? "dotted" : "dashed") : "solid"}"></i>${sub(q.name)}</span>`).join("") + (pts.length ? `<span><i class="pt"></i>${b ? "HPQCD 22" : "FLAG average, 2+1+1"}</span>` : "");
    $("note").textContent = [b ? "The light-cone expansion holds up to about q² = 12 GeV²." : "For charm the light-cone expansion holds only near q² = 0.", B && f !== "fT" ? "The FLAG curve uses the central fit coefficients. Lattice data constrain it roughly above 17 GeV²; below that it is an extrapolation, and its uncertainty there is large." : "", f === "fT" ? "f_T depends on the scale μ. No lattice comparison is stored for it.".replace("f_T", "The tensor form factor") : ""].filter(Boolean).join(" ");
  }
  function compare(v) {
    const { k } = last, R = D.lattice.refs, l = D.lattice.ff0[k] || [], rows = [{ head: "This page" }, { name: "LCSR, leading order, twist 2 and 3", v, kind: "me", up: 0, dn: 0 }], m = ([n, x, e, s, r]) => ({ name: n, v: x, up: e, dn: e, kind: s === "avg" ? "avg" : "lat", url: R[r].u });
    if (D.eos[k]) rows.push({ head: "Other sum rules" }, { name: "EOS 1.1.1, O(αₛ), twist 4, defaults", v: D.eos[k].fp[0], kind: "sr", up: 0, dn: 0, url: "https://eoshep.org/" });
    const a = l.filter((x) => x[3] === "avg"), i = l.filter((x) => x[3] !== "avg"), B = D.lattice.bcl[k]; if (a.length) rows.push({ head: "FLAG averages" }, ...a.map(m)); if (i.length) rows.push({ head: "Individual lattice results" }, ...i.map(m));
    if (B) rows.push({ head: "FLAG fit, extrapolated to q² = 0" }, { name: "Central value only", v: bcl(B, P[k].mH, P[k].mP).fp(0), kind: "lat", up: 0, dn: 0, url: R.flag.u });
    U.forest($("cmp"), rows, (r) => r.v.toFixed(r.kind === "me" || !r.up ? 3 : 4 - (r.up >= 0.01)) + (r.up ? ` ± ${r.up}` : ""));
  }
  function snippet() { const n = (k) => val(k), c = P[proc()]; return `# Needs the sumrulelab/ folder from https://github.com/praveenspatil17/praveenspatil17.github.io\n# and: pip install sympy mpmath\nfrom sumrulelab import LCSR\n\nL = LCSR("${proc()}", fH=${last ? +last.fH.toFixed(6) : "None"}, s0=${n("s0")}, M2=${n("M2")}, mu=${n("mu")}, m${c.Q}=${n("mQ0")}, a1=${n("a1")}, a2=${n("a2")}, a4=${n("a4")}, f=${n("f")})\nfor q2 in (${c.Q === "b" ? "0, 5, 10" : "0, 0.2, 0.4"}):\n    print(q2, L.ff(q2))            # f_+, f_0, f_T at leading order, twist 2 and 3\nL.show()                          # every step, as LaTeX\n`; }
  function mma() { if (!last) return null; const { L, c } = last, q = (x) => (+x).toPrecision(8); return `(* ${NAME[proc()]}. Download SumRuleLab.wl from this page first. *)\nGet["SumRuleLab.wl"];\nin = <|"M" -> ${q(L.mQ)}, "mH" -> ${c.mH}, "fH" -> ${q(L.fH)}, "mP" -> ${c.mP}, "fP" -> ${L.fP}, "muP" -> ${q(L.muP)}, "a1" -> ${q(L.a[1])}, "a2" -> ${q(L.a[2])}, "a4" -> ${q(L.a[4])}, "s0" -> ${L.c.s0}, "B" -> ${L.c.M2}|>;\nTable[{q2, LCSRFormFactors[q2, in]}, {q2, ${c.Q === "b" ? "{0., 5., 10.}" : "{0., 0.2, 0.4}"}}]\n`; }
  function permalink() { const p = new URLSearchParams({ proc: proc(), ff: $("ff").value, fh: $("fhmode").value }); for (const [k, , , d] of fields()) if (k !== "fH" ? val(k) !== d : $("fhmode").value === "hand") p.set(k, val(k)); return `${location.href.split(/[?#]/)[0]}?${p}`; }
  async function runPython() {
    if (!last) return; const b = $("py"), note = (m, ok) => { $("engine").textContent = m; $("dot").classList.toggle("ready", !!ok); }; b.disabled = true;
    try {
      const p = await U.python(note), { L, k, fH } = last, c = P[k]; p.globals.set("lc_arg", JSON.stringify({ k, fH, kw: { s0: val("s0"), M2: val("M2"), mu: val("mu"), ["m" + c.Q]: val("mQ0"), a1: val("a1"), a2: val("a2"), a4: val("a4"), f: val("f") } }));
      const o = JSON.parse(p.runPython(`
import json, sympy
from sumrulelab import LCSR
from sumrulelab.steps import to_html
a = json.loads(lc_arg); l = LCSR(a['k'], fH=a['fH'], **a['kw'])
json.dumps({'r': l.ff(0.3), 'v': sympy.__version__, 'steps': [{'key': s.key, 'title': to_html(s.title)[3:-4], 'status': s.status, 'html': to_html(s.latex)} for s in l.steps()]})`)), r = L.ff(0.3);
      if (Object.keys(r).some((x) => Math.abs(o.r[x] / r[x] - 1) > 1e-6)) throw new Error("Python and the page disagree: please report this");
      live = o.steps; renderSteps(live, "lc*", true); note(`Computed in Python in your browser. All three form factors agree with the values above. These formulas are not generated by the engine: they are standard results, checked against EOS.`, true);
    } catch (e) { console.warn("[lcsr]", e); note(`The live run failed: ${U.why(e)}. The stored derivation is still shown.`); }
    b.disabled = false;
  }
  $("proc").addEventListener("change", () => build()); $("ff").addEventListener("change", () => last && draw($("ff").value)); $("fhmode").addEventListener("change", update); $("reset").addEventListener("click", () => { $("fhmode").value = "flag"; build(); }); $("py").addEventListener("click", runPython);
  $("texcopy").addEventListener("click", () => bar.copy(D.der.lc.tex, "LaTeX copied: a complete document.")); $("tex").addEventListener("click", () => bar.download("derivation_lcsr.tex", D.der.lc.tex));
  $("mma").addEventListener("click", () => { const m = mma(); if (m) bar.copy(m, "Mathematica input copied. It needs SumRuleLab.wl."); });
  $("snipbtn").addEventListener("click", () => { const s = $("snippet"); s.hidden = !s.hidden; $("snipbtn").setAttribute("aria-expanded", String(!s.hidden)); $("snipbtn").textContent = s.hidden ? "Show Python snippet" : "Hide Python snippet"; if (!s.hidden) s.firstElementChild.textContent = snippet(); });
  $("link").addEventListener("click", () => bar.copy(permalink(), "Permalink copied."));
  $("pdf").href = U.url("examples/derivation_lc.pdf");
  const v = Object.fromEntries(new URLSearchParams(location.search)); if (P[v.proc]) $("proc").value = v.proc; if (FF[v.ff]) $("ff").value = v.ff; if (["flag", "lo", "hand"].includes(v.fh)) $("fhmode").value = v.fh; build(P[v.proc] ? v : null);
})();
