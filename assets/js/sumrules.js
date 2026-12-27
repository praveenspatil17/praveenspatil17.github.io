/* Two-point sum rules page (tools/sumrules). Numerics: srcore.js. Shared interface: srui.js. Data: sumrules-data.js. */
(() => {
  const root = document.getElementById("sumrules"); if (!root) return;
  const D = SUMRULES_DATA, { Channel, DEF, ERR } = SRCORE, U = SRUI, { esc, sub, num } = U, $ = (id) => document.getElementById("sr-" + id);
  const STATE = {}; for (const g of D.states.groups) for (const s of g.states) STATE[s.id] = s;
  /* default Borel parameter and scale with the ranges used for the error estimate */
  const FAM = { cu: { M2: [2, 1.5, 2.5], mu: [1.5, 1.3, 3], lo: 1.2, hi: 4 }, bu: { M2: [5.5, 4.5, 6.5], mu: [3, 3, 5], lo: 3, hi: 10 }, bc: { M2: [8, 6, 10], mu: [3, 2.5, 5], lo: 5, hi: 14 }, cc: { M2: [3.5, 2.5, 4.5], mu: [1.5, 1.3, 3], lo: 2, hi: 7 }, bb: { M2: [14, 10, 18], mu: [4.2, 3, 6], lo: 8, hi: 30 } };
  FAM.cs = FAM.cu; FAM.bs = FAM.bu;
  const PW = { cu: [2.5, 2.2, 3], cs: [2.5, 2.2, 3], bu: [7, 6, 8], bs: [7, 6, 8], bc: [10, 8, 12], cc: [3.5, 2.8, 4.5], bb: [22, 19, 26] }; // S and A channels
  const M2of = (ch) => ("SA".includes(ch[2]) ? PW : { [ch.slice(0, 2)]: FAM[ch.slice(0, 2)].M2 })[ch.slice(0, 2)];
  const LAB = { aMZ: "α<sub>s</sub>(M<sub>Z</sub>)", mb: "m<sub>b</sub>(m<sub>b</sub>) [GeV]", mc: "m<sub>c</sub>(m<sub>c</sub>) [GeV]", ms: "m<sub>s</sub>(2 GeV) [GeV]", cbrt: "−⟨q̄q⟩<sup>1/3</sup>(2 GeV) [GeV]", kappa: "⟨s̄s⟩/⟨q̄q⟩", GG: "⟨α<sub>s</sub>G²/π⟩ [GeV⁴]", m02: "m₀² [GeV²]", rvac: "r<sub>vac</sub> (four-quark)" };
  const STEP = { aMZ: 0.0005, mb: 0.01, mc: 0.01, ms: 0.005, cbrt: 0.005, kappa: 0.1, GG: 0.004, m02: 0.1, rvac: 0.1 };
  const pars = (ch) => ["aMZ", ...(ch[0] === "b" ? ["mb"] : []), ...(ch[0] === "c" || ch[1] === "c" ? ["mc"] : []), ...(ch[1] === "s" ? ["ms"] : []), ...("cb".includes(ch[1]) ? ["GG"] : ["cbrt", ...(ch[1] === "s" ? ["kappa"] : []), "GG", "m02", "rvac"])];
  const derKey = (ch) => (ch[1] === ch[0] ? "hq" : ch[1] === "c" ? "hh" : "hl") + ch[2];
  const pdgNum = (m, e) => { const d = Math.min(3, Math.max(0, 1 - Math.floor(Math.log10(e)))); return `${m.toFixed(d)} ± ${e.toFixed(d) > 0 ? e.toFixed(d) : e.toPrecision(1)}`; };
  const say = U.sayer($("copied")), bar = U.toolbar(say), plot = U.linePlot($("plot"), $("tip")), renderSteps = U.stepList($("steps"), $("all"), ["correlator", "wick", "nlo", "sumrule"]);
  let live = {}, token = 0, last = null;

  $("state").innerHTML = D.states.groups.map((g) => `<optgroup label="${esc(g.name)}">${g.states.map((s) => `<option value="${s.id}">${esc(s.label.replace(/_/g, ""))}, ${esc(s.jp)}${s.ch ? "" : " (planned)"}</option>`).join("")}</optgroup>`).join("");
  const st = () => STATE[$("state").value], ch = () => st().ch, val = (k) => num($("f-" + k).value);

  function build(vals) {
    const s = st(), c = s.ch; $("calc").hidden = !c; $("pending").hidden = !!c; $("out").hidden = !c; $("dersec").hidden = !c;
    $("pdg").innerHTML = `<strong>${sub(s.label)}</strong>, J<sup>PC</sup> = ${esc(s.jp)}, ${esc(s.qc)}. ` + (s.mass ? `PDG ${esc(D.states.edition)} mass: ${pdgNum(1000 * s.mass, 1000 * s.err)} MeV.` : "No measured mass, so s₀ is set by hand and the mass is a prediction.");
    if (!c) { $("pending").textContent = `Not computed yet. ${s.note}`; plot(null); return; }
    const f = FAM[c.slice(0, 2)], g = (k, d) => (vals && vals[k] != null ? vals[k] : d), free = !s.mass;
    $("s0mode").value = free ? "hand" : g("mode", "fit"); $("s0mode").disabled = free;
    const same = { bu: 5.2797, bs: 5.3669, bc: 6.2745 }[c.slice(0, 2)], s00 = free ? +((same + ({ P: 0.6, V: 0.6, S: 1.0, A: 1.05 })[c[2]]) ** 2).toFixed(1) : "";
    $("fields").innerHTML = [["s0", "s₀ [GeV²]", 0.2, g("s0", s00)], ["M2", "Borel M² [GeV²]", 0.25, g("M2", M2of(c)[0])], ["mu", "Scale μ [GeV]", 0.1, g("mu", f.mu[0])], ...pars(c).map((k) => [k, LAB[k], STEP[k], g(k, DEF[k])])].map(([k, l, d, v]) => `<div><label for="sr-f-${k}">${l}</label><input id="sr-f-${k}" type="number" step="${d}" inputmode="decimal" value="${esc(v)}"></div>`).join("");
    for (const i of $("fields").querySelectorAll("input")) i.addEventListener("input", update);
    update();
  }
  function read() { const c = ch(), p = { order: +$("order").value }; for (const k of pars(c)) p[k] = val(k); return { c, p, M2: val("M2"), mu: val("mu"), s0: val("s0"), fit: $("s0mode").value === "fit", MH: st().mass }; }
  const mev = (x) => (1000 * x).toFixed(Math.abs(x) < 0.0995 ? 1 : 0);

  function update() {
    const my = ++token; last = null; $("f-s0").disabled = $("s0mode").value === "fit"; $("window").textContent = ""; $("budget").innerHTML = ""; $("cmp").innerHTML = "";
    const r = read(), key = derKey(r.c); renderSteps((live[key] || D.der[key].steps), key + (live[key] ? "*" : "")); $("pdf").href = U.url(`examples/derivation_${key.replace("hl", "")}.pdf`);
    try {
      for (const [k, v] of Object.entries({ ...r.p, M2: r.M2, mu: r.mu })) if (!Number.isFinite(v)) throw new Error("one of the inputs is empty");
      if (!(r.M2 > 0) || !(r.mu >= 1 && r.mu <= 20)) throw new Error("M² must be positive and μ between 1 and 20 GeV");
      const C = new Channel(r.c, r.p), S = C.setup(r.mu); let s0 = r.s0;
      if (r.fit) { s0 = C.fitS0(r.MH, r.M2, r.mu, S); if (s0 === null) throw new Error(`no threshold s₀ reproduces the measured mass ${r.MH.toFixed(3)} GeV at this M² and μ. ${"SA".includes(r.c[2]) ? "For several 0⁺ and 1⁺ states this is physical: the measured mass is lower than a plain quark–antiquark current gives." : "Try another M² or μ."}`); $("f-s0").value = s0.toFixed(2); }
      if (!(s0 > (S.M + S.m) ** 2)) throw new Error("s₀ must lie above the quark threshold");
      const a = C.point(s0, r.M2, r.mu, r.MH, S); if (!a) throw new Error("the sum rule is negative at this point, so no hadron can be extracted");
      const pole = C.pole(s0, r.M2, r.mu, S); last = { r, C, S, s0, a, pole };
      const pc = (x) => U.minus((100 * x).toFixed(1)).replace("−0.0", "0.0") + "%", sh = a.share, rows = [["Decay constant f<sub>H</sub>", `<span id="sr-fval">${mev(a.f)} MeV</span>`], [`Mass M<sub>H</sub>${r.fit ? " (fixed to PDG)" : " from the sum rule"}`, `${a.M.toFixed(3)} GeV`], [`Threshold s₀${r.fit ? " (fitted)" : ""}`, `${s0.toFixed(2)} GeV²`], ["Pole contribution", pc(pole)], ["Perturbative, leading order", pc(sh.pert)], ...(r.p.order ? [["Perturbative, O(α<sub>s</sub>)", pc(sh.nlo)]] : []), ...(sh.qq != null ? [["⟨q̄q⟩", pc(sh.qq)]] : []), ["⟨G²⟩", pc(sh.GG)], ...(sh.mix != null ? [["⟨q̄Gq⟩", pc(sh.mix)], ["Four-quark", pc(sh.d6)]] : [])];
      $("results").innerHTML = `<table><tbody>${rows.map(([k, v]) => `<tr><th scope="row">${k}</th><td class="num">${v}</td></tr>`).join("")}</tbody></table><p class="hint">At μ = ${r.mu} GeV: α<sub>s</sub> = ${S.as.toFixed(4)}, m<sub>${r.c[0]}</sub> = ${S.M.toFixed(3)} GeV${S.m > 0 && r.c[1] !== r.c[0] ? `, m<sub>${r.c[1]}</sub> = ${S.m.toFixed(3)} GeV` : ""}.${pole < 0.4 ? " <strong>Pole contribution below 40%: treat this result with caution.</strong>" : ""}</p>`;
      curves(); compare(null);
      setTimeout(() => budget(my), 250);
    } catch (e) { $("results").innerHTML = `<p class="hint">${/^(one|M²)/.test(e.message) ? "Check the inputs: " : ""}${esc(e.message[0].toUpperCase() + e.message.slice(1))}${/[.]$/.test(e.message) ? "" : "."}</p>`; plot(null); compare(null); }
    if (!$("snippet").hidden) $("snippet").firstElementChild.textContent = snippet();
  }

  function curves() {
    const { r, C, S, s0 } = last, f = FAM[r.c.slice(0, 2)], mass = $("ykind").value === "M", lo = Math.min(f.lo, 0.8 * r.M2), hi = Math.max(f.hi, 1.3 * r.M2), xs = Array.from({ length: 41 }, (_, i) => lo + (hi - lo) * i / 40), d = +(0.1 * Math.sqrt(s0) * 2).toFixed(1);
    const mk = (x0, main) => { const R = xs.map((x) => (x0 > (S.M + S.m) ** 2 ? C.point(x0, x, r.mu, r.MH, S) : null)); return { name: `s₀ = ${x0.toFixed(1)}`, end: `s₀ = ${x0.toFixed(1)}`, main, dash: main ? "" : "6 4", R, x: xs, y: R.map((q) => (q ? (mass ? q.M : 1000 * q.f) : NaN)) }; };
    const cs = [mk(s0 + d, false), mk(s0, true), mk(s0 - d, false)], ok = xs.filter((x, i) => { const q = cs[1].R[i]; return q && C.pole(s0, x, r.mu, S) >= 0.5 && Math.abs(q.share.mix || 0) + Math.abs(q.share.GG) <= 0.1; }), med = cs[1].y.filter(Number.isFinite).sort((a, b) => a - b);
    const all = xs.map((x, i) => [x, ...cs.map((c) => c.y[i])]);
    plot({ x0: lo, x1: hi, xl: "Borel parameter M² [GeV²]", yl: mass ? "M_H [GeV]" : "f_H [MeV]", curves: cs, band: ok.length ? [ok[0], ok[ok.length - 1]] : null, mark: r.M2, ymax: 1.8 * med[med.length >> 1], fmtx: (x) => `M² = ${x.toFixed(2)} GeV²`, fmty: (y) => (mass ? `${y.toFixed(3)} GeV` : `${y.toFixed(1)} MeV`) });
    $("window").textContent = ok.length ? `Fixed s₀. Shaded: pole contribution at least 50% and ⟨G²⟩ plus ⟨q̄Gq⟩ at most 10%, here M² = ${ok[0].toFixed(1)} to ${ok[ok.length - 1].toFixed(1)} GeV².` : "Fixed s₀. No M² in this range has both a pole contribution of at least 50% and ⟨G²⟩ plus ⟨q̄Gq⟩ of at most 10%.";
    $("scan").innerHTML = `<table><thead><tr><th>M² [GeV²]</th>${cs.map((c) => `<th>${c.name}</th>`).join("")}</tr></thead><tbody>${all.filter((_, i) => i % 4 === 0).map((q) => `<tr>${q.map((v, i) => `<td class="num">${Number.isFinite(v) ? v.toFixed(i ? (mass ? 3 : 1) : 2) : "—"}</td>`).join("")}</tr>`).join("")}</tbody></table>`;
  }

  function budget(my) {
    if (my !== token || !last) return; const { r, C, a } = last, f = FAM[r.c.slice(0, 2)], W = M2of(r.c); if (!r.fit) { $("budget").innerHTML = '<p class="hint">The error is estimated only when s₀ is fixed by the measured mass.</p>'; compare(null); return; }
    const jobs = [["Scale μ", [{ mu: f.mu[1] }, { mu: f.mu[2] }], `${f.mu[1]} to ${f.mu[2]} GeV`], ["Borel parameter M²", [{ M2: r.M2 * W[1] / W[0] }, { M2: r.M2 * W[2] / W[0] }], `${(r.M2 * W[1] / W[0]).toFixed(1)} to ${(r.M2 * W[2] / W[0]).toFixed(1)} GeV²`], ...C.budgetKeys().map((k) => [LAB[k].replace(/ \[.*\]/, ""), [{ p: { [k]: r.p[k] + ERR[k][0] } }, { p: { [k]: r.p[k] - ERR[k][1] } }], `+${ERR[k][0]} / −${ERR[k][1]}`])];
    let i = 0, up2 = 0, dn2 = 0, miss = 0; const rows = [];
    (function next() {
      if (my !== token) return;
      if (i < jobs.length) { const [n, v, t] = jobs[i++], d = v.map((o) => C.vary(a.f, r.MH, r.M2, r.mu, o)); if (d.some((x) => x === null)) miss++; const g = d.filter((x) => x !== null); up2 += Math.max(0, ...g) ** 2; dn2 += Math.min(0, ...g) ** 2; rows.push([n, t, d]); setTimeout(next, 0); return; }
      const up = Math.sqrt(up2), dn = Math.sqrt(dn2), e = document.getElementById("sr-fval"); if (e) e.innerHTML = `${mev(a.f)} <span class="pm"><sup>+${mev(up)}</sup><sub>−${mev(dn)}</sub></span> MeV`;
      $("budget").innerHTML = `<table><thead><tr><th>Input</th><th>Range</th><th>Shift of f<sub>H</sub> [MeV]</th></tr></thead><tbody>${rows.map(([n, t, d]) => `<tr><td>${n}</td><td class="num">${t}</td><td class="num">${d.map((x) => (x === null ? "no solution" : (x >= 0 ? "+" : "−") + Math.abs(1000 * x).toFixed(1))).join(" / ")}</td></tr>`).join("")}</tbody></table><p class="hint">s₀ is refitted to the PDG mass for each variation; the shifts are added in quadrature. ${miss ? "Variations without a solution are left out, so the total is a lower estimate. " : ""}The duality approximation and missing O(α<sub>s</sub>²) terms are not included.</p>`;
      last.up = up; last.dn = dn; compare({ up, dn });
    })();
  }

  function compare(err) {
    const id = $("state").value, L = D.lattice, lat = L.decay[id] || [], sr = L.sumrules[id] || [], R = L.refs, rows = [];
    if (last) rows.push({ head: "This page" }, { name: `Sum rule, ${last.r.p.order ? "O(αₛ)" : "leading order"}`, v: 1000 * last.a.f, up: err ? 1000 * err.up : 0, dn: err ? 1000 * err.dn : 0, kind: "me" });
    if (sr.length) rows.push({ head: "Other sum rules" }, ...sr.map(([n, v, u, d, k, ref]) => ({ name: n, v, up: u || 0, dn: d || 0, none: u == null, kind: "sr", url: R[ref].u })));
    const avg = lat.filter((x) => x[4] === "avg"), ind = lat.filter((x) => x[4] !== "avg"), m = ([n, v, u, d, k, ref]) => ({ name: n + (k === "P" ? " (preprint)" : k === "C" ? " (proceedings)" : ""), v, up: u, dn: d, kind: k === "avg" ? "avg" : "lat", url: R[ref].u });
    if (avg.length) rows.push({ head: "FLAG averages, by sea-quark flavours" }, ...avg.map(m)); if (ind.length) rows.push({ head: "Individual lattice results" }, ...ind.map(m));
    U.forest($("cmp"), rows, (r) => { const me = r.kind === "me", f = (x) => (me ? (x < 9.95 ? x.toFixed(1) : x.toFixed(0)) : String(x)); const dec = (String(r.up).split(".")[1] || "").length; return `${me ? r.v.toFixed(0) : r.none ? r.v : r.v.toFixed(dec)}${r.none || !(r.up || r.dn) ? "" : r.up === r.dn ? ` ± ${f(r.up)}` : ` <span class="pm"><sup>+${f(r.up)}</sup><sub>−${f(r.dn)}</sub></span>`}`; });
    $("cmpnote").innerHTML = lat.length ? `Values in MeV. ${avg.length ? "The vertical band is the FLAG 2+1+1 average. Individual results are a selection from the FLAG tables." : "No FLAG average exists for this quantity."}` : "No lattice result is stored for this decay constant yet.";
  }

  /* ---------- exports ---------- */
  function snippet() {
    const r = read(), n = (x) => (Number.isFinite(x) ? x : "None"), k = pars(r.c).map((q) => `${q}=${n(r.p[q])}`).join(", ");
    return `# Needs the sumrulelab/ folder from https://github.com/praveenspatil17/praveenspatil17.github.io\n# and: pip install sympy mpmath\nfrom sumrulelab import Channel, TwoPoint\n\nC = Channel("${r.c[0]}", "${r.c[1]}", "${r.c[2]}", order=${r.p.order}, ${k})   # GeV units\n` + (r.fit ? `print(C.result(MH=${r.MH}, M2=${n(r.M2)}, mu=${n(r.mu)}))        # s0 fitted to the PDG mass\n` : `print(C.point(s0=${n(r.s0)}, M2=${n(r.M2)}, mu=${n(r.mu)}${r.MH ? `, MH=${r.MH}` : ""}))\n`) + ("cb".includes(r.c[1]) ? "" : `\nT = TwoPoint("${r.c[2]}")               # the derivation behind it\nT.show()                        # every step, as LaTeX\n`);
  }
  function mma() {
    if (!last) return null; const { r, S, s0 } = last, c = r.c, p = r.p, q = (x) => (+x).toPrecision(8), MH = r.MH ? `, "MH" -> ${r.MH}` : "";
    const head = `(* ${st().label}. Download SumRuleLab.wl from this page first. *)\nGet["SumRuleLab.wl"];\nDeriveOPE["${c[2]}"]          (* trace, spectral density and condensate terms *)\n`;
    if (c[1] === c[0] && "PV".includes(c[2])) return `${head}QuarkoniumSumRule["${c[2]}", <|"M" -> ${q(S.M)}, "s0" -> ${q(s0)}, "B" -> ${r.M2}, "mu" -> ${r.mu}, "as" -> ${q(S.as * p.order)}, "GG" -> ${p.GG}${MH}|>]\n`;
    if (c[1] === "u") return `${head}HeavyLightSumRule["${c[2]}", <|"M" -> ${q(S.M)}, "s0" -> ${q(s0)}, "B" -> ${r.M2}, "mu" -> ${r.mu}, "as" -> ${q(S.as * p.order)}, "qq" -> ${q(S.qq)}, "GG" -> ${p.GG}, "m02" -> ${p.m02}, "rvac" -> ${p.rvac}${MH}|>]\n`;
    return `${head.replace("condensate terms", "condensate terms (for heavy quarks use only rho; <qbar q> terms do not apply)")}rhoPert["${c[2]}", ${q(1.3 * (S.M + S.m) ** 2)}, ${q(S.M)}, ${q(S.m)}]   (* LO spectral density with both masses *)\nGluonIntegrand["${c[2]}"]     (* <G^2> integrand with both masses *)\n(* The O(alpha_s) table for two different quark masses is only in the Python package. *)\n`;
  }
  function permalink() { const r = read(), p = new URLSearchParams({ state: $("state").value, order: r.p.order, mode: $("s0mode").value, y: $("ykind").value, M2: r.M2, mu: r.mu }); if (!r.fit) p.set("s0", r.s0); for (const k of pars(r.c)) if (r.p[k] !== DEF[k]) p.set(k, r.p[k]); return `${location.href.split(/[?#]/)[0]}?${p}`; }
  async function runPython() {
    if (!last) return; const b = $("py"), note = (m, ok) => { $("engine").textContent = m; $("dot").classList.toggle("ready", !!ok); }; b.disabled = true;
    try {
      const p = await U.python(note), { r, s0, a } = last, key = derKey(r.c); note("Deriving in Python…"); await new Promise((q) => setTimeout(q, 30));
      p.globals.set("sr_arg", JSON.stringify({ c: r.c, key, p: r.p, s0, M2: r.M2, mu: r.mu, MH: r.MH || null }));
      const o = JSON.parse(p.runPython(`
import json, time, sympy
from sumrulelab import TwoPoint, Channel
from sumrulelab.steps import to_html
from sumrulelab.twopoint import heavy_heavy_steps
a = json.loads(sr_arg); t0 = time.time(); J = a['c'][2]
S = TwoPoint(J).steps() if a['key'][:2] == 'hl' else heavy_heavy_steps(J, a['key'][:2] == 'hq')
t1 = time.time(); q = Channel(*a['c'], **a['p']).point(a['s0'], a['M2'], a['mu'], a['MH'])
json.dumps({'f': q['f'], 'M': q['M'], 't': t1-t0, 'v': sympy.__version__, 'steps': [{'key': s.key, 'title': to_html(s.title)[3:-4], 'status': s.status, 'html': to_html(s.latex)} for s in S]})`));
      if (Math.abs(o.f / a.f - 1) > 1e-6 || Math.abs(o.M / a.M - 1) > 1e-6) throw new Error("Python and the page disagree: please report this");
      live[key] = o.steps; renderSteps(o.steps, key + "*", true); note(`Re-derived in Python (SymPy ${o.v}) in your browser in ${o.t.toFixed(1)} s. The decay constant and mass agree with the values above.`, true);
    } catch (e) { console.warn("[sumrules]", e); note(`The live run failed: ${U.why(e)}. The stored derivation is still shown.`); }
    b.disabled = false;
  }

  /* ---------- wiring ---------- */
  $("state").addEventListener("change", () => build()); $("order").addEventListener("change", update); $("s0mode").addEventListener("change", () => { const x = last && last.s0; if ($("s0mode").value === "hand" && x) $("f-s0").value = x.toFixed(2); update(); });
  $("ykind").addEventListener("change", () => last && curves()); $("reset").addEventListener("click", () => { $("order").value = "1"; build(); }); $("py").addEventListener("click", runPython);
  $("texcopy").addEventListener("click", () => bar.copy(D.der[derKey(ch())].tex, "LaTeX copied: a complete document.")); $("tex").addEventListener("click", () => bar.download(`derivation_${derKey(ch()).replace("hl", "")}.tex`, D.der[derKey(ch())].tex));
  $("mma").addEventListener("click", () => { const m = mma(); if (m) bar.copy(m, "Mathematica input copied. It needs SumRuleLab.wl."); else say("There is no valid result to export."); });
  $("snipbtn").addEventListener("click", () => { const s = $("snippet"); s.hidden = !s.hidden; $("snipbtn").setAttribute("aria-expanded", String(!s.hidden)); $("snipbtn").textContent = s.hidden ? "Show Python snippet" : "Hide Python snippet"; if (!s.hidden) s.firstElementChild.textContent = snippet(); });
  $("link").addEventListener("click", () => bar.copy(permalink(), "Permalink copied."));
  const q = new URLSearchParams(location.search), v = Object.fromEntries(q); $("state").value = STATE[v.state] ? v.state : "B"; if (["0", "1"].includes(v.order)) $("order").value = v.order; if (["f", "M"].includes(v.y)) $("ykind").value = v.y;
  build(STATE[v.state] ? v : null);
})();
