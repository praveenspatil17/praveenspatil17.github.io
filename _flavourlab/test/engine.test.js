// Run: node test/engine.test.js
const FL = require("../src/engine.js");
const data = require("../data.json");
FL.init(data);
FL.setSeed(12345);
let fails = 0;
const ok = (c, msg) => { if (!c) { fails++; console.log("FAIL", msg); } else console.log("ok  ", msg); };
const near = (a, b, tol) => Math.abs(a - b) <= tol;

// --- phase space: momentum/energy conservation and on-shell daughters
for (const [M, ms] of [[5.36693, [0.10566, 0.10566]], [5.2794, [3.0969, 0.49368]], [5.2797, [0.8956, 0.10566, 0.10566]], [1.869, [0.4937, 0.1396, 0.1396]]]) {
  const P4 = FL.produce("B+", "b"); const s = Math.sqrt(P4.px ** 2 + P4.py ** 2 + P4.pz ** 2);
  const P = FL.v4(Math.sqrt(s * s + M * M), P4.px, P4.py, P4.pz);
  const d = FL.phaseSpace(P, ms);
  const sum = d.reduce((a, b) => FL.add4(a, b), FL.v4(0, 0, 0, 0));
  ok(near(sum.E, P.E, 1e-9 * P.E + 1e-9) && near(sum.px, P.px, 1e-9 * P.E + 1e-9) && near(sum.pz, P.pz, 1e-9 * P.E + 1e-9), `phase space conserves 4-momentum (M=${M}, n=${ms.length})`);
  ok(d.every((p, i) => near(FL.mass4(p), ms[i], 1e-6)), `daughters on shell (n=${ms.length})`);
}
// two-body momentum in rest frame equals the analytic value
{
  const M = 5.36693, m = 0.1056583755;
  const d = FL.phaseSpace(FL.v4(M, 0, 0, 0), [m, m]);
  const pstar = Math.sqrt(M * M / 4 - m * m);
  ok(near(FL.pmag(d[0]), pstar, 1e-9), `two-body p* = ${pstar.toFixed(5)} GeV`);
}
// three-body: Dalitz-plot uniformity (phase space): mean of m12^2 equals analytic mean of the uniform Dalitz density
{
  const M = 1.86966, ms = [0.49368, 0.13957, 0.13957];
  let s1 = 0, n = 20000;
  for (let i = 0; i < n; i++) { const d = FL.phaseSpace(FL.v4(M, 0, 0, 0), ms); s1 += FL.mass4(FL.add4(d[0], d[1])) ** 2; }
  // numerical integration of the Dalitz area for comparison
  let num = 0, den = 0; const N = 600;
  const lo = (ms[0] + ms[1]) ** 2, hi = (M - ms[2]) ** 2;
  for (let i = 0; i < N; i++) {
    const m12 = lo + (hi - lo) * (i + 0.5) / N, m = Math.sqrt(m12);
    const E2 = (m12 - ms[0] ** 2 + ms[1] ** 2) / (2 * m), E3 = (M * M - m12 - ms[2] ** 2) / (2 * m);
    const p2 = Math.sqrt(Math.max(E2 * E2 - ms[1] ** 2, 0)), p3 = Math.sqrt(Math.max(E3 * E3 - ms[2] ** 2, 0));
    const w = 4 * p2 * p3; num += w * m12; den += w;
  }
  ok(near(s1 / n, num / den, 0.004), `3-body phase space Dalitz mean m12² = ${(s1 / n).toFixed(4)} vs ${(num / den).toFixed(4)}`);
}

// --- rule engine
const V = (p, d) => FL.check(p, d);
const cases = [
  ["Bs0", ["mu+", "mu-"], "suppressed", "FCNC"],
  ["B+", ["Jpsi", "K+"], "allowed", null],
  ["B0", ["K+", "pi-"], "suppressed", "CKM-suppressed"],
  ["B+", ["K+", "mu+", "mu-"], "suppressed", "FCNC"],
  ["B+", ["K+", "e+", "mu-"], "forbidden-sm", null],
  ["Jpsi", ["mu+", "mu-"], "allowed", null],
  ["Jpsi", ["gamma", "gamma"], "forbidden", null],
  ["pi0", ["gamma", "gamma"], "allowed", null],
  ["pi0", ["gamma", "gamma", "gamma"], "forbidden", null],
  ["B+", ["b", "u"], "forbidden", null],
  ["D0", ["K-", "pi+"], "allowed", null],
  ["D0", ["K+", "K-"], "suppressed", "Cabibbo-suppressed"],
  ["B+", ["mu+", "mu-"], "forbidden", null],
  ["Bs0", ["Jpsi", "phi"], "allowed", null],
  ["Lambdab0", ["Jpsi", "p", "K-"], "allowed", null],
  ["B0", ["Jpsi", "K0S"], "allowed", null],
  ["B0", ["mu+", "mu-"], "suppressed", "FCNC"],
  ["Jpsi", ["p", "pbar"], "suppressed", "OZI-suppressed"],
  ["B+", ["Jpsi", "pi+"], "suppressed", "Cabibbo-suppressed"],
  ["K0S", ["pi+", "pi-"], "allowed", null],
  ["Lambdab0", ["Lambdac+", "pi-"], "allowed", null],
  ["tau-", ["mu-", "nu_mubar", "nu_tau"], "allowed", null],
  ["B+", ["pi+", "pi+"], "forbidden", null],
  ["p", ["e+", "pi0"], "forbidden", null],
  ["B0", ["D-", "pi+"], "allowed", null],
  ["rho0", ["pi0", "pi0"], "forbidden", null],
];
for (const [p, d, want, tag] of cases) {
  const r = V(p, d);
  const good = r.verdict === want && (!tag || r.tags.includes(tag));
  ok(good, `${p} → ${d.join(" ")}: ${r.verdict}${r.tags.length ? " [" + r.tags.join(", ") + "]" : ""} | ${String(r.process).replace(/<[^>]+>/g, "")}`);
  if (!good) console.log("      checks:", r.checks.filter((c) => !c.ok).map((c) => c.name).join(", "), "| want", want, tag || "");
}
const bsmm = V("Bs0", ["mu+", "mu-"]);
ok(bsmm.pdg && near(bsmm.pdg.value, 3.34e-9, 0.1e-9), `PDG lookup B_s→μμ = ${bsmm.pdg && bsmm.pdg.value}`);
ok(V("Bs0bar", ["mu-", "mu+"]).pdg?.conjugate === true, "charge-conjugate PDG lookup");
ok(bsmm.ckm === 2, "B_s→μμ CKM ~ λ²");
ok(V("B0", ["K+", "pi-"]).ckm === 4, "B0→K+π− tree ~ λ⁴ (V_ub V_us)");

// --- simulation: mass resolution emerges from momentum smearing
function res(det, parent, decay, n = 6000, opts) {
  const m = []; let reco = 0;
  for (let i = 0; i < n; i++) { const ev = FL.simulate({ parent, decay }, det, opts); if (ev.reco && ev.mass) { m.push(ev.mass); reco++; } }
  const mu = m.reduce((a, b) => a + b, 0) / m.length;
  const sd = Math.sqrt(m.reduce((a, b) => a + (b - mu) ** 2, 0) / m.length);
  return { mu, sd, eff: reco / n };
}
for (const det of ["LHCb", "CMS"]) {
  const r = res(det, "Bs0", ["mu+", "mu-"], det === "CMS" ? 30000 : 6000);
  console.log(`     ${det} Bs→μμ: mean ${r.mu.toFixed(4)} GeV, σ ${(1000 * r.sd).toFixed(1)} MeV, reco eff ${(100 * r.eff).toFixed(2)} %`);
  ok(near(r.mu, 5.36693, 3 * r.sd / Math.sqrt(r.eff * 6000) + 0.002), `${det} Bs→μμ peak at the PDG mass (within stat.)`);
  const j = res(det, "Jpsi", ["mu+", "mu-"]);
  console.log(`     ${det} J/ψ→μμ: mean ${j.mu.toFixed(4)} GeV, σ ${(1000 * j.sd).toFixed(1)} MeV, reco eff ${(100 * j.eff).toFixed(2)} %`);
  const k = res(det, "B+", ["Jpsi", "K+"], 6000, { hyp: { K: "K" } });
  console.log(`     ${det} B+→J/ψK+: mean ${k.mu.toFixed(4)} GeV, σ ${(1000 * k.sd).toFixed(1)} MeV, reco eff ${(100 * k.eff).toFixed(2)} %`);
}
ok(res("LHCb", "Bs0", ["mu+", "mu-"]).sd < res("CMS", "Bs0", ["mu+", "mu-"]).sd, "LHCb dimuon mass resolution better than CMS (toy, as in reality)");
// wrong mass hypothesis shifts the B+ peak down at CMS
{
  const k = res("CMS", "B+", ["Jpsi", "K+"], 4000, { hyp: { K: "pi" } });
  ok(k.mu < 5.25, `CMS with π mass for the kaon: peak shifts to ${k.mu.toFixed(3)} GeV`);
}
// acceptance fraction of b hadrons in 2<eta<5
{
  let n = 0, N = 50000;
  for (let i = 0; i < N; i++) { const e = FL.eta(FL.produce("B+", "b")); if (e > 2 && e < 5) n++; }
  ok(near(n / N, 3 / 10.4, 0.01), `toy production: ${(100 * n / N).toFixed(1)}% of b hadrons in 2<η<5 (target 144/500 ≈ 29%)`);
}
// lifetime: true decay time is exponential with the PDG lifetime
{
  let s = 0, n = 20000;
  for (let i = 0; i < n; i++) s += FL.simulate({ parent: "B+", decay: ["Jpsi", "K+"] }, "LHCb").tTrue;
  ok(near(s / n, 1.637, 0.04), `mean true decay time ${(s / n).toFixed(3)} ps vs τ(B+) = 1.637 ps`);
}
// fragmentation fractions
{
  const c = { u: 0, d: 0, s: 0, L: 0 }, N = 200000;
  for (let i = 0; i < N; i++) c[FL.hadronizeB(i % 2 === 0).key]++;
  ok(near(c.s / (c.u + c.d), 0.122, 0.004) && near(c.L / (c.u + c.d), 0.259, 0.006), `fragmentation fs/(fu+fd) = ${(c.s / (c.u + c.d)).toFixed(3)}, fΛ/(fu+fd) = ${(c.L / (c.u + c.d)).toFixed(3)}`);
}
// --- the PDG decay table (v0.2): every measured mode passes the rule engine; charge balances everywhere
{
  ok(data.decays.length > 1500, `PDG table: ${data.decays.length} modes imported`);
  let qBad = 0, judgedForbidden = [];
  for (const d of data.decays) {
    const q = d.daughters.reduce((a, x) => a + FL.P[x].charge, 0);
    if (Math.abs(q - FL.P[d.parent].charge) > 1e-9) qBad++;
    const r = FL.check(d.parent, d.daughters);
    if (!d.limit && (r.verdict === "forbidden" || r.verdict === "forbidden-sm")) judgedForbidden.push(`${d.parent} → ${d.daughters.join(" ")}`);
  }
  ok(qBad === 0, "every imported mode conserves charge");
  ok(judgedForbidden.length === 0, `no measured mode judged forbidden${judgedForbidden.length ? ": " + judgedForbidden.slice(0, 3).join("; ") : ""}`);
  const jk = FL.findDecay("B0", ["Jpsi", "K0S"]);
  ok(jk && /½/.test(jk.note || ""), "B0 → J/ψ K0 shown as K0S with the factor ½ flagged");
  ok(FL.check("Bs0", ["p", "pbar", "K+", "pi-"]).tags.includes("through mixing"), "Bs0 → p p̄ K+ π− reached through B_s mixing");
  ok(FL.check("mu-", ["e-", "gamma"]).verdict === "forbidden-sm", "μ → eγ is forbidden in the SM (a search)");
  ok(FL.check("Jpsi", ["rho+", "rho-", "pi0"]).verdict !== "forbidden", "charged ρ± are not C eigenstates (no false C-parity veto)");
  // τ and hyperon chains decay automatically
  const tau = FL.simulate({ parent: "B0", decay: ["D-", "tau+", "nu_tau"] }, "LHCb");
  ok(tau.parts.some((x) => x.id === "tau+" && x.children.length), "τ decays automatically in a chain");
  let lam = 0; for (let i = 0; i < 200; i++) { const e = FL.simulate({ parent: "Xi-", decay: ["Lambda", "pi-"], prod: "prompt" }, "LHCb"); if (e.parts.some((x) => x.id === "Lambda" && x.children.length)) lam++; }
  ok(lam > 20, `Ξ⁻ → Λ π⁻ → (p π⁻) π⁻ chains (${lam}/200 Λ decayed inside 3 m)`);
}
console.log(fails ? `\n${fails} FAILED` : "\nall passed");
process.exit(fails ? 1 : 0);
