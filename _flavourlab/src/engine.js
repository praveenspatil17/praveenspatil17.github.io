/* Flavour Lab — physics engine.
 * Real: PDG particle data, quantum-number bookkeeping, exact relativistic phase space and boosts,
 *       measured b-hadron production fractions and cross-section.
 * Toy:  production spectra shapes, detector response, trigger, backgrounds (all labelled in the UI).
 * Units: GeV, mm, ps.  c = 0.299792458 mm/ps.
 */
const FL = (() => {
  "use strict";
  const C_MM_PS = 0.299792458;
  let DATA = null;
  const P = {};          // id -> particle record (particles and antiparticles)
  const DECAYS = [];     // normalized decay records

  /* ---------------- random numbers ---------------- */
  let seed = 0x9e3779b9 ^ (Date.now() & 0xffffffff);
  function rnd() { // mulberry32
    seed |= 0; seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  }
  function setSeed(s) { seed = s >>> 0; }
  function gauss() { let u = 0; while (u === 0) u = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rnd()); }
  function expo() { let u = 0; while (u === 0) u = rnd(); return -Math.log(u); }
  function poisson(mu) {
    if (mu <= 0) return 0;
    if (mu > 50) return Math.max(0, Math.round(mu + Math.sqrt(mu) * gauss()));
    const L = Math.exp(-mu); let k = 0, p = 1;
    do { k++; p *= rnd(); } while (p > L);
    return k - 1;
  }

  /* ---------------- particle table ---------------- */
  const QUARK_CHARGE = { u: 2 / 3, c: 2 / 3, t: 2 / 3, d: -1 / 3, s: -1 / 3, b: -1 / 3 };
  const HIDDEN = { Jpsi: "c", psi2S: "c", etac: "c", chic1: "c", Upsilon1S: "b", Upsilon2S: "b", Upsilon3S: "b", phi: "s", pi0: "u", eta: "u", etap: "u", rho0: "u", omega: "u" };
  const ANTI_NAME = {
    "e-": "e+", "mu-": "mu+", "tau-": "tau+", nu_e: "nu_ebar", nu_mu: "nu_mubar", nu_tau: "nu_taubar",
    "pi+": "pi-", "K+": "K-", "D+": "D-", "Ds+": "Ds-", "B+": "B-", "Bc+": "Bc-", "Lambdac+": "Lambdacbar-",
    D0: "D0bar", B0: "B0bar", Bs0: "Bs0bar", Lambdab0: "Lambdab0bar", "K*0": "K*0bar",
    p: "pbar", n: "nbar", Lambda: "Lambdabar",
  };
  const bar = (s) => `<span class="ovl">${s}</span>`;
  const ANTI_HTML = {
    "e+": "e<sup>+</sup>", "mu+": "μ<sup>+</sup>", "tau+": "τ<sup>+</sup>",
    nu_ebar: bar("ν") + "<sub>e</sub>", nu_mubar: bar("ν") + "<sub>μ</sub>", nu_taubar: bar("ν") + "<sub>τ</sub>",
    "pi-": "π<sup>−</sup>", "K-": "K<sup>−</sup>", "D-": "D<sup>−</sup>", "Ds-": "D<sub>s</sub><sup>−</sup>",
    "B-": "B<sup>−</sup>", "Bc-": "B<sub>c</sub><sup>−</sup>", "Lambdacbar-": bar("Λ") + "<sub>c</sub><sup>−</sup>",
    D0bar: bar("D") + "<sup>0</sup>", B0bar: bar("B") + "<sup>0</sup>", Bs0bar: bar("B") + "<sub>s</sub><sup>0</sup>",
    Lambdab0bar: bar("Λ") + "<sub>b</sub><sup>0</sup>", "K*0bar": bar("K") + "<sup>*0</sup>",
    pbar: bar("p"), nbar: bar("n"), Lambdabar: bar("Λ"),
  };
  // Quarks and gluon: cards for the confinement lesson. Masses are indicative only (not used in kinematics).
  const PARTONS = {
    u: ["u", 2 / 3], d: ["d", -1 / 3], s: ["s", -1 / 3], c: ["c", 2 / 3], b: ["b", -1 / 3], t: ["t", 2 / 3],
  };

  function negQuarks(q) { const o = {}; for (const k in q) o[k] = k === "mix" ? q[k] : -q[k]; return o; }

  function init(data) {
    DATA = data;
    for (const id in data.particles) {
      const r = data.particles[id];
      const ct = r.ctau_mm === "inf" ? Infinity : (r.ctau_mm == null ? 0 : r.ctau_mm);
      const L = r.L || [0, 0, 0];
      const base = {
        id, html: r.html, mass: r.mass || 0, ctau: ct, width: r.width, charge: r.charge,
        J: r.J, Pp: r.P, C: r.C, quarks: { ...r.quarks }, B: r.B, L: [...L], kind: r.kind, track: r.track,
        hidden: HIDDEN[id] || null, colour: 1, pdgid: r.pdgid, mcid: r.mcid, anti: id,
      };
      P[id] = base;
      const aid = r.anti || ANTI_NAME[id];
      if (aid) {
        base.anti = aid;
        P[aid] = {
          ...base, id: aid, html: r.antiHtml || ANTI_HTML[aid], charge: -r.charge, quarks: negQuarks(r.quarks),
          B: -r.B, L: L.map((x) => -x), anti: id, mcid: -r.mcid,
        };
      }
    }
    for (const q in PARTONS) {
      const [sym, ch] = PARTONS[q];
      P[q] = { id: q, html: sym, mass: 0, ctau: Infinity, charge: ch, quarks: { [q]: 1 }, B: 1 / 3, L: [0, 0, 0], kind: "quark", track: "q", colour: 3, anti: q + "bar", J: "1/2" };
      P[q + "bar"] = { ...P[q], id: q + "bar", html: bar(sym), charge: -ch, quarks: { [q]: -1 }, B: -1 / 3, anti: q };
    }
    P.g = { id: "g", html: "g", mass: 0, ctau: Infinity, charge: 0, quarks: {}, B: 0, L: [0, 0, 0], kind: "gluon", track: "q", colour: 8, anti: "g", J: "1" };
    DECAYS.length = 0;
    for (const d of data.decays) DECAYS.push({ ...d });
    return P;
  }

  const sortKey = (ids) => [...ids].sort().join(" ");
  function conj(ids) { return ids.map((x) => (P[x] ? P[x].anti : x)); }
  function findDecay(parent, daughters) {
    const k = sortKey(daughters), kc = sortKey(conj(daughters)), pc = P[parent] ? P[parent].anti : parent;
    for (const d of DECAYS) {
      if (d.parent === parent && sortKey(d.daughters) === k) return { ...d, conjugate: false };
      if (d.parent === pc && sortKey(d.daughters) === kc) return { ...d, conjugate: true };
    }
    return null;
  }
  function nDecays() { return DECAYS.length; }
  function decaysOf(parent) {
    const pc = P[parent] ? P[parent].anti : parent;
    const out = [];
    for (const d of DECAYS) {
      if (d.parent === parent) out.push({ ...d });
      else if (d.parent === pc && pc !== parent) out.push({ ...d, daughters: conj(d.daughters), conjugate: true });
    }
    return out;
  }
  // Decay mode used to continue a chain automatically (largest listed fraction, visible final states first).
  const AUTO_PREF = { Jpsi: ["mu+", "mu-"], psi2S: ["mu+", "mu-"], Upsilon1S: ["mu+", "mu-"] };
  function autoDecay(id) {
    const p = P[id]; if (!p) return null;
    if (p.kind === "quark" || p.kind === "gluon") return null;
    if (p.ctau === Infinity || p.ctau > 2000) return null; // long-lived: leaves the tracker (pi, K, mu...)
    const base = p.anti !== id && !DECAYS.some((d) => d.parent === id) ? p.anti : id;
    if (AUTO_PREF[base]) return AUTO_PREF[base].slice();
    const ds = decaysOf(id).filter((d) => !d.limit && d.value);
    if (!ds.length) return null;
    ds.sort((a, b) => b.value - a.value);
    return ds[0].daughters.slice();
  }

  /* ---------------- four-vectors ---------------- */
  const v4 = (E, px, py, pz) => ({ E, px, py, pz });
  const pmag = (p) => Math.hypot(p.px, p.py, p.pz);
  const mass4 = (p) => { const m2 = p.E * p.E - p.px * p.px - p.py * p.py - p.pz * p.pz; return m2 > 0 ? Math.sqrt(m2) : 0; };
  const add4 = (a, b) => v4(a.E + b.E, a.px + b.px, a.py + b.py, a.pz + b.pz);
  const pt = (p) => Math.hypot(p.px, p.py);
  function eta(p) { const pp = pmag(p); if (pp === Math.abs(p.pz)) return p.pz >= 0 ? 99 : -99; return 0.5 * Math.log((pp + p.pz) / (pp - p.pz)); }
  function boost(p, bx, by, bz) {
    const b2 = bx * bx + by * by + bz * bz;
    if (b2 <= 0) return { ...p };
    const g = 1 / Math.sqrt(1 - b2), bp = bx * p.px + by * p.py + bz * p.pz, g2 = (g - 1) / b2;
    return v4(g * (p.E + bp), p.px + g2 * bp * bx + g * bx * p.E, p.py + g2 * bp * by + g * by * p.E, p.pz + g2 * bp * bz + g * bz * p.E);
  }
  function isoDir() { const c = 2 * rnd() - 1, s = Math.sqrt(1 - c * c), ph = 2 * Math.PI * rnd(); return [s * Math.cos(ph), s * Math.sin(ph), c]; }
  function pdk(a, b, c) { const x = (a * a - (b + c) * (b + c)) * (a * a - (b - c) * (b - c)); return x > 0 ? Math.sqrt(x) / (2 * a) : 0; }

  /* n-body phase space (Raubold–Lynch with weight rejection), parent at rest, then boosted.
     Returns daughters' four-vectors in the frame where the parent has four-momentum P4. */
  function phaseSpace(P4, masses) {
    const n = masses.length, M = mass4(P4);
    const msum = masses.reduce((a, b) => a + b, 0);
    if (M <= msum) return null;
    if (n === 1) return [{ ...P4 }];
    const T = M - msum;
    // maximum weight estimate (as in ROOT TGenPhaseSpace)
    let emmax = T + masses[0], emmin = 0, wtmax = 1;
    for (let i = 1; i < n; i++) { emmin += masses[i - 1]; emmax += masses[i]; wtmax *= pdk(emmax, emmin, masses[i]); }
    for (let tries = 0; tries < 2000; tries++) {
      const r = [0]; for (let i = 1; i < n - 1; i++) r.push(rnd()); r.push(1); r.sort((a, b) => a - b);
      const inv = []; let s = 0;
      for (let i = 0; i < n; i++) { s += masses[i]; inv.push(r[i] * T + s); }
      let wt = 1; const pd = [];
      for (let i = 1; i < n; i++) { pd.push(pdk(inv[i], inv[i - 1], masses[i])); wt *= pd[i - 1]; }
      if (n > 2 && rnd() * wtmax > wt) continue;
      // build: particle 0 at rest in subsystem 0; add particle i in frame of subsystem i
      let parts = [v4(masses[0], 0, 0, 0)];
      for (let i = 1; i < n; i++) {
        const q = pd[i - 1], [dx, dy, dz] = isoDir();
        const Esub = Math.sqrt(q * q + inv[i - 1] * inv[i - 1]);
        const bx = -q * dx / Esub, by = -q * dy / Esub, bz = -q * dz / Esub;
        parts = parts.map((p) => boost(p, bx, by, bz));
        parts.push(v4(Math.sqrt(q * q + masses[i] * masses[i]), q * dx, q * dy, q * dz));
      }
      const bx = P4.px / P4.E, by = P4.py / P4.E, bz = P4.pz / P4.E;
      return parts.map((p) => boost(p, bx, by, bz));
    }
    return null;
  }

  /* ---------------- production (toy spectra, calibrated where stated) ----------------
     b hadrons: dσ/dpT ∝ pT / (1 + (pT/p0)^2)^3 with p0 = 6 GeV  (mean pT = p0·π/4 ≈ 4.7 GeV, toy)
     η uniform in |η| < 5.2: puts 3/10.4 ≈ 29% in 2 < η < 5, matching
     σ(pp→bb̄X, 2<η<5) = 144 μb (LHCb, PRL 118 (2017) 052002) out of ≈ 500 μb total (13 TeV).          */
  const ETA_MAX = 5.2;
  const PROD = { b: { p0: 6.0 }, c: { p0: 3.5 }, prompt: { p0: 4.0 } };
  function samplePt(p0) { let u = 0; while (u === 0) u = rnd(); return p0 * Math.sqrt(Math.pow(u, -0.5) - 1); }
  function produce(id, kind) {
    const m = P[id].mass, ptv = samplePt(PROD[kind || "b"].p0), et = (2 * rnd() - 1) * ETA_MAX, ph = 2 * Math.PI * rnd();
    const px = ptv * Math.cos(ph), py = ptv * Math.sin(ph), pz = ptv * Math.sinh(et);
    return v4(Math.sqrt(px * px + py * py + pz * pz + m * m), px, py, pz);
  }
  function prodKind(id) {
    const q = P[id] ? P[id].quarks : {};
    if (q.b) return "b";
    if (q.c) return "c";
    return "prompt";
  }
  // b-hadron fractions: LHCb, PRD 100 (2019) 031102: fs/(fu+fd) = 0.122 ± 0.006, fΛb/(fu+fd) = 0.259 ± 0.018
  // (pT 4–25 GeV, 2<η<5). Normalised assuming fu = fd and neglecting Bc, Ξb, Ωb.
  const FRAG_RATIOS = { fs: 0.122, fL: 0.259 };
  const FRAG = (() => { const ud = 1 / (1 + FRAG_RATIOS.fs + FRAG_RATIOS.fL); return { u: ud / 2, d: ud / 2, s: ud * FRAG_RATIOS.fs, L: ud * FRAG_RATIOS.fL }; })();
  function hadronizeB(isB) { // isB: b quark (true) or b̄ antiquark (false)
    const r = rnd();
    let key = r < FRAG.u ? "u" : r < FRAG.u + FRAG.d ? "d" : r < FRAG.u + FRAG.d + FRAG.s ? "s" : "L";
    // b̄ + u → B+, b̄ + d → B0, b̄ + s → Bs0, b̄ + ū d̄ → Λ̄b ; b gives the conjugates
    const anti = { u: "B+", d: "B0", s: "Bs0", L: "Lambdab0bar" }[key];
    const hadron = isB ? P[anti].anti : anti;
    const popped = { u: "u", d: "d", s: "s", L: "ud" }[key];
    return { hadron, popped, key };
  }

  /* ---------------- detectors (toy parametrisations; quoted numbers sourced in the UI) ---------------- */
  const DET = {
    LHCb: {
      name: "LHCb", geometry: "forward",
      trackAcc: (e) => e > 2 && e < 5, muonAcc: (e) => e > 2 && e < 5, calAcc: (e) => e > 2 && e < 4.5,
      pMinTrack: 2.0, // toy: long tracks need p ≳ 2 GeV
      muonId: (p4) => pmag(p4) > 3.0, // toy: must traverse the muon filters
      sigP: (p4) => { const p = pmag(p4); return 0.005 + 0.005 * Math.min(p, 200) / 200; }, // 0.5% → 1.0% at 200 GeV
      sigE: (E) => Math.hypot(0.10 / Math.sqrt(Math.max(E, 0.05)), 0.01), // toy ECAL
      sigT: 0.045, // ps, decay-time resolution
      pid: { K: { K: 0.95, pi: 0.05 }, pi: { pi: 0.95, K: 0.05 }, p: { p: 0.90, K: 0.10 } }, // toy RICH
      trigger(ev) { // toy, Run-2-like: one muon pT>1.5 GeV, or a hadron pT>3.5 GeV
        const mus = ev.final.filter((f) => f.det.muonId);
        if (mus.some((f) => pt(f.p4) > 1.5)) return "μ (pT > 1.5 GeV)";
        if (ev.final.some((f) => f.det.track && f.part.track !== "mu" && pt(f.p4) > 3.5)) return "hadron (pT > 3.5 GeV)";
        return null;
      },
      bkgDensity: 50, // toy: dimuon combinatorial background per fb⁻¹ per MeV near 5.4 GeV before the final selection (calibrated, see About)
    },
    CMS: {
      name: "CMS", geometry: "barrel",
      trackAcc: (e) => Math.abs(e) < 2.5, muonAcc: (e) => Math.abs(e) < 2.4, calAcc: (e) => Math.abs(e) < 3.0,
      pMinTrack: 0.5,
      muonId: (p4) => (Math.abs(eta(p4)) < 1.2 ? pt(p4) > 3.0 : pmag(p4) > 4.0), // toy: reach the muon stations
      sigP: (p4, isMu) => { const ae = Math.abs(eta(p4)); return isMu ? (ae < 1.2 ? 0.010 : 0.03) : (ae < 1.4 ? 0.015 : 0.025); }, // μ: 1% barrel, 3% endcaps; tracks 1.5% (|η|<1.4)
      sigE: (E) => Math.hypot(0.03 / Math.sqrt(Math.max(E, 0.05)), 0.005), // toy ECAL
      sigT: 0.07, // ps, toy
      pid: null, // no hadron identification at these momenta: mass hypothesis chosen by the analyst
      trigger(ev) { // toy, Run-2-like B-physics dimuon trigger: two muons pT > 4 GeV
        const mus = ev.final.filter((f) => f.det.muonId && pt(f.p4) > 4.0);
        if (mus.length >= 2) return "dimuon (pT > 4 GeV each)";
        return null;
      },
      bkgDensity: 12.5, // toy: same idea; higher trigger thresholds keep less combinatorics per fb⁻¹
    },
  };

  /* ---------------- event simulation ----------------
     spec = { parent, decay:[ids] (first step), chain: {id:[ids]} optional overrides, prod: 'b'|'c'|'prompt' } */
  function simulate(spec, detName, opts = {}) {
    const det = DET[detName];
    const parts = []; // {id, part, p4, vtx:[x,y,z] mm, end, mother, children, final}
    const P4 = spec.p4 || produce(spec.parent, spec.prod || prodKind(spec.parent));
    const root = { id: spec.parent, part: P[spec.parent], p4: P4, vtx: [0, 0, 0], mother: -1, children: [] };
    parts.push(root);
    const queue = [[0, spec.decay]];
    while (queue.length) {
      const [idx, forced] = queue.shift();
      const me = parts[idx];
      const dIds = forced || (spec.chain && spec.chain[me.id]) || autoDecay(me.id);
      // flight
      const ct = me.part.ctau;
      if (!dIds || ct === Infinity) { me.final = true; me.end = null; continue; }
      const m = me.part.mass, p = pmag(me.p4);
      const L = ct > 0 ? (p / m) * ct * expo() : 0;
      const u = p > 0 ? [me.p4.px / p, me.p4.py / p, me.p4.pz / p] : [0, 0, 1];
      me.flight = L; me.tTrue = ct > 0 ? (L * m) / (p * C_MM_PS) : 0;
      me.end = [me.vtx[0] + L * u[0], me.vtx[1] + L * u[1], me.vtx[2] + L * u[2]];
      // decays far outside the tracker are not followed (e.g. K± π± that live metres) unless the sandbox forces it
      if (L > 3000) {
        if (idx === 0 && spec.forceDecay) { me.flight = 0; me.tTrue = 0; me.end = me.vtx.slice(); me.forced = true; }
        else { me.final = true; me.end = null; continue; }
      }
      const masses = dIds.map((d) => P[d].mass);
      const ds = phaseSpace(me.p4, masses);
      if (!ds) { me.final = true; me.end = null; me.blocked = true; continue; }
      dIds.forEach((d, i) => {
        const child = { id: d, part: P[d], p4: ds[i], vtx: me.end.slice(), mother: idx, children: [] };
        parts.push(child); me.children.push(parts.length - 1);
        queue.push([parts.length - 1, null]);
      });
    }
    const ev = { spec, det: detName, parts, final: parts.filter((x) => x.final && x !== root || (x === root && x.final && !spec.decay)) };
    ev.final = parts.filter((x) => x.final && x.mother >= 0);
    // detector response
    for (const f of ev.final) f.det = respond(f, det, opts);
    ev.trigger = det.trigger(ev);
    // reconstruction of the root decay from its visible final-state descendants
    const vis = ev.final.filter((f) => f.part.track !== "nu");
    ev.allSeen = vis.every((f) => f.det.seen);
    ev.missing = ev.final.some((f) => f.part.track === "nu");
    ev.muOK = ev.final.filter((f) => f.part.track === "mu").every((f) => f.det.muonId);
    // particle-identification selection: with a RICH (LHCb) each hadron must be identified as the species the
    // analysis expects; without hadron PID (CMS) the analyst's mass hypothesis is used and nothing is rejected.
    ev.pidOK = !det.pid || vis.every((f) => !f.det.seen || !["pi", "K", "p"].includes(f.part.track) || f.det.hyp === ({ pi: "pi+", K: "K+", p: "p" })[f.part.track]);
    if (ev.allSeen && vis.length) {
      let sum = v4(0, 0, 0, 0);
      for (const f of vis) sum = add4(sum, f.det.p4);
      ev.mass = mass4(sum); ev.pReco = sum;
    } else ev.mass = null;
    ev.tTrue = root.tTrue || 0;
    ev.tReco = ev.tTrue + det.sigT * gauss();
    ev.reco = !!(ev.allSeen && ev.muOK && ev.pidOK && ev.trigger);
    return ev;
  }

  function respond(f, det, opts) {
    const e = eta(f.p4), t = f.part.track, charged = Math.abs(f.part.charge) > 0.5;
    const r = { eta: e, seen: false, track: false, muonId: false, p4: null, hyp: null };
    if (t === "nu") { r.why = "neutrino: invisible"; return r; }
    if (t === "q") { r.why = "coloured: cannot exist as a free particle"; return r; }
    if (t === "tau") { r.why = "τ decays within ~mm into ν + X"; return r; }
    if (!charged) { // photons, π0 photons, neutrons
      if (t === "gamma" && det.calAcc(e)) {
        const s = det.sigE(f.p4.E), k = Math.max(0, 1 + s * gauss());
        r.p4 = v4(f.p4.E * k, f.p4.px * k, f.p4.py * k, f.p4.pz * k); r.seen = true;
      } else r.why = t === "gamma" ? "outside calorimeter acceptance" : "neutral hadron: not reconstructed here";
      return r;
    }
    if (!det.trackAcc(e) || pmag(f.p4) < det.pMinTrack) { r.why = "outside tracking acceptance"; return r; }
    r.track = true;
    const isMu = t === "mu";
    if (isMu && det.muonAcc(e) && det.muonId(f.p4)) r.muonId = true;
    // momentum smearing (direction kept)
    const s = det.sigP(f.p4, isMu), k = 1 + s * gauss();
    const px = f.p4.px * k, py = f.p4.py * k, pz = f.p4.pz * k;
    // mass hypothesis: muons from the muon system, electrons from the calorimeter, hadrons from PID or the analyst
    let hyp = f.id;
    if (!isMu && t !== "e") {
      const trueT = t; // pi, K, p
      if (det.pid && det.pid[trueT]) {
        const tab = det.pid[trueT], x = rnd(); let acc = 0, pick = trueT;
        for (const kk in tab) { acc += tab[kk]; if (x < acc) { pick = kk; break; } }
        hyp = pick;
      } else hyp = (opts.hyp && opts.hyp[t]) || "pi";
      hyp = { pi: "pi+", K: "K+", p: "p" }[hyp] || f.id;
    }
    const m = P[hyp] ? P[hyp].mass : f.part.mass;
    r.p4 = v4(Math.sqrt(px * px + py * py + pz * pz + m * m), px, py, pz);
    r.hyp = hyp; r.seen = true;
    return r;
  }

  /* ---------------- rule engine ---------------- */
  const CKM = { ud: 0, us: 1, ub: 3, cd: 1, cs: 0, cb: 2, td: 3, ts: 2, tb: 0 }; // powers of λ ≈ 0.225
  const UP = ["u", "c", "t"], DOWN = ["d", "s", "b"], FL6 = ["u", "d", "s", "c", "b", "t"];
  const FNAME = { u: "u", d: "d", s: "s", c: "c", b: "b", t: "t" };

  function quarksOf(id, mixChoice) {
    const q = { ...P[id].quarks };
    if (q.mix === "K0") { delete q.mix; return mixChoice ? { d: 1, s: -1 } : { s: 1, d: -1 }; }
    return q;
  }
  function grossOf(id, mixChoice) { // count of q + q̄ per flavour, including hidden pairs
    const g = {}; const q = quarksOf(id, mixChoice);
    for (const f in q) g[f] = (g[f] || 0) + Math.abs(q[f]);
    const h = P[id].hidden; if (h) g[h] = (g[h] || 0) + 2;
    return g;
  }
  const sum = (arr, f) => arr.reduce((a, x) => a + f(x), 0);
  const fmtλ = (n) => (n === 0 ? "1" : n === 1 ? "λ" : `λ<sup>${n}</sup>`);

  function check1(parentId, dIds) {
    const par = P[parentId]; const ds = dIds.map((d) => P[d]);
    const out = { checks: [], notes: [], interaction: null, process: null, ckm: null, verdict: "allowed", tags: [] };
    const add = (name, ok, detail, level) => out.checks.push({ name, ok, detail, level: level || (ok ? "ok" : "fail") });
    if (!par || ds.some((x) => !x) || !dIds.length) { out.verdict = "incomplete"; return out; }

    // 1. colour
    const coloured = ds.filter((x) => x.colour !== 1);
    if (par.colour !== 1) add("Colour", false, "A quark or gluon cannot be prepared as a free initial state: confinement binds it into hadrons.");
    else if (coloured.length) add("Colour", false, "Coloured final state: quarks and gluons are confined. They hadronise into colour-singlet mesons and baryons (string breaking), so a free " + coloured.map((x) => x.html).join(", ") + " is never observed.");
    else add("Colour", true, "All particles are colour singlets.");

    // 2. charge, baryon number, lepton numbers
    const Q0 = par.charge, Q1 = sum(ds, (x) => x.charge);
    add("Electric charge", Math.abs(Q0 - Q1) < 1e-6, `Q: ${fmtQ(Q0)} → ${fmtQ(Q1)}`);
    const B0 = par.B, B1 = sum(ds, (x) => x.B);
    add("Baryon number", Math.abs(B0 - B1) < 1e-6, `B: ${fmtQ(B0)} → ${fmtQ(B1)}`);
    const L0 = par.L.reduce((a, b) => a + b, 0), L1 = sum(ds, (x) => x.L.reduce((a, b) => a + b, 0));
    add("Lepton number", L0 === L1, `L: ${L0} → ${L1}`);
    const fam = [0, 1, 2].map((i) => par.L[i] - sum(ds, (x) => x.L[i]));
    const lfv = L0 === L1 && fam.some((x) => x !== 0);
    add("Lepton flavour (Lₑ, L_μ, L_τ)", !lfv, lfv ? "Violated. Forbidden in the SM: with massive neutrinos the rate is ~10⁻⁵⁰, so observing it would be new physics." : "Each family number conserved.", lfv ? "sm" : "ok");

    // 3. energy
    const mf = sum(ds, (x) => x.mass);
    const kin = par.mass > mf;
    add("Energy (mass threshold)", kin, kin ? `Q-value = ${(1000 * (par.mass - mf)).toFixed(1)} MeV` : `Σm(final) = ${mf.toFixed(4)} GeV ≥ M = ${par.mass.toFixed(4)} GeV`);

    // 4. fermion-number parity (angular momentum: half-integer spins must balance)
    const half = (x) => (String(x.J || "").includes("/2") ? 1 : 0);
    const fp = (half(par) + sum(ds, half)) % 2 === 0;
    add("Angular momentum (spin-½ count)", fp, fp ? "Half-integer spins balance." : "An odd number of half-integer spins cannot match the parent's spin.");

    // 5. Landau–Yang
    if (par.J === "1" && dIds.length === 2 && dIds.every((d) => d === "gamma")) add("Landau–Yang", false, "A spin-1 particle cannot decay to two photons.");

    // 6. flavour bookkeeping (try both K0S assignments)
    if (par.colour !== 1 || ds.some((x) => x.colour !== 1)) {
      out.interaction = "—"; out.process = "Confinement: coloured objects never appear as free initial or final states.";
      out.verdict = "forbidden"; out.pdg = null; return out;
    }
    let best = null;
    // neutral kaons (K0S, K0L) are K0/K0bar mixtures: try each assignment, keep the one with the least flavour change
    const mixIdx = [];
    if (par.quarks && par.quarks.mix) mixIdx.push(-1);
    dIds.forEach((id, i) => { if (P[id].quarks && P[id].quarks.mix) mixIdx.push(i); });
    const nComb = 1 << Math.min(mixIdx.length, 6);
    for (let m = 0; m < nComb; m++) {
      const ch = (i) => { const k = mixIdx.indexOf(i); return k < 0 ? true : !!(m & (1 << k)); };
      const d = {}; FL6.forEach((f) => (d[f] = 0));
      const q0 = quarksOf(parentId, ch(-1)); for (const f in q0) d[f] -= q0[f];
      dIds.forEach((id, i) => { const q = quarksOf(id, ch(i)); for (const f in q) d[f] += q[f]; });
      const g = {}; FL6.forEach((f) => (g[f] = 0));
      dIds.forEach((id, i) => { const gg = grossOf(id, ch(i)); for (const f in gg) g[f] += gg[f]; });
      const g0 = grossOf(parentId, ch(-1));
      const score = FL6.reduce((a, f) => a + Math.abs(d[f]), 0);
      if (!best || score < best.score) best = { d, g, g0, score };
    }
    const { d, g, g0 } = best;
    const changed = FL6.filter((f) => d[f] !== 0);
    const leptons = ds.filter((x) => x.kind === "lepton" || x.kind === "neutrino");
    const nus = ds.filter((x) => x.kind === "neutrino");
    const photons = ds.filter((x) => x.id === "gamma");
    const dF2 = changed.some((f) => Math.abs(d[f]) >= 2);

    if (!changed.length && !nus.length) {
      // strong or electromagnetic
      const em = photons.length || leptons.length;
      out.interaction = em ? "electromagnetic" : "strong";
      if (par.hidden && (par.hidden === "c" || par.hidden === "b") && !(g[par.hidden] >= 2) && !em) {
        out.process = `${par.html}: c̄c/b̄b annihilation into gluons (OZI-suppressed, via three gluons)`.replace("c̄c/b̄b", par.hidden === "c" ? "c c̄" : "b b̄");
        out.tags.push("OZI-suppressed");
      } else if (em && leptons.length === 2 && !ds.some((x) => x.kind === "meson" || x.kind === "baryon")) {
        out.process = "annihilation through a virtual photon, γ* → ℓ⁺ℓ⁻";
      } else out.process = em ? "electromagnetic transition" : "strong decay (flavour conserved)";
      // C parity for strong/EM decays between C eigenstates
      // only neutral, flavourless states are C eigenstates (PDG quotes C for a whole isospin family, e.g. ρ(770))
      const allC = [par, ...ds].every((x) => (x.C === "+" || x.C === "-") && Math.abs(x.charge) < 1e-9 && !Object.keys(x.quarks || {}).length);
      if (allC) {
        const cf = ds.reduce((a, x) => a * (x.C === "+" ? 1 : -1), 1), c0 = par.C === "+" ? 1 : -1;
        add("C parity", cf === c0, `C: ${par.C} → ${cf > 0 ? "+" : "−"}${cf === c0 ? "" : " (strong and EM interactions conserve C)"}`);
      }
    } else {
      out.interaction = "weak";
      if (dF2) { add("ΔF ≤ 1 at first order", false, "A flavour changes by two units: impossible in a single weak transition (only through mixing or second-order weak processes)."); }
      const dU = sum(UP, (f) => d[f]), dD = sum(DOWN, (f) => d[f]);
      const lostUp = UP.filter((f) => d[f] < 0), gainUp = UP.filter((f) => d[f] > 0);
      const lostDn = DOWN.filter((f) => d[f] < 0), gainDn = DOWN.filter((f) => d[f] > 0);
      const chargedLeps = leptons.filter((x) => x.kind === "lepton");
      const sameFlavourPair = chargedLeps.length === 2 && chargedLeps[0].L.join() === chargedLeps[1].L.map((x) => -x).join();
      const nuPair = nus.length === 2;
      const hadronsOut = ds.filter((x) => x.kind === "meson" || x.kind === "baryon");
      const ORD = { t: 6, b: 5, c: 4, s: 3, d: 2, u: 1 };
      if (!changed.length) {
        out.process = "purely leptonic charged current: ℓ → ℓ′ ν ν̄ through a virtual W (|V| = 1)";
        out.ckm = 0;
      } else if (dU === 0 && dD === 0) {
        // neutral net change: FCNC, or tree-level with a q q̄ pair created by the W
        const sector = lostUp.length || gainUp.length ? (lostDn.length || gainDn.length ? "both" : "up") : "down";
        if (sector === "both") {
          // e.g. c → s u d̄
          const a = [...lostUp, ...gainUp], b = [...lostDn, ...gainDn];
          const qFrom = lostUp[0] || gainUp[0], qTo = gainDn[0] || lostDn[0];
          const w1 = lostUp.length ? lostUp[0] + gainDn[0] : gainUp[0] + lostDn[0];
          const w2 = gainUp.length && lostDn.length ? gainUp[0] + lostDn[0] : (lostUp[1] || gainUp[1] || "") + (lostDn[1] || gainDn[1] || "");
          const p1 = CKM[key(w1)] ?? 0, p2 = CKM[key(w2)] ?? 0;
          out.ckm = p1 + p2;
          out.process = `tree-level W emission or exchange (${procStr(d)}); |V<sub>${key(w1)}</sub> V<sub>${key(w2)}</sub>| ~ ${fmtλ(out.ckm)}`;
          void a; void b; void qFrom; void qTo;
        } else {
          const [qa] = sector === "down" ? [lostDn[0] || gainDn[0]] : [lostUp[0] || gainUp[0]];
          const pair = (sector === "down" ? [gainDn[0], lostDn[0]] : [gainUp[0], lostUp[0]]).sort((x, y) => ORD[y] - ORD[x]);
          void qa;
          const from = pair[0], to = pair[1]; // weak decays run heavy → light
          const extraUp = UP.filter((f) => (g[f] || 0) - (g0[f] || 0) >= 2);
          const extraDn = DOWN.filter((f) => (g[f] || 0) - (g0[f] || 0) >= 2);
          const fcncKey = [from, to].sort().join("");
          if (sector === "down" && extraUp.length && hadronsOut.length && !sameFlavourPair && !nuPair) {
            const u = extraUp.includes("c") ? "c" : extraUp[0];
            const p1 = CKM[u + from] ?? 0, p2 = CKM[u + to] ?? 0;
            out.ckm = p1 + p2;
            out.process = `tree-level W emission: ${FNAME[from]} → ${u} ${u}̄ ${FNAME[to]} (|V<sub>${u}${from}</sub> V<sub>${u}${to}</sub>| ~ ${fmtλ(out.ckm)})`;
            if (u === "u") { out.notes.push("Penguin (loop) amplitudes contribute at a similar level, since this tree is CKM-suppressed."); }
          } else if (sector === "up" && extraDn.length && hadronsOut.length) {
            const dq = extraDn.includes("s") ? "s" : extraDn[0];
            out.ckm = (CKM[from + dq] ?? 0) + (CKM[to + dq] ?? 0);
            out.process = `tree-level W emission: ${FNAME[from]} → ${dq} ${dq}̄ ${FNAME[to]} (|V<sub>${from}${dq}</sub> V<sub>${to}${dq}</sub>| ~ ${fmtλ(out.ckm)})`;
          } else {
            // flavour-changing neutral current: loop only
            const loopλ = { bs: 2, bd: 3, ds: 5, cu: 5 }[fcncKey];
            out.ckm = loopλ ?? null;
            out.tags.push("FCNC");
            out.process = `flavour-changing neutral current ${FNAME[from]} → ${FNAME[to]}: no tree level in the SM, only loops (penguins, boxes)` + (loopλ != null ? `; CKM ~ ${fmtλ(loopλ)}` : "") + (sector === "up" ? "; strongly GIM-suppressed" : "");
          }
        }
      } else if (Math.abs(dU) === 1 && Math.abs(dD) === 1 && dU === -dD) {
        // one charged-current vertex: q → q' W, W → ℓν or annihilation
        const u = (lostUp[0] || gainUp[0]), dn = (lostDn[0] || gainDn[0]);
        out.ckm = CKM[u + dn] ?? 0;
        const lept = chargedLeps.length + nus.length;
        if (lept === 2) out.process = (hadronsOut.length ? "semileptonic" : "leptonic annihilation") + ` charged current, W → ℓν (|V<sub>${u}${dn}</sub>| ~ ${fmtλ(out.ckm)})`;
        else if (hadronsOut.length) out.process = `hadronic charged current (|V<sub>${u}${dn}</sub>| ~ ${fmtλ(out.ckm)}); the W must also produce the extra quarks`;
        else out.process = "charged current";
      } else {
        out.process = `net flavour change (${procStr(d)}) needs more than one weak vertex`;
        out.tags.push("multi-W");
      }
      // helicity suppression for spin-0 → two leptons
      if (par.J === "0" && dIds.length === 2 && leptons.length === 2) {
        const ml = Math.max(...leptons.map((x) => x.mass));
        const r = (ml / par.mass) ** 2;
        if (r < 0.05) { out.tags.push("helicity-suppressed"); out.notes.push(`Helicity suppression: a spin-0 meson decaying to ℓℓ or ℓν needs a chirality flip, so the rate carries (m<sub>ℓ</sub>/M)² ≈ ${r.toExponential(1)}.`); }
      }
      if (out.ckm != null && !out.tags.includes("FCNC")) {
        const heavy = ["t", "b", "c", "s", "d", "u"].find((f) => quarksOf(parentId, true)[f] || par.hidden === f);
        const base = { b: 2, c: 0, s: 1, d: 0, u: 0, t: 0 }[heavy] ?? 0;
        const extra = out.ckm - base;
        out.ckmLead = base;
        if (extra === 1) { out.tags.push("Cabibbo-suppressed"); out.notes.push(`Cabibbo-suppressed: one extra power of λ ≈ 0.225 relative to the leading ${heavy}-quark transition (~${fmtλ(base)}).`); }
        else if (extra >= 2) { out.tags.push("CKM-suppressed"); out.notes.push(`CKM-suppressed: ${fmtλ(extra)} relative to the leading ${heavy}-quark transition, so other amplitudes (e.g. penguins) can compete.`); }
      }
    }
    // verdict
    const hard = out.checks.filter((c) => !c.ok && c.level === "fail");
    const sm = out.checks.filter((c) => !c.ok && c.level === "sm");
    if (hard.length) out.verdict = "forbidden";
    else if (sm.length) out.verdict = "forbidden-sm";
    else if (out.tags.some((t) => ["FCNC", "helicity-suppressed", "OZI-suppressed", "Cabibbo-suppressed", "CKM-suppressed", "multi-W"].includes(t))) out.verdict = "suppressed";
    out.pdg = findDecay(parentId, dIds);
    return out;
  }
  function key(s) { // CKM element key from a pair of flavours (order-free)
    const u = s.split("").find((x) => UP.includes(x)), d = s.split("").find((x) => DOWN.includes(x));
    return (u || "") + (d || "");
  }
  function procStr(d) { // net change of N(q) − N(q̄) per flavour
    const parts = FL6.filter((f) => d[f] !== 0).map((f) => `Δ${f} = ${d[f] > 0 ? "+" : "−"}${Math.abs(d[f])}`);
    return parts.length ? parts.join(", ") : "no net flavour change";
  }
  function fmtQ(x) { if (Math.abs(x - Math.round(x)) < 1e-6) return String(Math.round(x)).replace("-", "−"); const n = Math.round(x * 3); return `${n < 0 ? "−" : ""}${Math.abs(n)}/3`; }

  // Neutral D, B and Bs mesons oscillate, so a final state reachable only from the antiparticle is reached through mixing.
  const MIXERS = { D0: "D", D0bar: "D", B0: "B", B0bar: "B", Bs0: "Bs", Bs0bar: "Bs" };
  function check(parentId, dIds) {
    const r = check1(parentId, dIds);
    if (r.verdict === "forbidden" && MIXERS[parentId] && P[parentId] && r.checks.filter((c) => !c.ok).every((c) => c.name.startsWith("ΔF"))) {
      const anti = P[parentId].anti, r2 = check1(anti, dIds);
      if (r2.verdict === "allowed" || r2.verdict === "suppressed") {
        r2.tags.push("through mixing");
        r2.notes.unshift(`${P[parentId].html} cannot reach this final state directly, but it oscillates into ${P[anti].html}, which can. Measurements that do not tag the initial flavour count both.`);
        r2.pdg = r.pdg || r2.pdg;
        return r2;
      }
    }
    return r;
  }

  /* ---------------- statistics helpers ---------------- */
  function zAsimov(s, b) { if (s <= 0) return 0; if (b <= 0) return Math.sqrt(2 * s * 10); return Math.sqrt(2 * ((s + b) * Math.log(1 + s / b) - s)); }

  return {
    init, P, DECAYS, DET, FRAG, FRAG_RATIOS, ETA_MAX, C_MM_PS, rnd, gauss, expo, poisson, setSeed,
    v4, pmag, mass4, add4, pt, eta, boost, phaseSpace, produce, prodKind, hadronizeB, simulate, check,
    findDecay, decaysOf, nDecays, autoDecay, zAsimov,
  };
})();
if (typeof module !== "undefined") module.exports = FL;
