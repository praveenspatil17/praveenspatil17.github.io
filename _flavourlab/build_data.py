"""Build data.json for Flavour Lab from the PDG database (pdg Python package, offline).

Usage:  pip install pdg  &&  python build_data.py   -> writes data.json

Everything numerical about particles and decays comes from the PDG Review of Particle Physics
(data licensed CC BY 4.0). Hand-coded here: quark content, lepton numbers, display names,
which particles count as "stable" inside a detector, and the table that maps PDG decay-mode
names onto the game's particle ids.

Decay modes: every exclusive mode the PDG lists for a parent in the game is read, and kept when
each product in its description maps onto a particle the game knows (resonances such as K*(892),
D*(2010), rho, eta' included). Descriptions with sums, wildcards, "+ c.c.", unflavoured
generic states ("pi", "K", "hadrons", "anything"), brackets or other qualifiers are skipped.
A neutral kaon written as K0 / Kbar0 is shown as K0S with the factor 1/2 applied (flagged).
Every kept mode is checked for charge, baryon number and lepton-family numbers.
"""
import json
import math
import re
import warnings
from collections import Counter

warnings.filterwarnings("ignore")
import pdg  # noqa: E402

C_MM_PER_S = 2.99792458e11  # speed of light in mm/s

# id, mcid, display (HTML), quark content {flavour: net count}, kind, track type,
# antiparticle id (or None if self-conjugate), antiparticle display
O = lambda s: f'<span class="ovl">{s}</span>'  # noqa: E731
PARTICLES = [
    # leptons, photon
    ("e-", 11, "e<sup>−</sup>", {}, "lepton", "e", "e+", "e<sup>+</sup>"),
    ("mu-", 13, "μ<sup>−</sup>", {}, "lepton", "mu", "mu+", "μ<sup>+</sup>"),
    ("tau-", 15, "τ<sup>−</sup>", {}, "lepton", "tau", "tau+", "τ<sup>+</sup>"),
    ("nu_e", 12, "ν<sub>e</sub>", {}, "neutrino", "nu", "nu_ebar", O("ν") + "<sub>e</sub>"),
    ("nu_mu", 14, "ν<sub>μ</sub>", {}, "neutrino", "nu", "nu_mubar", O("ν") + "<sub>μ</sub>"),
    ("nu_tau", 16, "ν<sub>τ</sub>", {}, "neutrino", "nu", "nu_taubar", O("ν") + "<sub>τ</sub>"),
    ("gamma", 22, "γ", {}, "boson", "gamma", None, None),
    # light unflavoured mesons
    ("pi+", 211, "π<sup>+</sup>", {"u": 1, "d": -1}, "meson", "pi", "pi-", "π<sup>−</sup>"),
    ("pi0", 111, "π<sup>0</sup>", {}, "meson", "pi0", None, None),
    ("eta", 221, "η", {}, "meson", "pi0", None, None),
    ("etap", 331, "η′", {}, "meson", "res", None, None),
    ("rho0", 113, "ρ<sup>0</sup>", {}, "meson", "res", None, None),
    ("rho+", 213, "ρ<sup>+</sup>", {"u": 1, "d": -1}, "meson", "res", "rho-", "ρ<sup>−</sup>"),
    ("omega", 223, "ω", {}, "meson", "res", None, None),
    ("phi", 333, "φ", {}, "meson", "res", None, None),
    # strange mesons
    ("K+", 321, "K<sup>+</sup>", {"u": 1, "s": -1}, "meson", "K", "K-", "K<sup>−</sup>"),
    ("K0S", 310, "K<sup>0</sup><sub>S</sub>", {"mix": "K0"}, "meson", "KS", None, None),
    ("K0L", 130, "K<sup>0</sup><sub>L</sub>", {"mix": "K0"}, "meson", "n", None, None),
    ("K*0", 313, "K<sup>*0</sup>", {"d": 1, "s": -1}, "meson", "res", "K*0bar", O("K") + "<sup>*0</sup>"),
    ("K*+", 323, "K<sup>*+</sup>", {"u": 1, "s": -1}, "meson", "res", "K*-", "K<sup>*−</sup>"),
    # baryons
    ("p", 2212, "p", {"u": 2, "d": 1}, "baryon", "p", "pbar", O("p")),
    ("n", 2112, "n", {"u": 1, "d": 2}, "baryon", "n", "nbar", O("n")),
    ("Lambda", 3122, "Λ", {"u": 1, "d": 1, "s": 1}, "baryon", "res", "Lambdabar", O("Λ")),
    ("Sigma+", 3222, "Σ<sup>+</sup>", {"u": 2, "s": 1}, "baryon", "res", "Sigmabar-", O("Σ") + "<sup>−</sup>"),
    ("Sigma0", 3212, "Σ<sup>0</sup>", {"u": 1, "d": 1, "s": 1}, "baryon", "res", "Sigmabar0", O("Σ") + "<sup>0</sup>"),
    ("Sigma-", 3112, "Σ<sup>−</sup>", {"d": 2, "s": 1}, "baryon", "res", "Sigmabar+", O("Σ") + "<sup>+</sup>"),
    ("Xi0", 3322, "Ξ<sup>0</sup>", {"u": 1, "s": 2}, "baryon", "res", "Xibar0", O("Ξ") + "<sup>0</sup>"),
    ("Xi-", 3312, "Ξ<sup>−</sup>", {"d": 1, "s": 2}, "baryon", "res", "Xibar+", O("Ξ") + "<sup>+</sup>"),
    ("Omega-", 3334, "Ω<sup>−</sup>", {"s": 3}, "baryon", "res", "Omegabar+", O("Ω") + "<sup>+</sup>"),
    # charm
    ("D0", 421, "D<sup>0</sup>", {"c": 1, "u": -1}, "meson", "heavy", "D0bar", O("D") + "<sup>0</sup>"),
    ("D+", 411, "D<sup>+</sup>", {"c": 1, "d": -1}, "meson", "heavy", "D-", "D<sup>−</sup>"),
    ("Ds+", 431, "D<sub>s</sub><sup>+</sup>", {"c": 1, "s": -1}, "meson", "heavy", "Ds-", "D<sub>s</sub><sup>−</sup>"),
    ("D*+", 413, "D<sup>*+</sup>", {"c": 1, "d": -1}, "meson", "res", "D*-", "D<sup>*−</sup>"),
    ("D*0", 423, "D<sup>*0</sup>", {"c": 1, "u": -1}, "meson", "res", "D*0bar", O("D") + "<sup>*0</sup>"),
    ("Ds*+", 433, "D<sub>s</sub><sup>*+</sup>", {"c": 1, "s": -1}, "meson", "res", "Ds*-", "D<sub>s</sub><sup>*−</sup>"),
    ("Lambdac+", 4122, "Λ<sub>c</sub><sup>+</sup>", {"u": 1, "d": 1, "c": 1}, "baryon", "heavy", "Lambdacbar-", O("Λ") + "<sub>c</sub><sup>−</sup>"),
    ("Xic+", 4232, "Ξ<sub>c</sub><sup>+</sup>", {"u": 1, "s": 1, "c": 1}, "baryon", "heavy", "Xicbar-", O("Ξ") + "<sub>c</sub><sup>−</sup>"),
    ("Xic0", 4132, "Ξ<sub>c</sub><sup>0</sup>", {"d": 1, "s": 1, "c": 1}, "baryon", "heavy", "Xicbar0", O("Ξ") + "<sub>c</sub><sup>0</sup>"),
    ("Omegac0", 4332, "Ω<sub>c</sub><sup>0</sup>", {"s": 2, "c": 1}, "baryon", "heavy", "Omegacbar0", O("Ω") + "<sub>c</sub><sup>0</sup>"),
    # charmonium
    ("etac", 441, "η<sub>c</sub>", {}, "meson", "res", None, None),
    ("Jpsi", 443, "J/ψ", {}, "meson", "res", None, None),
    ("chic1", 20443, "χ<sub>c1</sub>", {}, "meson", "res", None, None),
    ("psi2S", 100443, "ψ(2S)", {}, "meson", "res", None, None),
    # beauty
    ("B+", 521, "B<sup>+</sup>", {"u": 1, "b": -1}, "meson", "heavy", "B-", "B<sup>−</sup>"),
    ("B0", 511, "B<sup>0</sup>", {"d": 1, "b": -1}, "meson", "heavy", "B0bar", O("B") + "<sup>0</sup>"),
    ("Bs0", 531, "B<sub>s</sub><sup>0</sup>", {"s": 1, "b": -1}, "meson", "heavy", "Bs0bar", O("B") + "<sub>s</sub><sup>0</sup>"),
    ("Bc+", 541, "B<sub>c</sub><sup>+</sup>", {"c": 1, "b": -1}, "meson", "heavy", "Bc-", "B<sub>c</sub><sup>−</sup>"),
    ("Lambdab0", 5122, "Λ<sub>b</sub><sup>0</sup>", {"u": 1, "d": 1, "b": 1}, "baryon", "heavy", "Lambdab0bar", O("Λ") + "<sub>b</sub><sup>0</sup>"),
    ("Xib-", 5132, "Ξ<sub>b</sub><sup>−</sup>", {"d": 1, "s": 1, "b": 1}, "baryon", "heavy", "Xibbar+", O("Ξ") + "<sub>b</sub><sup>+</sup>"),
    ("Xib0", 5232, "Ξ<sub>b</sub><sup>0</sup>", {"u": 1, "s": 1, "b": 1}, "baryon", "heavy", "Xibbar0", O("Ξ") + "<sub>b</sub><sup>0</sup>"),
    ("Omegab-", 5332, "Ω<sub>b</sub><sup>−</sup>", {"s": 2, "b": 1}, "baryon", "heavy", "Omegabbar+", O("Ω") + "<sub>b</sub><sup>+</sup>"),
    # bottomonium
    ("Upsilon1S", 553, "Υ(1S)", {}, "meson", "res", None, None),
    ("Upsilon2S", 100553, "Υ(2S)", {}, "meson", "res", None, None),
    ("Upsilon3S", 200553, "Υ(3S)", {}, "meson", "res", None, None),
]
LEPTON_NUMBERS = {"e-": (1, 0, 0), "mu-": (0, 1, 0), "tau-": (0, 0, 1),
                  "nu_e": (1, 0, 0), "nu_mu": (0, 1, 0), "nu_tau": (0, 0, 1)}
STABLE = {"e-", "p", "gamma", "nu_e", "nu_mu", "nu_tau"}  # never parents

# PDG decay-product names -> game ids. A tuple value means (id, factor applied to the rate).
NAMES = {
    "e-": "e-", "e+": "e+", "mu-": "mu-", "mu+": "mu+", "tau-": "tau-", "tau+": "tau+",
    "nu_e": "nu_e", "nubar_e": "nu_ebar", "nu_mu": "nu_mu", "nubar_mu": "nu_mubar", "nu_tau": "nu_tau", "nubar_tau": "nu_taubar",
    "gamma": "gamma",
    "pi+": "pi+", "pi-": "pi-", "pi0": "pi0", "eta": "eta", "eta^'": "etap", "eta^'(958)": "etap",
    "rho0": "rho0", "rho(770)0": "rho0", "rho+": "rho+", "rho-": "rho-", "rho(770)+": "rho+", "rho(770)-": "rho-",
    "omega": "omega", "omega(782)": "omega", "phi": "phi", "phi(1020)": "phi",
    "K+": "K+", "K-": "K-", "K0S": "K0S", "K0L": "K0L", "K0": ("K0S", 0.5), "Kbar0": ("K0S", 0.5),
    "K^*(892)0": "K*0", "Kbar^*(892)0": "K*0bar", "K^*(892)+": "K*+", "K^*(892)-": "K*-",
    "p": "p", "pbar": "pbar", "n": "n", "nbar": "nbar",
    "Lambda": "Lambda", "Lambdabar": "Lambdabar", "Sigma+": "Sigma+", "Sigma0": "Sigma0", "Sigma-": "Sigma-",
    "Sigmabar-": "Sigmabar-", "Sigmabar0": "Sigmabar0", "Sigmabar+": "Sigmabar+",
    "Xi0": "Xi0", "Xi-": "Xi-", "Xibar0": "Xibar0", "Xibar+": "Xibar+", "Omega-": "Omega-", "Omegabar+": "Omegabar+",
    "D0": "D0", "Dbar0": "D0bar", "D+": "D+", "D-": "D-", "D_s()+": "Ds+", "D_s()-": "Ds-",
    "D^*(2010)+": "D*+", "D^*(2010)-": "D*-", "D^*(2007)0": "D*0", "Dbar^*(2007)0": "D*0bar",
    "D_s^*()+": "Ds*+", "D_s^*()-": "Ds*-",
    "Lambda_c()+": "Lambdac+", "Lambdabar_c()-": "Lambdacbar-",
    "Xi_c()+": "Xic+", "Xi_c()0": "Xic0", "Xibar_c()-": "Xicbar-", "Xibar_c()0": "Xicbar0", "Omega_c()0": "Omegac0",
    "eta_c(1S)": "etac", "eta_c": "etac", "J/psi(1S)": "Jpsi", "J/psi": "Jpsi", "chi_c1(1P)": "chic1", "psi(2S)": "psi2S",
    "Upsilon(1S)": "Upsilon1S", "Upsilon(2S)": "Upsilon2S",
}
# Long resonances the PDG lists as ~100% to one channel, with the charge share fixed by isospin (derived, flagged).
DERIVED = [
    ("K*0", ["K+", "pi-"], 2 / 3, "K*(892) → Kπ ≈ 100% (PDG); K⁺π⁻ share 2/3 from isospin"),
    ("K*0", ["K0S", "pi0"], 1 / 6, "K*(892) → Kπ ≈ 100% (PDG); K⁰π⁰ share 1/3 from isospin, × ½ for K⁰ → K⁰S"),
    ("K*+", ["K0S", "pi+"], 1 / 3, "K*(892) → Kπ ≈ 100% (PDG); K⁰π⁺ share 2/3 from isospin, × ½ for K⁰ → K⁰S"),
    ("K*+", ["K+", "pi0"], 1 / 3, "K*(892) → Kπ ≈ 100% (PDG); K⁺π⁰ share 1/3 from isospin"),
    ("rho0", ["pi+", "pi-"], 1.0, "ρ(770) → ππ ≈ 100% (PDG); ρ⁰ → π⁺π⁻ by charge conservation and Bose symmetry"),
    ("rho+", ["pi+", "pi0"], 1.0, "ρ(770) → ππ ≈ 100% (PDG); ρ⁺ → π⁺π⁰ by charge conservation"),
    ("mu-", ["e-", "nu_ebar", "nu_mu"], 1.0, "μ⁻ → e⁻ ν̄ₑ ν_μ ≈ 100% (PDG)"),
]
# Descriptions whose literal reading is unphysical (a PDG naming shortcut): the intended products.
FIXES = {"B+ --> K^*(892)+ K^*(892)0": ["K*+", "K*0bar"]}
SKIP_WORDS = {",", "c.c.", "+c.c.", "c.c", "x", "neutrals", "hadrons", "anything", "invisible", "via", "or", "and",
              "nonresonant", "non-resonant", "Sum", "of", "modes", "exclusive", "(non-res)", "semileptonic", "DCS"}


def expand(tok):
    """'2pi+' -> ['pi+', 'pi+'];  returns None for anything not a plain product name."""
    m = re.fullmatch(r"([2-6])([A-Za-z].*)", tok)
    if m:
        return [m.group(2)] * int(m.group(1))
    return [tok]


def parse(desc, parent_pdg_name):
    if desc in FIXES:
        return (FIXES[desc][:], 1.0, ["PDG writes K*(892)0; the anti-K*0 is meant (b̄ → d̄ penguin with s s̄ popping)"])
    if "-->" not in desc:
        return None
    lhs, rhs = desc.split("-->", 1)
    out, factor, notes = [], 1.0, []
    toks = rhs.split()
    if "nu" in toks and "nubar" in toks:  # summed over the three neutrino flavours
        toks.remove("nu"); toks.remove("nubar"); toks += ["nu_e", "nubar_e"]
        notes.append("νν̄ summed over the three flavours (shown as ν_e ν̄_e)")
    for tok in toks:
        if tok in SKIP_WORDS or any(ch in tok for ch in "[]{}<>=") or tok.startswith("("):
            return None
        for name in expand(tok):
            v = NAMES.get(name)
            if v is None:
                return None
            if isinstance(v, tuple):
                out.append(v[0]); factor *= v[1]; notes.append("K⁰ → K⁰S share ½ applied")
            else:
                out.append(v)
    return (out, factor, sorted(set(notes))) if out else None


def main():
    api = pdg.connect()
    out = {"edition": api.default_edition,
           "source": "PDG Review of Particle Physics via the pdg Python API (data CC BY 4.0)",
           "particles": {}, "decays": []}
    k0 = api.get_particle_by_mcid(311)
    Q = {}  # id -> (charge, baryon number, lepton numbers) for checks
    pdgname = {}
    for pid, mcid, disp, quarks, kind, trk, anti, antiHtml in PARTICLES:
        p = api.get_particle_by_mcid(mcid)
        try:
            mass = p.mass
        except Exception:
            mass = k0.mass if mcid in (310, 130) else None
        if mcid in (22, 12, 14, 16):
            mass = 0.0
        try:
            tau = p.lifetime if p.has_lifetime_entry else None
        except Exception:
            tau = None
        try:
            width = p.width
        except Exception:
            width = None
        ctau_mm = tau * C_MM_PER_S if tau else None
        if mcid in (11, 2212, 12, 14, 16, 22):
            ctau_mm = math.inf
        le = LEPTON_NUMBERS.get(pid, (0, 0, 0))
        B = 1 if kind == "baryon" else 0
        out["particles"][pid] = {
            "mcid": mcid, "pdgid": p.pdgid, "pdgName": p.name, "html": disp,
            "mass": mass, "tau_s": tau, "ctau_mm": (None if ctau_mm is None else ("inf" if ctau_mm == math.inf else ctau_mm)),
            "width": width, "charge": p.charge, "J": p.quantum_J, "P": p.quantum_P, "C": p.quantum_C,
            "quarks": quarks, "B": B, "L": list(le), "kind": kind, "track": trk,
            "anti": anti, "antiHtml": antiHtml,
        }
        pdgname[pid] = p.name
        Q[pid] = (p.charge, B, le)
        if anti:
            Q[anti] = (-p.charge, -B, tuple(-x for x in le))

    def conserved(parent, ds, limit):
        """Charge always; baryon number and lepton-family numbers too, except for upper limits on
        searches for modes the Standard Model forbids (those are kept and flagged by the game)."""
        qc, bc, lc = Q[parent]
        q = sum(Q[d][0] for d in ds); b = sum(Q[d][1] for d in ds)
        l = tuple(sum(Q[d][2][i] for d in ds) for i in range(3))
        if abs(q - qc) > 1e-6:
            return False
        if limit:
            return True
        return b == bc and l == tuple(lc)

    seen, skipped, rejected = set(), Counter(), []
    m_parent = Counter()
    for pid, mcid, *_ in PARTICLES:
        if pid in STABLE:
            continue
        p = api.get_particle_by_mcid(mcid)
        for bf in p.branching_fractions():
            r = parse(bf.description, p.name)
            if r is None:
                skipped[pid] += 1
                continue
            ds, factor, notes = r
            if len(ds) > 6 or not conserved(pid, ds, bool(bf.is_limit)):
                rejected.append(bf.description)
                continue
            try:
                val, ep, em = bf.value, bf.error_positive, bf.error_negative
            except Exception:
                continue
            if val is None:
                continue
            key = (pid, tuple(sorted(ds)))
            direct = factor == 1.0
            if key in seen:
                if not direct:
                    continue
                out["decays"] = [d for d in out["decays"] if not (d["parent"] == pid and tuple(sorted(d["daughters"])) == key[1])]
            seen.add(key)
            r4 = lambda x: None if x is None else float(f"{x:.4g}")  # noqa: E731
            rec = {"parent": pid, "daughters": ds, "pdgid": bf.pdgid.split("/")[0], "value": r4(val * factor),
                   "errPlus": r4(ep * factor if ep is not None else None), "errMinus": r4(em * factor if em is not None else None)}
            if bf.is_limit:
                rec["limit"] = True
            if notes:
                rec["note"] = "; ".join(notes)
            out["decays"].append(rec)
            m_parent[pid] += 1
    for parent, dau, val, note in DERIVED:
        key = (parent, tuple(sorted(dau)))
        if key in seen:
            continue
        seen.add(key)
        out["decays"].append({"parent": parent, "daughters": dau, "note": note, "pdgid": "derived",
                              "value": round(val, 4), "errPlus": None, "errMinus": None, "derived": True})
    # most probable first within each parent
    order = {pid: i for i, (pid, *_r) in enumerate(PARTICLES)}
    out["decays"].sort(key=lambda d: (order[d["parent"]], d.get("limit", False), -(d["value"] or 0)))
    with open("data.json", "w") as f:
        json.dump(out, f, separators=(",", ":"))
    n_lim = sum(d.get("limit", False) for d in out["decays"])
    print("wrote data.json:", len(out["particles"]), "particles,", len(out["decays"]), "decays (", n_lim, "upper limits), edition", out["edition"])
    print("per parent:", dict(m_parent))
    if rejected:
        print("rejected by conservation checks:", len(rejected), rejected[:8])


if __name__ == "__main__":
    main()
