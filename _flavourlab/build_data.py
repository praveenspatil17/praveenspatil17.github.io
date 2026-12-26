"""Build data.json for Flavour Lab from the PDG database (pdg Python package, offline).

Usage:  pip install pdg  &&  python build_data.py  > writes data.json
Everything numerical about particles comes from the PDG Review of Particle Physics
(data licensed CC BY 4.0). Hand-coded here: quark content, lepton numbers, display names,
and which particles count as "stable" inside a detector.
"""
import json
import math
import warnings

warnings.filterwarnings("ignore")
import pdg  # noqa: E402

C_MM_PER_S = 2.99792458e11  # speed of light in mm/s

# id, mcid, display (HTML), quark content {flavour: net count}, kind, track type
PARTICLES = [
    # leptons, photon
    ("e-", 11, "e<sup>−</sup>", {}, "lepton", "e"),
    ("mu-", 13, "μ<sup>−</sup>", {}, "lepton", "mu"),
    ("tau-", 15, "τ<sup>−</sup>", {}, "lepton", "tau"),
    ("nu_e", 12, "ν<sub>e</sub>", {}, "neutrino", "nu"),
    ("nu_mu", 14, "ν<sub>μ</sub>", {}, "neutrino", "nu"),
    ("nu_tau", 16, "ν<sub>τ</sub>", {}, "neutrino", "nu"),
    ("gamma", 22, "γ", {}, "boson", "gamma"),
    # light hadrons
    ("pi+", 211, "π<sup>+</sup>", {"u": 1, "d": -1}, "meson", "pi"),
    ("pi0", 111, "π<sup>0</sup>", {}, "meson", "pi0"),
    ("K+", 321, "K<sup>+</sup>", {"u": 1, "s": -1}, "meson", "K"),
    ("K0S", 310, "K<sup>0</sup><sub>S</sub>", {"mix": "K0"}, "meson", "KS"),
    ("eta", 221, "η", {}, "meson", "pi0"),
    ("rho0", 113, "ρ<sup>0</sup>", {}, "meson", "res"),
    ("omega", 223, "ω", {}, "meson", "res"),
    ("phi", 333, "φ", {}, "meson", "res"),
    ("K*0", 313, "K<sup>*0</sup>", {"d": 1, "s": -1}, "meson", "res"),
    ("p", 2212, "p", {"u": 2, "d": 1}, "baryon", "p"),
    ("n", 2112, "n", {"u": 1, "d": 2}, "baryon", "n"),
    ("Lambda", 3122, "Λ", {"u": 1, "d": 1, "s": 1}, "baryon", "res"),
    # charm
    ("D0", 421, "D<sup>0</sup>", {"c": 1, "u": -1}, "meson", "heavy"),
    ("D+", 411, "D<sup>+</sup>", {"c": 1, "d": -1}, "meson", "heavy"),
    ("Ds+", 431, "D<sub>s</sub><sup>+</sup>", {"c": 1, "s": -1}, "meson", "heavy"),
    ("Lambdac+", 4122, "Λ<sub>c</sub><sup>+</sup>", {"u": 1, "d": 1, "c": 1}, "baryon", "heavy"),
    ("Jpsi", 443, "J/ψ", {}, "meson", "res"),
    ("psi2S", 100443, "ψ(2S)", {}, "meson", "res"),
    # beauty
    ("B+", 521, "B<sup>+</sup>", {"u": 1, "b": -1}, "meson", "heavy"),
    ("B0", 511, "B<sup>0</sup>", {"d": 1, "b": -1}, "meson", "heavy"),
    ("Bs0", 531, "B<sub>s</sub><sup>0</sup>", {"s": 1, "b": -1}, "meson", "heavy"),
    ("Lambdab0", 5122, "Λ<sub>b</sub><sup>0</sup>", {"u": 1, "d": 1, "b": 1}, "baryon", "heavy"),
    ("Bc+", 541, "B<sub>c</sub><sup>+</sup>", {"c": 1, "b": -1}, "meson", "heavy"),
    ("Upsilon1S", 553, "Υ(1S)", {}, "meson", "res"),
]
# Self-conjugate hidden-flavour states (net flavour zero) need no quark entry above.

LEPTON_NUMBERS = {"e-": (1, 0, 0), "mu-": (0, 1, 0), "tau-": (0, 0, 1),
                  "nu_e": (1, 0, 0), "nu_mu": (0, 1, 0), "nu_tau": (0, 0, 1)}

# Decays: (parent id, [daughter ids], PDG description exactly as in the database)
# Antiparticle decays are the charge conjugates (handled in the game).
DECAYS = [
    ("Bs0", ["mu+", "mu-"], "B_s()0 --> mu+ mu-"),
    ("Bs0", ["Jpsi", "phi"], "B_s()0 --> J/psi(1S) phi"),
    ("Bs0", ["K+", "K-"], "B_s()0 --> K+ K-"),
    ("Bs0", ["phi", "mu+", "mu-"], "B_s()0 --> phi(1020) mu+ mu-"),
    ("B+", ["Jpsi", "K+"], "B+ --> J/psi(1S) K+"),
    ("B+", ["K+", "mu+", "mu-"], "B+ --> K+ mu+ mu-"),
    ("B+", ["pi+", "mu+", "mu-"], "B+ --> pi+ mu+ mu-"),
    ("B+", ["D0bar", "pi+"], "B+ --> Dbar0 pi+"),
    ("B+", ["K+", "e+", "mu-"], "B+ --> K+ e+ mu-"),
    ("B0", ["K+", "pi-"], "B0 --> K+ pi-"),
    ("B0", ["pi+", "pi-"], "B0 --> pi+ pi-"),
    ("B0", ["Jpsi", "K0S"], "B0 --> J/psi(1S) K0"),
    ("B0", ["K*0", "mu+", "mu-"], "B0 --> K^*(892)0 mu+ mu-"),
    ("B0", ["D-", "pi+"], "B0 --> D- pi+"),
    ("B0", ["mu+", "mu-"], "B0 --> mu+ mu-"),
    ("Lambdab0", ["Jpsi", "p", "K-"], "Lambda_b()0 --> p J/psi K-"),
    ("Lambdab0", ["Lambdac+", "pi-"], "Lambda_b()0 --> Lambda_c()+ pi-"),
    ("Jpsi", ["mu+", "mu-"], "J/psi(1S) --> mu+ mu-"),
    ("Jpsi", ["e+", "e-"], "J/psi(1S) --> e+ e-"),
    ("Jpsi", ["p", "pbar"], "J/psi(1S) --> p pbar"),
    ("psi2S", ["mu+", "mu-"], "psi(2S) --> mu+ mu-"),
    ("psi2S", ["Jpsi", "pi+", "pi-"], "psi(2S) --> J/psi(1S) pi+ pi-"),
    ("Upsilon1S", ["mu+", "mu-"], "Upsilon(1S) --> mu+ mu-"),
    ("D0", ["K-", "pi+"], "D0 --> K- pi+"),
    ("D0", ["K+", "K-"], "D0 --> K+ K-"),
    ("D0", ["pi+", "pi-"], "D0 --> pi+ pi-"),
    ("D+", ["K-", "pi+", "pi+"], "D+ --> K- 2pi+"),
    ("Ds+", ["K+", "K-", "pi+"], "D_s()+ --> K+ K- pi+"),
    ("Lambdac+", ["p", "K-", "pi+"], "Lambda_c()+ --> p K- pi+"),
    ("phi", ["K+", "K-"], "phi(1020) --> K+ K-"),
    ("K0S", ["pi+", "pi-"], "K0S --> pi+ pi-"),
    ("pi0", ["gamma", "gamma"], "pi0 --> 2gamma"),
    ("Lambda", ["p", "pi-"], "Lambda --> p pi-"),
    ("omega", ["pi+", "pi-", "pi0"], "omega(782) --> pi+ pi- pi0"),
]
# K*(892)0 -> K+ pi-: PDG lists K pi as ~100%; the K+ pi- share is 2/3 by isospin (derived, flagged).
DERIVED = [("K*0", ["K+", "pi-"], 2.0 / 3.0, "K*(892) → Kπ ≈ 100% (PDG); K⁺π⁻ share 2/3 from isospin"),
           ("rho0", ["pi+", "pi-"], 1.0, "ρ(770) → ππ ≈ 100% (PDG); ρ⁰ → π⁺π⁻ by charge conservation and Bose symmetry")]


def main():
    api = pdg.connect()
    out = {"edition": None, "source": "PDG Review of Particle Physics via the pdg Python API (data CC BY 4.0)",
           "particles": {}, "decays": []}
    out["edition"] = api.default_edition
    k0 = api.get_particle_by_mcid(311)
    for pid, mcid, disp, quarks, kind, trk in PARTICLES:
        p = api.get_particle_by_mcid(mcid)
        try:
            mass = p.mass
        except Exception:
            mass = k0.mass if mcid in (310, 130) else None
        if mcid == 22:
            mass = 0.0
        if mcid in (12, 14, 16):
            mass = 0.0
        tau = None
        try:
            tau = p.lifetime if p.has_lifetime_entry else None
        except Exception:
            tau = None
        width = None
        try:
            width = p.width
        except Exception:
            width = None
        ctau_mm = tau * C_MM_PER_S if tau else None
        if mcid in (11, 2212, 12, 14, 16, 22):
            ctau_mm = math.inf
        le = LEPTON_NUMBERS.get(pid, (0, 0, 0))
        out["particles"][pid] = {
            "mcid": mcid, "pdgid": p.pdgid, "pdgName": p.name, "html": disp,
            "mass": mass, "tau_s": tau, "ctau_mm": (None if ctau_mm is None else ("inf" if ctau_mm == math.inf else ctau_mm)),
            "width": width, "charge": p.charge, "J": p.quantum_J, "P": p.quantum_P, "C": p.quantum_C,
            "quarks": quarks, "B": (1 if kind == "baryon" else 0), "L": le, "kind": kind, "track": trk,
        }
    for parent, dau, desc in DECAYS:
        mcid = out["particles"][parent]["mcid"]
        p = api.get_particle_by_mcid(mcid)
        hit = None
        for bf in p.exclusive_branching_fractions():
            if bf.description == desc:
                hit = bf
                break
        if hit is None:
            raise SystemExit(f"not found: {desc}")
        rec = {"parent": parent, "daughters": dau, "pdgDesc": desc, "pdgid": hit.pdgid, "limit": bool(hit.is_limit)}
        try:
            rec.update(value=hit.value, errPlus=hit.error_positive, errMinus=hit.error_negative)
        except Exception:
            rec.update(value=None)
        out["decays"].append(rec)
    for parent, dau, val, note in DERIVED:
        out["decays"].append({"parent": parent, "daughters": dau, "pdgDesc": note, "pdgid": "M018.1 (derived)",
                              "limit": False, "value": val, "errPlus": None, "errMinus": None, "derived": True})
    with open("data.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote data.json:", len(out["particles"]), "particles,", len(out["decays"]), "decays, edition", out["edition"])


if __name__ == "__main__":
    main()
