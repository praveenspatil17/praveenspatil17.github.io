"""Write _sumrules/states.json: hadrons offered in the picker, with masses from the PDG database (pip install pdg)."""
import json, pathlib, pdg
api = pdg.connect()
# id: (mcid, label, J^P(C), quark content, channel (Q, q, J) or None, note)
F = [
 ('Charmed mesons', [('D', 411, 'D⁺', '0⁻', 'c d̄', 'cuP', ''), ('Dst', 413, 'D*(2010)⁺', '1⁻', 'c d̄', 'cuV', ''), ('D0st', 10421, 'D₀*(2300)', '0⁺', 'c q̄', 'cuS', ''), ('D1', 20423, 'D₁(2430)⁰', '1⁺', 'c ū', 'cuA', ''),
   ('D1n', 10423, 'D₁(2420)⁰', '1⁺', 'c ū', None, 'The narrow 1⁺ state belongs to the j = 3/2 doublet and decouples from the axial current in the heavy-quark limit. It needs a current with a derivative.')]),
 ('Charmed-strange mesons', [('Ds', 431, 'Dₛ⁺', '0⁻', 'c s̄', 'csP', ''), ('Dsst', 433, 'Dₛ*⁺', '1⁻', 'c s̄', 'csV', ''), ('Ds0', 10431, 'Dₛ₀*(2317)⁺', '0⁺', 'c s̄', 'csS', ''), ('Ds1', 20433, 'Dₛ₁(2460)⁺', '1⁺', 'c s̄', 'csA', ''),
   ('Ds1n', 10433, 'Dₛ₁(2536)⁺', '1⁺', 'c s̄', None, 'The narrow 1⁺ state belongs to the j = 3/2 doublet and needs a current with a derivative.')]),
 ('Bottom mesons', [('B', 511, 'B⁰', '0⁻', 'd b̄', 'buP', ''), ('Bst', 513, 'B*', '1⁻', 'q b̄', 'buV', ''), ('B0st', None, 'B₀* (not observed)', '0⁺', 'q b̄', 'buS', ''), ('B1', None, 'B₁, j = 1/2 (not observed)', '1⁺', 'q b̄', 'buA', '')]),
 ('Bottom-strange mesons', [('Bs', 531, 'Bₛ⁰', '0⁻', 's b̄', 'bsP', ''), ('Bsst', 533, 'Bₛ*', '1⁻', 's b̄', 'bsV', ''), ('Bs0', None, 'Bₛ₀* (not observed)', '0⁺', 's b̄', 'bsS', ''), ('Bs1', None, 'Bₛ₁, j = 1/2 (not observed)', '1⁺', 's b̄', 'bsA', '')]),
 ('Bottom-charm mesons', [('Bc', 541, 'B_c⁺', '0⁻', 'c b̄', 'bcP', ''), ('Bcst', None, 'B_c* (not observed)', '1⁻', 'c b̄', 'bcV', ''), ('Bc0', None, 'B_c0* (not observed)', '0⁺', 'c b̄', 'bcS', ''), ('Bc1', None, 'B_c1 (not observed)', '1⁺', 'c b̄', 'bcA', '')]),
 ('Charmonium', [('etac', 441, 'η_c(1S)', '0⁻⁺', 'c c̄', 'ccP', ''), ('Jpsi', 443, 'J/ψ(1S)', '1⁻⁻', 'c c̄', 'ccV', ''), ('chic0', 10441, 'χ_c0(1P)', '0⁺⁺', 'c c̄', 'ccS', ''), ('chic1', 20443, 'χ_c1(1P)', '1⁺⁺', 'c c̄', 'ccA', ''),
   ('hc', 10443, 'h_c(1P)', '1⁺⁻', 'c c̄', None, 'Needs a tensor current or one with a derivative.'), ('chic2', 445, 'χ_c2(1P)', '2⁺⁺', 'c c̄', None, 'Needs a spin-2 current with a derivative.'), ('psi2S', 100443, 'ψ(2S)', '1⁻⁻', 'c c̄', None, 'Radial excitations need a two-resonance hadronic side.')]),
 ('Bottomonium', [('etab', 551, 'η_b(1S)', '0⁻⁺', 'b b̄', 'bbP', ''), ('Ups', 553, 'Υ(1S)', '1⁻⁻', 'b b̄', 'bbV', ''), ('chib0', 10551, 'χ_b0(1P)', '0⁺⁺', 'b b̄', 'bbS', ''), ('chib1', 20553, 'χ_b1(1P)', '1⁺⁺', 'b b̄', 'bbA', ''),
   ('chib2', 555, 'χ_b2(1P)', '2⁺⁺', 'b b̄', None, 'Needs a spin-2 current with a derivative.')]),
 ('Light mesons (planned)', [('pi', 211, 'π⁺', '0⁻', 'u d̄', None, 'Light-quark correlators are planned.'), ('K', 321, 'K⁺', '0⁻', 'u s̄', None, 'Light-quark correlators are planned.'), ('rho', 113, 'ρ(770)⁰', '1⁻⁻', 'q q̄', None, 'Light-quark correlators are planned.'), ('Kst', 313, 'K*(892)⁰', '1⁻', 'd s̄', None, 'Light-quark correlators are planned.'), ('phi', 333, 'φ(1020)', '1⁻⁻', 's s̄', None, 'Light-quark correlators are planned.')]),
 ('Baryons (planned)', [('p', 2212, 'p', '1/2⁺', 'u u d', None, 'Baryon currents are planned.'), ('Lam', 3122, 'Λ', '1/2⁺', 'u d s', None, 'Baryon currents are planned.'), ('Lc', 4122, 'Λ_c⁺', '1/2⁺', 'u d c', None, 'Baryon currents are planned.'), ('Lb', 5122, 'Λ_b⁰', '1/2⁺', 'u d b', None, 'Baryon currents are planned.')])]
out = {'edition': str(api.edition), 'groups': []}
for g, L in F:
    rows = []
    for i, mc, lab, jp, qc, ch, note in L:
        m = e = None
        if mc:
            p = api.get_particle_by_mcid(mc); m, e = p.mass, p.mass_error
            n = 5 if (e or 1) > 1e-5 else 7
        rows.append(dict(id=i, label=lab, jp=jp, qc=qc, ch=ch, note=note, mass=round(m, 6) if m else None, err=float('%.2g' % e) if e else None))
    out['groups'].append(dict(name=g, states=rows))
q = {n: api.get_particle_by_mcid(i).mass if False else [x for x in api.get_particle_by_mcid(i).masses()][0].best_summary() for n, i in (('b', 5), ('c', 4), ('s', 3))}
out['quarks'] = {n: [v.value, v.error, v.units] for n, v in q.items()}
pathlib.Path(__file__).with_name('states.json').write_text(json.dumps(out, ensure_ascii=False, indent=1)); print(out['edition'], out['quarks'], sum(len(g['states']) for g in out['groups']))
