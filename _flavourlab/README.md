# Flavour Lab: source

A toy LHC flavour-physics simulator, served at `/play/` on the site. The folder name starts with `_`, so Quarto ignores it; only the built `play/index.html` is published.

## Files

```
build_data.py        PDG data -> data.json (pip install pdg; works offline, PDG 2026 edition)
data.json            31 particles, 36 decays, each with its PDG identifier
src/engine.js        physics: rule engine, phase space, production, toy detectors, simulation
src/ui.js            missions, sandbox, event displays, histograms, analysis panels
src/template.html    page layout and styles; build.py inlines data + engine + ui into it
build.py             writes ../play/index.html (one self-contained file)
test/engine.test.js  physics checks (run in CI before every deploy)
```

## Rebuild after a change

```bash
node _flavourlab/test/engine.test.js      # physics checks
python _flavourlab/build.py               # writes play/index.html
quarto preview                            # then open /play/
```

To refresh the particle data for a new PDG edition: `pip install -U pdg`, then `python _flavourlab/build_data.py` from inside `_flavourlab/`, then rebuild.

## What is real and what is a toy

- **Real:** PDG masses, lifetimes, J^PC and branching fractions; charge, baryon and lepton numbers, family lepton numbers, energy threshold, colour, spin-½ count, Landau–Yang and C parity; exact relativistic n-body phase space; LHCb b-hadron fractions (PRD 100 (2019) 031102); σ(bb̄) in 2<η<5 (PRL 118 (2017) 052002).
- **Heuristic:** the "leading quark-level process" label and CKM power in the sandbox.
- **Toy, labelled in the game:** production spectra shapes; detector thresholds, efficiencies, PID and triggers (resolutions use quoted LHCb/CMS numbers); backgrounds. The B_s→μμ background level is set so that 9 fb⁻¹ at LHCb gives about the 14% statistical precision of LHCb's 2021 measurement.

## Adding things

- **A particle:** add it to `PARTICLES` in `build_data.py` (MC ID, display HTML, quark content), rerun it, and add the antiparticle name in `ANTI_NAME`/`ANTI_HTML` in `engine.js`.
- **A decay:** add `(parent, daughters, exact PDG description)` to `DECAYS` in `build_data.py`. The description must match the PDG database string exactly; the script stops if it doesn't.
- **A mission:** copy one `M({...})` block in `ui.js`. Each mission has `newAcc`, `objectives`, `notes` (KaTeX), `collide(n)` and `panel(el)`.

## Roadmap ideas

1. Angular distributions and form factors for B → K*μμ (link to the notes on form factors), with q² binning.
2. B_s mixing and time-dependent CP violation in B_s → J/ψφ.
3. ALICE: J/ψ suppression in heavy-ion collisions (QGP).
4. Higgs at CMS/ATLAS: H → γγ and H → ZZ* → 4ℓ on a falling background.
5. Belle II: B → Kνν̄ with a reconstructed tag B.
6. Matrix-element weights instead of pure phase space; final-state radiation.
