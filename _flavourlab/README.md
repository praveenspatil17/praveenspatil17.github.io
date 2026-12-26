# Flavour Lab: source

A toy LHC flavour-physics simulator, served at `/play/` on the site. The folder name starts with `_`, so Quarto ignores it; only the built `play/index.html` is published.

## Files

```
build_data.py        PDG data -> data.json (pip install pdg; works offline, PDG 2026 edition)
data.json            54 particles, ~1960 PDG decay modes (upper limits included), each with its PDG identifier
src/engine.js        physics: rule engine, phase space, production, toy detectors, simulation
src/ui.js            missions, sandbox (with the PDG decay browser), animated event replays, synthesised sound,
                     clip recording, histograms, analysis panels
results.toml         Recent results: one block per paper (card text, key number, figures, slides, Lab links), talks
src/results.js       Recent results view: card gallery, figures drawn from the numbers, slide decks, routing
src/template.html    page layout and styles; build.py inlines data + results + engine + ui into it
build.py             writes ../play/index.html (one self-contained file; Python 3.11+)
test/engine.test.js  physics checks (run in CI before every deploy)
test/results.test.js checks results.toml as built into play/index.html (ids, TeX delimiters, figures, Lab links)
```

## Rebuild after a change

```bash
node _flavourlab/test/engine.test.js      # physics checks
python _flavourlab/build.py               # writes play/index.html
node _flavourlab/test/results.test.js     # Recent results data checks
quarto preview                            # then open /play/
```

To refresh the particle data for a new PDG edition: `pip install -U pdg`, then `python _flavourlab/build_data.py` from inside `_flavourlab/`, then rebuild.

## What is real and what is a toy

- **Real:** PDG masses, lifetimes, J^PC and branching fractions; charge, baryon and lepton numbers, family lepton numbers, energy threshold, colour, spin-½ count, Landau–Yang and C parity; exact relativistic n-body phase space; LHCb b-hadron fractions (PRD 100 (2019) 031102); σ(bb̄) in 2<η<5 (PRL 118 (2017) 052002).
- **Heuristic:** the "leading quark-level process" label and CKM power in the sandbox.
- **Toy, labelled in the game:** production spectra shapes; detector thresholds, efficiencies, PID and triggers (resolutions use quoted LHCb/CMS numbers); backgrounds. The B_s→μμ background level is set so that 9 fb⁻¹ at LHCb gives about the 14% statistical precision of LHCb's 2021 measurement.

## Adding things

- **A particle:** add it to `PARTICLES` in `build_data.py` (MC ID, display HTML, quark content, antiparticle id and display), add its PDG decay-product spellings to `NAMES`, and rerun it. Its PDG decay modes are then imported automatically.
- **Decays:** imported automatically. `build_data.py` reads every PDG branching fraction for each parent, keeps the modes whose products all map onto game particles (via `NAMES`), skips sums, wildcards, "+ c.c." and qualified descriptions, applies ½ for K⁰ → K⁰S (flagged), and checks charge, baryon and lepton-family numbers (searches for forbidden modes are kept as upper limits). `FIXES` corrects PDG naming shortcuts; `DERIVED` adds isospin shares for K* and ρ. The engine test checks that no measured mode is judged forbidden by the rule engine.
- **A mission:** copy one `M({...})` block in `ui.js`. Each mission has `newAcc`, `objectives`, `notes` (KaTeX), `collide(n)` and `panel(el)`.

## Recent results

`/play/#results` shows the gallery; `/play/#results/2402.16737` opens a paper's slides (`/3` for slide 3), and `/play/#results/all/1` presents every paper in the current filter. In the slides: arrow keys or swipe, Esc to close, **Print / PDF** prints one 16:9 page per slide.

**Adding a paper:** copy a `[[papers]]` block in `results.toml`. TeX goes in `\( … \)` and needs no escaping inside `'…'` or `'''…'''` strings; slide bodies take HTML. Fields:

- `id`, `arxiv`, `doi` (optional), `date` (preprint date, sorts the cards), `venue`, `title`, `short` (slide header), `authors`, `people` (keys of `[people]`, bolded and used by the filter), `topics` (keys of `[topics]`), `featured` (optional: wide card shown first).
- Card: `hook` (motivation, one sentence), `key = { value, label }` (the headline number), `points` (2–4 key results), `source` (where the numbers come from: abstract, or which tables).
- `[papers.figs.main]` is the card figure; more figures can be named and used on slides with `fig = "name"`. Types: `interval` and `band` (value ± errors per row), `bars`, `limits` (`dir = ">"` viable from, `"<"` excluded up to), `q2` (q² map with PDG poles), `levels` (mass levels; `m` is MeV or a particle id), `loglog` (points), and the schematic `freeze` and `angles`. Row `kind` sets the colour: `exp` pink, `sm` blue, `np` green.
- `[[papers.slides]]`: `h`, `body`, optional `fig` and `layout = "full"`. A title slide is made automatically.
- `[[papers.lab]]`: `label`, `parent`, `ds` (game particle ids). This adds a "Simulate in the Lab" button; the test checks the mode exists in the PDG table and passes the rule engine.

Then `python _flavourlab/build.py` and `node _flavourlab/test/results.test.js`.

Every number on a card must come from the paper. Results that came later (for example Belle II 2023 on the B → Kνν̄ card) are labelled with their year.

## Replays and sound

A single event (Collide, or Simulate 1 in the sandbox) is replayed over 2.6 s: bunches cross, tracks grow and light the detector layers they cross, the trigger decides. Sounds are synthesised with Web Audio (no audio files). **Record clip** captures the replay with its sound as a WebM video where the browser allows `MediaRecorder` (not inside sandboxed previews). Reduced-motion users get the final picture without the animation.

## Roadmap ideas

1. Angular distributions and form factors for B → K*μμ (link to the notes on form factors), with q² binning.
2. B_s mixing and time-dependent CP violation in B_s → J/ψφ.
3. ALICE: J/ψ suppression in heavy-ion collisions (QGP).
4. Higgs at CMS/ATLAS: H → γγ and H → ZZ* → 4ℓ on a falling background.
5. Belle II: B → Kνν̄ with a reconstructed tag B.
6. Matrix-element weights instead of pure phase space; final-state radiation.
