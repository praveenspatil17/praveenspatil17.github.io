# Personal research site: tools + notes

Quarto website with two linked halves:

- **Tools** (`tools/`): FFX, the Form-Factor Explorer (working name). Four modules: A library, B converter, C unitarity checker, D playground. Module C contains a working prototype (the conformal map), computed in Python in the browser via Pyodide.
- **Notes** (`notes/posts/`): a technical blog. Each note declares which tool it documents (`tool:` field), and the tool page lists it automatically under *Companion notes*.

## Layout

```
_quarto.yml               site config: navbar, footer, theme, announcement bar
_variables.yml            names, links, suite name: use {{< var ... >}} in pages
references.bib            BibTeX (verified entries only)
index.qmd                 home page (hero + conformal-map emblem + latest notes)
about.qmd, research.qmd   placeholders to fill
tools/                    hub + one page per module
notes/index.qmd           blog listing (categories, search, RSS at notes/index.xml)
notes/posts/<slug>/index.qmd   one folder per note
notes/posts/_metadata.yml shared note options (author, toc, citation box, giscus)
_templates/new-note.qmd   copy this to start a note (folders starting with _ are not rendered)
assets/css/               light.scss, dark.scss (colours, fonts), site.css (layout)
assets/py/zmap.py         physics of the prototype (seed of the future package)
assets/js/zmap.js         widget: loads Pyodide, runs zmap.py, draws the SVG
tests/test_zmap.py        analytic checks, run in CI before every deploy
sumrulelab/               QCD sum-rule package behind tools/sumrules and tools/lcsr (see sumrulelab/README.md)
_sumrules/build.py        writes assets/js/sumrules-data.js and examples/*.tex from the package and the JSON files
_sumrules/lattice.json    lattice, FLAG and published sum-rule results: edit this to add or update a value
_sumrules/pdg_states.py   writes states.json, the meson list with PDG masses (needs pip install pdg)
_sumrules/verify/         independent checks of the O(alpha_s) terms
assets/js/srcore.js       numerics in the browser; srui.js shared interface; sumrules.js and lcsr.js the two pages
examples/                 generated derivations (PDF, LaTeX) and SumRuleLab.wl, the Mathematica file
tests/test_sumrulelab.py  sum-rule checks, run in CI before every deploy
.github/workflows/publish.yml   build + deploy to GitHub Pages
```

## Local preview

```bash
# install Quarto (https://quarto.org/docs/get-started/) or: pip install quarto-cli
quarto preview            # live-reloading local server
python -m pytest tests/   # physics checks
```

The Pyodide widget needs the page to be served over http(s) (it fetches `assets/py/zmap.py`), so use `quarto preview` rather than opening the HTML file directly. Until Pyodide loads, or if it can't, the widget uses a JavaScript reference implementation of the same formulas. The status dot turns green once Python is computing.

## Sum rules (modules E and F, tools/sumrules and tools/lcsr)

Everything on the pages is generated from `sumrulelab/` and the JSON files in `_sumrules/`. After editing any of them, run `python _sumrules/build.py` (needs `sympy` and `mpmath`) and commit the updated `assets/js/sumrules-data.js`; a test fails if it is out of date. To add a lattice result, add one line to `_sumrules/lattice.json` and rebuild.

## Flavour Lab (the game at /play/)

A toy LHC flavour-physics simulator: four missions (confinement, the J/ψ peak, the B⁺ lifetime, discovering B_s → μμ) and a sandbox that checks any decay against the conservation laws. Source and tests are in `_flavourlab/` (ignored by Quarto); the built page is `play/index.html`. After editing the source, run `python _flavourlab/build.py` and commit both. CI runs `node _flavourlab/test/engine.test.js` before every deploy. Details are in `_flavourlab/README.md`.

## Home page: where things live

- `index.qmd` holds the whole home page. Each part is marked with a comment banner:
  - **HERO**: the name is the page `title:`; the position line reads `person.position` and `person.affiliation` from `_variables.yml`; edit the one-paragraph summary directly.
  - **RESEARCH AT A GLANCE**: one `::: {.paper}` block per paper (figure, kicker, title, result, authors, links). To add a paper, copy a whole block.
  - **ALSO HERE / LATEST NOTES**: Tools and Notes cards, then the three newest notes (automatic).
- The three figures are inline SVG generated from the numbers in the papers by `_templates/mkfigs.py`. To change a figure, edit `_templates/mkfigs.py` (or the text in `_templates/home.template.qmd`) and regenerate:
  `python _templates/mkfigs.py _templates/home.template.qmd index.qmd`
  (Small text edits can also be made directly in `index.qmd`; they are lost if you regenerate later.)
- Figure colours and sizes: the "Paper figures" block at the end of `assets/css/site.css`.
- Full paper list: `research.qmd`. Positions and education: `about.qmd`. INSPIRE, ORCID, arXiv and GitHub links: `_variables.yml`.

## Writing a note

1. `cp -r _templates/new-note.qmd notes/posts/my-slug/index.qmd` (create the folder first).
2. Edit `title`, `date`, `categories`, `description`, and `tool:` (`library`, `converter`, `unitarity` or `playground`).
3. Maths is LaTeX (`$...$`, `$$...$$`); citations are `[@key]` with keys from `references.bib`.
4. Add a link to the note in the module's card on `tools/index.qmd` (that hub page is hand-written). For the first playground note, also add the listing block to `tools/playground.qmd` (see the note on that page).
5. For executable Python cells, render locally once and commit `_freeze/`, so CI does not need your environment.

## Deploy

**GitHub Pages (recommended to start).**
1. Create a repository, push this folder to `main`.
2. Repository settings, Pages, set Source to **GitHub Actions**.
3. Every push to `main` runs the tests, renders and deploys.
4. Set `site-url` in `_quarto.yml` to the final URL (needed for RSS, citation boxes and social cards).

**HepForge (for the tool, later).** After registering a project, render locally and copy `_site/` to the project's web directory, e.g. `rsync -av --delete _site/ USER@login.hepforge.org:/hepforge/home/PROJECT/public_html/` (check the exact path in your HepForge account).

**Custom domain.** Add a `CNAME` file containing the domain to the project root, list it under `project: resources:` in `_quarto.yml`, and point the domain's DNS at GitHub Pages.

## Placeholders to replace

- [ ] `_variables.yml`: affiliation, email, INSPIRE / ORCID / arXiv / GitHub links, CV path
- [ ] `_quarto.yml`: `site-url`, `repo-url`, GitHub link in the navbar, footer
- [ ] `about.qmd`: short bio
- [ ] `research.qmd`: selected papers, talks
- [ ] `notes/posts/_metadata.yml`: giscus comments (after enabling Discussions on the repo)
- [ ] Suite name `FFX` (working name): `_variables.yml` and the subtitle in `tools/index.qmd`
- [ ] Remove the announcement bar in `_quarto.yml` when the first real content is live

## Design

- Type: STIX Two Text (reading, matches TeX maths), IBM Plex Sans (UI, headings), IBM Plex Mono (code), loaded from Google Fonts. Self-host them if you need to avoid third-party requests.
- Colour: white / near-black, cobalt accent for links and the physical region, magenta only for poles. The dark theme follows the OS setting and has a toggle.
- Emblem: the cut t-plane mapped onto the unit z-disk (schematic), on the home page.

## Licences (suggested)

Text CC BY 4.0, code MIT (as stated in the footer). Add a `LICENSE` file if you keep these. `assets/csl/american-physics-society.csl` is from the CSL styles repository (CC BY-SA 3.0).
