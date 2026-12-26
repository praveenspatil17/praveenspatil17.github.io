"""Assemble the single-file game into ../play/index.html (served at /play/ on the site).

    python _flavourlab/build.py

Inputs: src/template.html, data.json (from build_data.py), results.toml (Recent results),
src/engine.js, src/ui.js, src/results.js. Needs Python 3.11+ (tomllib).
"""
import json
import pathlib
import tomllib

here = pathlib.Path(__file__).parent
t = (here / "src/template.html").read_text()
data = json.loads((here / "data.json").read_text())
blob = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")  # keep "</" out of the inline script
engine = (here / "src/engine.js").read_text().replace('if (typeof module !== "undefined") module.exports = FL;', "")
ui = (here / "src/ui.js").read_text()
res = tomllib.loads((here / "results.toml").read_text())
need = ("id", "arxiv", "date", "venue", "title", "short", "authors", "people", "topics", "hook", "key", "points", "source", "figs")
for p in res["papers"]:
    missing = [k for k in need if k not in p]
    if missing:
        raise SystemExit(f"results.toml: paper {p.get('id', '?')} lacks {missing}")
rblob = json.dumps(res, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
rjs = (here / "src/results.js").read_text()
out = (t.replace("%%DATA%%", blob).replace("%%RESULTS%%", rblob)
        .replace("/*%%ENGINE%%*/", engine).replace("/*%%UI%%*/", ui).replace("/*%%RESULTS_JS%%*/", rjs))
dest = here.parent / "play" / "index.html"
dest.parent.mkdir(exist_ok=True)
dest.write_text(out)
print(dest, len(out) // 1024, "KB")
