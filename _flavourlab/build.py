"""Assemble the single-file game into ../play/index.html (served at /play/ on the site).

    python _flavourlab/build.py

Inputs: src/template.html, data.json (from build_data.py), src/engine.js, src/ui.js.
"""
import json
import pathlib

here = pathlib.Path(__file__).parent
t = (here / "src/template.html").read_text()
data = json.loads((here / "data.json").read_text())
blob = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")  # keep "</" out of the inline script
engine = (here / "src/engine.js").read_text().replace('if (typeof module !== "undefined") module.exports = FL;', "")
ui = (here / "src/ui.js").read_text()
out = t.replace("%%DATA%%", blob).replace("/*%%ENGINE%%*/", engine).replace("/*%%UI%%*/", ui)
dest = here.parent / "play" / "index.html"
dest.parent.mkdir(exist_ok=True)
dest.write_text(out)
print(dest, len(out) // 1024, "KB")
