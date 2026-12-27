import html, re
from dataclasses import dataclass
@dataclass
class Step:
    key: str; title: str; latex: str; status: str   # derived | input | assumption
def show(steps, key=None):
    for st in steps:
        if key in (None, st.key): print(f"[{st.key}] {st.title}  <{st.status}>\n{st.latex}\n")
PRE = r"""\documentclass[11pt,a4paper]{article}
\usepackage{amsmath,amssymb,slashed,booktabs,xcolor,geometry}
\geometry{margin=2.4cm}\allowdisplaybreaks
\newcommand{\qq}{\langle\bar qq\rangle}
\newcommand{\GG}{\left\langle\tfrac{\alpha_s}{\pi}G^2\right\rangle}
\newcommand{\qGq}{\langle\bar q g_s\sigma Gq\rangle}
\newcommand{\status}[1]{\hfill{\normalfont\small\textcolor{gray}{[#1]}}}
\begin{document}
"""
_MACRO = [(r'\\qGq(?![A-Za-z])', r'\\langle\\bar q g_s\\sigma G q\\rangle '), (r'\\qq(?![A-Za-z])', r'\\langle\\bar q q\\rangle '),
          (r'\\GG(?![A-Za-z])', r'\\left\\langle\\tfrac{\\alpha_s}{\\pi}G^2\\right\\rangle '), (r'\\slashed\s*([a-zA-Z])', r'{\\not \1}')]
def to_html(latex):
    """Step text as HTML for MathJax: $..$ -> \\(..\\), numbered environments -> \\[..\\], own macros expanded."""
    for a, b in _MACRO: latex = re.sub(a, b, latex)
    latex = latex.replace(r'\nonumber', '')
    latex = html.escape(latex, quote=False)
    out = []
    for i, part in enumerate(re.split(r'(\\begin\{(?:equation|align)\}.*?\\end\{(?:equation|align)\})', latex, flags=re.S)):
        if i % 2:
            env, body = re.match(r'\\begin\{(\w+)\}(.*)\\end', part, re.S).groups()
            body = body.strip()
            out.append('<div class="eq">\\[' + (body if env == 'equation' else '\\begin{aligned}' + body + '\\end{aligned}') + '\\]</div>')
        elif part.strip():
            out.append('<p>' + re.sub(r'\$(.+?)\$', r'\\(\1\\)', part.strip().replace('---', '—')) + '</p>')
    return ''.join(out)
def document(title, steps):
    body = "".join(f"\\section{{{s.title}\\status{{{s.status}}}}}\n{s.latex}\n\n" for s in steps)
    return PRE + f"\\begin{{center}}\\Large\\bfseries {title}\\end{{center}}\n" + body + "\\end{document}\n"
