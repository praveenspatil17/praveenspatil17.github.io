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
def document(title, steps):
    body = "".join(f"\\section{{{s.title}\\status{{{s.status}}}}}\n{s.latex}\n\n" for s in steps)
    return PRE + f"\\begin{{center}}\\Large\\bfseries {title}\\end{{center}}\n" + body + "\\end{document}\n"
