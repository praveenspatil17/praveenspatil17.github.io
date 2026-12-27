# How the O(alpha_s) inputs were checked

These scripts are not needed to build the site. They need numpy, sympy and mpmath.

| Script | What it does |
|---|---|
| `genmass.py` | O(alpha_s) spectral functions for any two quark masses: one-loop vertex, self-energies, soft and hard gluon emission. Prints the comparison with the known equal-mass and massless results. |
| `mktables.py`, `mkstrange.py` | Tabulate `genmass.py` for quarkonium, B_c and strange quarks. The results are stored in `sumrulelab/nlo_tables.json` (the equal-mass scalar table is shifted by -3 to the current m Qbar Q). |
| `forms.py` | The closed O(alpha_s) forms for a massless light quark: pole-mass against MSbar form, and exact limits. |
| `vp_diff.py` | Vector minus pseudoscalar O(alpha_s) term from Feynman diagrams, compared with the closed forms. |
| `qq_oneloop.py`, `cmp_qq.py` | O(alpha_s) Wilson coefficient of the quark condensate from one-loop diagrams in D dimensions, compared with the closed forms. |
| `hh.py` | Equal-mass functions against known quarkonium moments; gluon-condensate moments from the engine. |
