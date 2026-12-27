"""Checks for the sumrulelab package and the generated page data. Run with:  python -m pytest tests/"""
import importlib.util
import json
import math
import pathlib
import shutil
import subprocess
import sys

import pytest

sys.dont_write_bytecode = True
sp = pytest.importorskip("sympy")
pytest.importorskip("mpmath")
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sumrulelab import LCSR, Channel, TwoPoint  # noqa: E402
from sumrulelab.channels import Running, fnlo, integrate, rho0  # noqa: E402
from sumrulelab.engine import B, M, Ms, g, ms, np1, s, slash  # noqa: E402

T = {c: TwoPoint(c) for c in "PSVA"}
E = sp.exp(-Ms**2 / B)


def zero(e):
    return sp.simplify(e) == 0


def test_literature_expressions():
    assert zero(T["P"].rho0 - 3 * Ms**2 * (s - Ms**2) ** 2 / (8 * sp.pi**2 * s))
    assert zero(T["V"].rho0 - (s - Ms**2) ** 2 * (2 + Ms**2 / s) / (8 * sp.pi**2 * s))
    assert zero(T["P"].C_qq0 + Ms * E) and zero(T["V"].C_qq0 + Ms * E)
    assert zero(T["P"].C_mix + Ms * E / (2 * B) * (1 - Ms**2 / (2 * B)))
    assert zero(T["V"].C_mix - Ms**3 * E / (4 * B**2))


@pytest.mark.parametrize("a,b", ["PS", "VA"])
def test_chirality(a, b):
    assert zero(T[a].rho0 - T[b].rho0) and T[a].C_GG == T[b].C_GG
    assert zero(T[a].C_qq0 + T[b].C_qq0) and zero(T[a].C_mix + T[b].C_mix)


def test_heavy_quark_spin_symmetry():
    w, lam = sp.symbols("w L", positive=True)
    rho = (T["P"].rho0 / Ms**2 - T["V"].rho0).subs(s, Ms**2 + 2 * Ms * w)
    mix = ((T["P"].C_mix - T["V"].C_mix) / E / Ms).subs(B, 2 * Ms * lam)
    assert zero(sp.limit(rho, Ms, sp.oo)) and zero(sp.limit(mix, Ms, sp.oo))


def test_lcsr_trace():
    assert (g("n_") * slash(M, [("k", 1)]) * g("5", "p", "5")).trace() == -4 * M * np1


def test_page_data_is_up_to_date():
    spec = importlib.util.spec_from_file_location("srbuild", ROOT / "_sumrules/build.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.main()[0] == (ROOT / "assets/js/sumrules-data.js").read_text(encoding="utf-8"), "run: python _sumrules/build.py"


def test_leading_order_matches_engine():
    for J in "PSVA":
        f = sp.lambdify((s, Ms, ms), T[J].rho)
        for a, b, x in ((4.5, 0.1, 1.3), (1.3, 1.1, 2.0), (4.5, 1.0, 1.1)):
            q = (a + b) ** 2 * x
            assert abs(rho0(J, q, a, b) / f(q, a, b) - 1) < 1e-12


def test_nlo_limits():
    assert abs(4 / 3 * fnlo("V", 1e9, 1.0, 0) - 1) < 1e-5                       # massless vector correlator: 1 + alpha_s/pi
    x = 1 - 1e-5
    assert abs(fnlo("V", 1 / x, 1.0, 0) - fnlo("P", 1 / x, 1.0, 0) + 1) < 1e-3  # heavy-quark limit
    for J, c in (("V", 4), ("P", 3)):                                           # threshold: pi^2/(2v) - c
        v = 0.03
        assert abs(fnlo(J, 4 / (1 - v * v), 1.0, 1.0) - (math.pi**2 / 2 / v - c)) < 0.4


def test_running():
    assert abs(Running(0.118, 4.186).at(1.5)[0] - 0.3502) < 5e-4 and abs(Running(0.118, 4.186).mass(4.186, 4.186, 3.0) - 4.481) < 2e-3


def test_published_nlo_values():
    for Q, J, s0, M2, mu, mh, ref in (("c", "P", 5.6, 2.0, 1.5, 1.867, 0.1907), ("c", "V", 6.2, 2.0, 1.5, 2.009, 0.2473), ("b", "P", 33.9, 5.5, 3.0, 5.279, 0.2010), ("b", "V", 34.1, 5.5, 3.0, 5.325, 0.2140)):
        assert abs(Channel(Q, "u", J, cbrt=0.286).point(s0, M2, mu, mh)["f"] / ref - 1) < 0.01  # arXiv:2011.11275


def test_lcsr_ope_form():
    m, q2, b, mu = 4.5, 3.0, 14.0, 2.5
    e = lambda u: math.exp(-(m * m - (1 - u) * q2) / u / b)
    ps, d = (lambda u: 6 * u * (1 - u)), (lambda u: 6 * (1 - 2 * u))
    I = lambda f: sum(integrate(f, x, y) for x, y in ((1e-9, 0.2), (0.2, 0.6), (0.6, 1)))
    lhs = I(lambda u: e(u) * (ps(u) / u + mu / m * (1 + ps(u) / 3 / u + (m * m + q2) / 6 * ps(u) / (u * u * b))))
    rhs = I(lambda u: e(u) * (ps(u) / u + mu / m * (1 + ps(u) / 3 / u - (m * m + q2) / (m * m - q2) / 6 * d(u))))
    assert abs(lhs / rhs - 1) < 1e-10
    r = LCSR("B->pi").ff(0.0)
    assert abs(r["fp"] - r["f0"]) < 1e-14


@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_page_numerics_match_python():
    pts = [("cuP", 1.8697, 2.0, 1.5), ("csV", 2.1122, 2.0, 1.5), ("cuA", 2.412, 2.5, 1.5), ("bsP", 5.3669, 5.5, 3.0), ("bcP", 6.2745, 8.0, 3.0), ("ccV", 3.0969, 3.5, 1.5), ("bbS", 9.8594, 22.0, 4.2)]
    code = ("const S=require(process.argv[1]),D=require(process.argv[2]).SUMRULES_DATA;const a=JSON.parse(process.argv[3]);"
            "console.log(JSON.stringify([a.map(([c,m,M,u])=>{const x=new S.Channel(c).result(m,M,u);return [x.f,x.s0,x.pole]}),"
            "Object.fromEntries(Object.entries(D.lc.proc).map(([k,c])=>[k,new S.LCSR(c,D.lc.lcda[c.P],{...D.def,mud:0.00345},D.lc.fH[c.H]).ff(0.3)]))]))")
    out = subprocess.run(["node", "-e", code, str(ROOT / "assets/js/srcore.js"), str(ROOT / "assets/js/sumrules-data.js"), json.dumps(pts)], capture_output=True, text=True, check=True)
    two, lc = json.loads(out.stdout)
    for (c, mh, M2, mu), j in zip(pts, two):
        r = Channel(*c).result(mh, M2, mu)
        assert abs(j[0] / r["f"] - 1) < 1e-6 and abs(j[1] / r["s0"] - 1) < 1e-6 and abs(j[2] / r["pole"] - 1) < 1e-6
    for k, v in lc.items():
        assert all(abs(v[f] / x - 1) < 1e-9 for f, x in LCSR(k).ff(0.3).items())
