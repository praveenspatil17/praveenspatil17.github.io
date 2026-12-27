"""Checks for the sumrulelab package and the generated page data. Run with:  python -m pytest tests/"""
import importlib.util
import json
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
from sumrulelab import PionLCSR, TwoPoint  # noqa: E402
from sumrulelab.engine import B, M, Ms, g, np1, s, slash  # noqa: E402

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
    assert mod.main() == (ROOT / "assets/js/sumrules-data.js").read_text(encoding="utf-8"), "run: python _sumrules/build.py"


@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_page_numerics_match_python():
    pts = [("P", 4.18, 35.6, 5.0, 5.279), ("V", 4.18, 35.6, 5.0, 5.325), ("S", 4.18, 39.0, 7.0, None), ("A", 1.27, 8.0, 3.0, None), ("P", 1.27, 6.0, 2.0, 1.867)]
    arg = [dict(c=c, MQ=a, s0=b, M2=d, MH=e, qq=-0.0206, GG=0.012, m02=0.8) for c, a, b, d, e in pts]
    lc = dict(mb=4.18, mB=5.279, fB=0.1894, fpi=0.1302, s0=35.75, M2=16.0, a2=0.16, a4=0.04)
    code = ("const m=require(process.argv[1]);const a=JSON.parse(process.argv[2]),l=JSON.parse(process.argv[3]);"
            "console.log(JSON.stringify([a.map(v=>m.twoPoint(v.c,v)),[0,5,10].map(q=>m.fplus(l,q))]))")
    out = subprocess.run(["node", "-e", code, str(ROOT / "assets/js/sumrules.js"), json.dumps(arg), json.dumps(lc)], capture_output=True, text=True, check=True)
    two, lcsr = json.loads(out.stdout)
    for (c, a, b, d, e), j in zip(pts, two):
        n = T[c].numerics(a, b, d, -0.0206, 0.012, 0.8, MH=e)
        assert abs(j["f_H"] / float(n["f_H"]) - 1) < 1e-9 and abs(j["M_H"] / float(n["M_H"]) - 1) < 1e-9
        assert abs(j["pole"] - float(n["pole_fraction"])) < 1e-6
        assert all(abs(j["share"][k] - float(v)) < 1e-9 for k, v in n["share"].items())
    for q2, j in zip((0, 5, 10), lcsr):
        assert abs(j / float(PionLCSR(0.16, 0.04).fplus(q2, **{k: v for k, v in lc.items() if k not in ("a2", "a4")})) - 1) < 1e-9
