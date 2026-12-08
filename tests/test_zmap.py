"""Analytic checks for assets/py/zmap.py. Run with:  python -m pytest tests/  (or python tests/test_zmap.py)"""
import json
import math
import pathlib
import random
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "assets" / "py"))
from zmap import compute, compute_json, t0_opt, z_of_t  # noqa: E402

MB, MD = 5.280, 1.867  # rounded, illustration only
TP, TM = (MB + MD) ** 2, (MB - MD) ** 2


def test_z_vanishes_at_t0():
    for t0 in (0.0, TM, t0_opt(TP, TM), 0.5 * TP):
        assert z_of_t(t0, TP, t0) == 0.0


def test_threshold_maps_to_minus_one():
    for t0 in (0.0, TM, t0_opt(TP, TM)):
        assert abs(z_of_t(TP * (1 - 1e-12), TP, t0) + 1.0) < 1e-5


def test_monotonic_decreasing_below_threshold():
    ts = [-50 + k * (TP - 1e-9 + 50) / 2000 for k in range(2001)]
    zs = [z_of_t(t, TP, TM) for t in ts]
    assert all(b < a for a, b in zip(zs, zs[1:]))
    assert all(-1 < z < 1 for z in zs)


def test_t0_opt_is_symmetric_and_minimax():
    t0 = t0_opt(TP, TM)
    z0, ztm = z_of_t(0.0, TP, t0), z_of_t(TM, TP, t0)
    assert abs(z0 + ztm) < 1e-14
    best = max(abs(z0), abs(ztm))
    for k in range(1, 400):  # any other t0 in [0, t_-] does worse
        s = TM * k / 400
        if abs(s - t0) > 1e-6:
            assert max(abs(z_of_t(0.0, TP, s)), abs(z_of_t(TM, TP, s))) > best


def test_w_form_for_t0_equal_tminus():
    for t in (0.0, 0.3 * TM, 0.9 * TM, TM):
        w = (MB**2 + MD**2 - t) / (2 * MB * MD)
        zw = (math.sqrt(w + 1) - math.sqrt(2)) / (math.sqrt(w + 1) + math.sqrt(2))
        assert abs(z_of_t(t, TP, TM) - zw) < 1e-14


def test_blaschke_identity():
    rng = random.Random(1)
    for _ in range(200):
        t0 = rng.uniform(-20, TP - 1)
        tpole = rng.uniform(TM, TP - 0.5)
        t = rng.uniform(-20, TP - 0.5)
        z, zp = z_of_t(t, TP, t0), z_of_t(tpole, TP, t0)
        assert abs(z_of_t(t, TP, tpole) - (z - zp) / (1 - z * zp)) < 1e-12


def test_compute_json_roundtrip_and_errors():
    out = json.loads(compute_json(json.dumps({"mB": MB, "mM": MD, "tp": None, "t0mode": "opt", "poles": [6.3, 7.5]})))
    assert out["ok"] and abs(out["z0"] + out["ztm"]) < 1e-14
    assert out["poles"][0]["z"] < 0 and out["poles"][1]["z"] is None  # 7.5^2 > t_+
    bad = json.loads(compute_json(json.dumps({"mB": 1.0, "mM": 2.0})))
    assert not bad["ok"]


def test_zmax_at_endpoints():
    r = compute(MB, MD, t0_mode="zero")
    assert abs(r["zmax"] - max(abs(z) for z in r["segment"])) < 1e-15


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok ", name)
