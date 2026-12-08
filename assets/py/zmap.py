"""Prototype for the unitarity module: the conformal map z(t; t_+, t_0).

Exact definitions (no approximations):

    t_pm            = (m_B +- m_M)^2
    z(t; t_+, t_0)  = (sqrt(t_+ - t) - sqrt(t_+ - t_0)) / (sqrt(t_+ - t) + sqrt(t_+ - t_0))
    t_0^opt         = t_+ (1 - sqrt(1 - t_-/t_+))          =>  z(0) = -z(t_-)

For real t < t_+ the map is real and strictly decreasing in t, z(t_0) = 0 and
z -> -1 as t -> t_+. The maximum of |z| on [0, t_-] therefore sits at an endpoint.

This file is executed in the browser by Pyodide (assets/js/zmap.js) and is the seed
of the future Python package. Keep it pure Python (no numpy) so that it runs on the
Pyodide core distribution without extra downloads.
"""
from __future__ import annotations

import json
import math
from typing import Iterable

__all__ = ["z_of_t", "t0_opt", "compute", "compute_json"]


def z_of_t(t: float, tp: float, t0: float) -> float:
    """Real conformal map, valid for t < t_+ and t_0 < t_+."""
    if not t < tp:
        raise ValueError("the real map needs t < t_+ (points on the cut map to |z| = 1)")
    if not t0 < tp:
        raise ValueError("t_0 must lie below t_+")
    a = math.sqrt(tp - t)
    b = math.sqrt(tp - t0)
    return (a - b) / (a + b)


def t0_opt(tp: float, tm: float) -> float:
    """t_0 that makes z(0) = -z(t_-), minimising max |z| on [0, t_-]."""
    return tp * (1.0 - math.sqrt(1.0 - tm / tp))


def compute(
    mB: float,
    mM: float,
    tp: float | None = None,
    t0_mode: str = "tm",
    t0: float | None = None,
    poles: Iterable[float] = (),
    n_samples: int = 41,
) -> dict:
    """Everything the widget displays, as plain JSON-serialisable data."""
    mB, mM = float(mB), float(mM)
    if not (mB > 0 and mM > 0 and mM < mB):
        raise ValueError("need 0 < m_M < m_B")
    tm = (mB - mM) ** 2
    tp = (mB + mM) ** 2 if tp is None else float(tp)
    if not tp > tm:
        raise ValueError("need t_+ > t_-")

    if t0_mode == "tm":
        t0v = tm
    elif t0_mode == "opt":
        t0v = t0_opt(tp, tm)
    elif t0_mode == "zero":
        t0v = 0.0
    elif t0_mode == "custom":
        if t0 is None:
            raise ValueError("custom t_0 needs a value")
        t0v = float(t0)
    else:
        raise ValueError(f"unknown t_0 choice: {t0_mode!r}")
    if not t0v < tp:
        raise ValueError("t_0 must lie below t_+")

    z0 = z_of_t(0.0, tp, t0v)
    ztm = z_of_t(tm, tp, t0v)
    zmax = max(abs(z0), abs(ztm))  # monotonic map: extremes at the endpoints

    segment = [
        z_of_t(tm * k / (n_samples - 1), tp, t0v) for k in range(n_samples)
    ]

    pole_rows = []
    for m in poles:
        m = float(m)
        tpole = m * m
        if tpole >= tp:
            pole_rows.append({"m": m, "t": tpole, "z": None, "note": "at or above t+ (on the cut)"})
            continue
        note = "inside the semileptonic region" if 0.0 <= tpole <= tm else ""
        pole_rows.append({"m": m, "t": tpole, "z": z_of_t(tpole, tp, t0v), "note": note})

    return {
        "tp": tp,
        "tm": tm,
        "t0": t0v,
        "z0": z0,
        "ztm": ztm,
        "zmax": zmax,
        "segment": segment,
        "poles": pole_rows,
    }


def compute_json(state_json: str) -> str:
    """JSON in, JSON out: the only entry point the browser calls."""
    s = json.loads(state_json)
    try:
        res = compute(
            s["mB"],
            s["mM"],
            tp=s.get("tp"),
            t0_mode=s.get("t0mode", "tm"),
            t0=s.get("t0"),
            poles=s.get("poles", []),
        )
        res["ok"] = True
    except (ValueError, TypeError, KeyError) as exc:
        res = {"ok": False, "error": str(exc)}
    return json.dumps(res)
