"""Generate the three paper schematics for the home page as inline SVG.

Numbers used (all from the papers or standard meson masses):
  * 2402.16737: lambda_Bs = 480 +- 92 MeV, exponential model phi_+(w) = w/w0^2 exp(-w/w0), w0 = lambda_Bs
  * 2502.08427: charm-loop LCSR at q^2 < 0, hadronic dispersion relation via phi, J/psi, psi(2S)
  * 2605.23759: SMEFT, b->s and s->d with mu mu and nu nu, flavour-universal vs U(3)^5, U(2)^5
Masses [GeV] (rounded PDG): m_phi 1.019461, m_J/psi 3.096900, m_psi(2S) 3.686097, m_D0 1.86484,
m_Bs 5.36693, m_mu 0.105658.
"""
import math
import sys


def f(x):
    return f"{x:.1f}"


# ---------------- (1) B_s LCDA, exponential model ----------------
def fig_lcda():
    x0, x1, yb, ytop = 44.0, 344.0, 150.0, 24.0
    wmax, phimax = 2.4, 1.0
    X = lambda w: x0 + w / wmax * (x1 - x0)
    Y = lambda p: yb - p / phimax * (yb - ytop)
    phi = lambda w, w0: w / w0**2 * math.exp(-w / w0)
    lam, dlam = 0.480, 0.092
    ws = [k * wmax / 240 for k in range(241)]
    w0s = [lam - dlam + k * 2 * dlam / 40 for k in range(41)]
    lo = [min(phi(w, a) for a in w0s) for w in ws]
    hi = [max(phi(w, a) for a in w0s) for w in ws]
    band = "M" + " L".join(f"{f(X(w))} {f(Y(p))}" for w, p in zip(ws, hi))
    band += " L" + " L".join(f"{f(X(w))} {f(Y(p))}" for w, p in reversed(list(zip(ws, lo)))) + " Z"
    cen = "M" + " L".join(f"{f(X(w))} {f(Y(phi(w, lam)))}" for w in ws)
    peak = phi(lam, lam)
    s = [
        '<svg viewBox="0 0 360 190" role="img" aria-label="B_s-meson light-cone distribution amplitude in the exponential model, with the band from lambda_Bs = 480 plus or minus 92 MeV">',
        f'<path class="band" d="{band}"/>',
        f'<path class="curve" d="{cen}"/>',
        f'<line class="guide" x1="{f(X(lam))}" y1="{f(yb)}" x2="{f(X(lam))}" y2="{f(Y(peak))}"/>',
        f'<line class="ax" x1="{x0}" y1="{yb}" x2="{x1}" y2="{yb}"/>',
        f'<line class="ax" x1="{x0}" y1="{ytop}" x2="{x0}" y2="{yb}"/>',
    ]
    for w in (0, 1, 2):
        s.append(f'<line class="ax" x1="{f(X(w))}" y1="{yb}" x2="{f(X(w))}" y2="{yb + 5}"/>')
        s.append(f'<text class="m" x="{f(X(w))}" y="{yb + 18}" text-anchor="middle">{w}</text>')
    s += [
        f'<text class="m" x="{x1}" y="182" text-anchor="end">ω [GeV]</text>',
        '<text class="m" x="50" y="16">φ₊(ω) [GeV⁻¹]</text>',
        '<text class="a" x="170" y="56">λ<tspan baseline-shift="sub" font-size="9">Bs</tspan> = 480 ± 92 MeV</text>',
        '<text class="m" x="170" y="72">exponential model</text>',
        '</svg>',
    ]
    return "\n".join(s)


# ---------------- (2) q^2 plane for B_s -> phi l l ----------------
def fig_q2():
    m_phi, m_jpsi, m_psi2s, m_d, m_bs, m_mu = 1.019461, 3.096900, 3.686097, 1.86484, 5.36693, 0.105658
    qlo, qhi, xa, xb, ya = -6.0, 22.0, 20.0, 340.0, 108.0
    X = lambda q: xa + (q - qlo) / (qhi - qlo) * (xb - xa)
    t_phi, t_jpsi, t_psi = m_phi**2, m_jpsi**2, m_psi2s**2
    t_dd = (2 * m_d) ** 2
    q2min, q2max = 4 * m_mu**2, (m_bs - m_phi) ** 2

    def cross(x, y, r=5):
        return f'<path class="pole" d="M{f(x - r)} {f(y - r)} L{f(x + r)} {f(y + r)} M{f(x + r)} {f(y - r)} L{f(x - r)} {f(y + r)}"/>'

    zig, x, up = [f"M{f(X(t_dd))} {f(ya)}"], X(t_dd), True
    while x + 8 <= xb:
        x += 8
        zig.append(f"L{f(x - 4)} {f(ya - 6 if up else ya + 6)} L{f(x)} {f(ya)}")
        up = not up
    s = [
        '<svg viewBox="0 0 360 190" role="img" aria-label="q-squared plane for B_s to phi l l: LCSR region at negative q-squared, poles of phi, J/psi and psi(2S), the D Dbar cut, and the decay region, linked by a hadronic dispersion relation">',
        f'<rect class="lcsr" x="{f(X(qlo))}" y="{ya - 12}" width="{f(X(0) - X(qlo))}" height="24" rx="3"/>',
        f'<line class="ax" x1="{xa}" y1="{ya}" x2="{f(X(t_dd))}" y2="{ya}"/>',
        f'<path class="cut" d="{" ".join(zig)}"/>',
        f'<circle class="dot" cx="{f(X(t_dd))}" cy="{ya}" r="2.6"/>',
        f'<line class="phys" x1="{f(X(q2min))}" y1="{ya + 16}" x2="{f(X(q2max))}" y2="{ya + 16}"/>',
        cross(X(t_phi), ya), cross(X(t_jpsi), ya), cross(X(t_psi), ya),
        f'<text class="p" x="{f(X(t_phi))}" y="{ya - 14}" text-anchor="middle">φ</text>',
        f'<text class="p" x="{f(X(t_jpsi))}" y="{ya - 14}" text-anchor="middle">J/ψ</text>',
        f'<text class="p" x="{f(X(t_psi))}" y="{ya - 14}" text-anchor="middle">ψ(2S)</text>',
        f'<text class="m" x="300" y="{ya - 14}" text-anchor="middle">DD̄ cut</text>',
        f'<text x="{f((X(qlo) + X(0)) / 2)}" y="{ya + 30}" text-anchor="middle">LCSR</text>',
        f'<text class="m" x="{f((X(qlo) + X(0)) / 2)}" y="{ya + 44}" text-anchor="middle">q² &lt; 0</text>',
        f'<text class="a" x="{f((X(q2min) + X(q2max)) / 2)}" y="{ya + 36}" text-anchor="middle">decay region</text>',
        f'<text class="m" x="352" y="{ya + 36}" text-anchor="end">q² [GeV²]</text>',
        '<path class="arc" d="M60 94 Q105 14 150 96"/>',
        '<path class="arc-head" d="M150 96 l-8.5 -3.5 M150 96 l-1.2 -9"/>',
        '<text x="105" y="40" text-anchor="middle">hadronic dispersion relation</text>',
        '<text class="a" x="352" y="40" text-anchor="end">⇒ q²-dependent ΔC₉</text>',
        '</svg>',
    ]
    return "\n".join(s)


# ---------------- (3) SMEFT: b->s and s->d ----------------
def fig_smeft():
    s = [
        '<svg viewBox="0 0 360 190" role="img" aria-label="SMEFT schematic: one set of operators drives b to s and s to d transitions; flavour-universal couplings exceed rare-kaon limits, U(3)^5 and U(2)^5 restore the CKM hierarchy">',
        '<text class="m" x="180" y="18" text-anchor="middle">one set of SMEFT operators</text>',
        '<rect class="box" x="12" y="30" width="146" height="66" rx="8"/>',
        '<rect class="box" x="202" y="30" width="146" height="66" rx="8"/>',
        '<text class="t" x="85" y="50" text-anchor="middle">b → s</text>',
        '<text x="85" y="68" text-anchor="middle">B → K⁽*⁾ μ⁺μ⁻</text>',
        '<text x="85" y="85" text-anchor="middle">B → K⁽*⁾ νν̄</text>',
        '<text class="t" x="275" y="50" text-anchor="middle">s → d</text>',
        '<text x="275" y="68" text-anchor="middle">K → π νν̄</text>',
        '<text x="275" y="85" text-anchor="middle">K → μ⁺μ⁻</text>',
        '<path class="link" d="M164 63 L196 63 M164 63 l6 -4 M164 63 l6 4 M196 63 l-6 -4 M196 63 l-6 4"/>',
        '<text class="p" x="20" y="124">✗</text>',
        '<text x="36" y="124">flavour-universal: rare-kaon limits exceeded</text>',
        '<text class="ok" x="20" y="146">✓</text>',
        '<text x="36" y="146">U(3)⁵, U(2)⁵: CKM hierarchy restored</text>',
        '<text class="m" x="20" y="172">best fit: left-handed ℓq + Z-coupling operators</text>',
        '</svg>',
    ]
    return "\n".join(s)


if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    t = open(src).read()
    t = t.replace("%%FIG_LCDA%%", fig_lcda()).replace("%%FIG_Q2%%", fig_q2()).replace("%%FIG_SMEFT%%", fig_smeft())
    open(dst, "w").write(t)
    # sanity: lambda in exp model equals w0 (inverse moment)
    w0 = 0.48
    n = 20000
    inv = sum((k + 0.5) * 20 / n / w0**2 * math.exp(-(k + 0.5) * 20 / n / w0) / ((k + 0.5) * 20 / n) * 20 / n for k in range(n))
    print("check  int phi/w =", round(inv, 5), " 1/w0 =", round(1 / w0, 5))
    print("q2: phi", round(1.019461**2, 3), "J/psi", round(3.0969**2, 3), "psi2S", round(3.686097**2, 3),
          "4mD^2", round((2 * 1.86484) ** 2, 3), "q2max", round((5.36693 - 1.019461) ** 2, 3))
