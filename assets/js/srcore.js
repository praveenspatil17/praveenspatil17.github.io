/* Sum-rule numerics for the browser: port of sumrulelab/channels.py and lcsr.py (tests/ checks that both agree).
 * Two-point sum rules at O(alpha_s) for D, D_s, B, B_s, B_c, charmonium and bottomonium; light-cone sum rules at leading order. */
var SRCORE = (() => {
  const DATA = typeof module !== "undefined" && typeof document === "undefined" ? require("./sumrules-data.js").SUMRULES_DATA : SUMRULES_DATA;
  const TB = DATA.tables, GG = (typeof module !== "undefined" && typeof document === "undefined" ? require("./sumrules-data.js").SUMRULES_GG : SUMRULES_GG);
  const { PI, log, exp, sqrt, abs, cos, sin } = Math, CF = 4 / 3;
  const GL = (() => { const n = 40, X = [], W = []; for (let i = 0; i < n; i++) { let z = cos(PI * (i + 0.75) / (n + 0.5)), dp = 1; for (let it = 0; it < 100; it++) { let p0 = 1, p1 = z; for (let k = 2; k <= n; k++) [p0, p1] = [p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k]; dp = n * (z * p1 - p0) / (z * z - 1); const d = p1 / dp; z -= d; if (abs(d) < 1e-15) break; } X.push(z); W.push(2 / ((1 - z * z) * dp * dp)); } return { X, W }; })();
  const integrate = (f, a, b) => { const h = (b - a) / 2, c = (a + b) / 2; let s = 0; for (let i = 0; i < GL.X.length; i++) s += GL.W[i] * f(c + h * GL.X[i]); return h * s; };
  function bary(xs, ys, x) { const n = xs.length; let a = 0, b = 0; for (let k = 0; k < n; k++) { if (x === xs[k]) return ys[k]; const w = (k % 2 ? -1 : 1) * sin(PI * (k + 0.5) / n) / (x - xs[k]); a += w * ys[k]; b += w; } return a / b; }
  function li2(x) { if (x === 1) return PI * PI / 6; if (x > 0.5) return PI * PI / 6 - log(x) * log(1 - x) - li2(1 - x); if (x < -0.5) return -li2(x / (x - 1)) - 0.5 * log(1 - x) ** 2; let s = 0, t = 1; for (let k = 1; k < 80; k++) { t *= x; s += t / k / k; if (abs(t) < 1e-17) break; } return s; }
  function e1(z) { if (z < 1.5) { let s = -0.5772156649015329 - log(z), t = 1; for (let k = 1; k < 60; k++) { t *= -z / k; s -= t / k; } return s; } let f = 0; for (let k = 120; k > 0; k--) f = k / (1 + k / (z + f)); return exp(-z) / (z + f); }

  /* running, 4 loops */
  const Z3 = 1.2020569031595942, Z4 = PI ** 4 / 90, Z5 = 1.0369277551433699;
  const beta = (n) => [(11 - 2 * n / 3) / 4, (102 - 38 * n / 3) / 16, (2857 / 2 - 5033 * n / 18 + 325 * n * n / 54) / 64, (149753 / 6 + 3564 * Z3 - (1078361 / 162 + 6508 * Z3 / 27) * n + (50065 / 162 + 6472 * Z3 / 81) * n * n + 1093 * n ** 3 / 729) / 256];
  const gam = (n) => [1, (202 / 3 - 20 * n / 9) / 16, (1249 - (2216 / 27 + 160 * Z3 / 3) * n - 140 * n * n / 81) / 64, (4603055 / 162 + 135680 * Z3 / 27 - 8800 * Z5 + (-91723 / 27 - 34192 * Z3 / 9 + 880 * Z4 + 18400 * Z5 / 9) * n + (5242 / 243 + 800 * Z3 / 9 - 160 * Z4 / 3) * n * n + (-332 / 243 + 64 * Z3 / 27) * n ** 3) / 256];
  function run(a, m, L, n) { const b = beta(n), g = gam(n), N = 60, h = L / N, F = (a) => [-a * a * (b[0] + a * (b[1] + a * (b[2] + a * b[3]))), -a * (g[0] + a * (g[1] + a * (g[2] + a * g[3])))]; for (let i = 0; i < N; i++) { const k1 = F(a), k2 = F(a + h / 2 * k1[0]), k3 = F(a + h / 2 * k2[0]), k4 = F(a + h * k3[0]); a += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); m += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); } return [a, m]; }
  class Running {
    constructor(aMZ, mb) { this.mb = mb; this.a5 = run(aMZ / PI, 0, 2 * log(mb / 91.188), 5)[0]; this.a4 = this.a5 * (1 + 11 / 72 * this.a5 ** 2); this.c = {}; }
    at(mu) { return this.c[mu] ||= (() => { const L = 2 * log(mu / this.mb), [a, g] = mu < 2 * this.mb ? run(this.a4, 0, L, 4) : run(this.a5, 0, L, 5); return [a * PI, g]; })(); }
    mass(m, mu0, mu) { return m * exp(this.at(mu)[1] - this.at(mu0)[1]); }
  }

  /* spectral functions */
  const PS = (J) => J === "P" || J === "S";
  function rho0(J, s, M, m) { if (J === "P" || J === "A") m = -m; const lam = (s - (M + m) ** 2) * (s - (M - m) ** 2); if (lam <= 0) return 0; const r = sqrt(lam) / s; return PS(J) ? 3 / (8 * PI * PI) * (m === M ? 4 * M * M : (M - m) ** 2) * (s - (M + m) ** 2) * r : r / (8 * PI * PI) * (2 * s - M * M - m * m - (M * M - m * m) ** 2 / s + 6 * M * m); }
  function f0(J, x) { const lx = log(x), l1 = log(1 - x), c = 2 * li2(x) + lx * l1 + 1.5 * (lx - l1) - l1 + x * (l1 - lx) - x / (1 - x) * lx; return PS(J) ? 2.25 + c : 3.25 + c + ((3 + x) * (1 - x) * (l1 - lx) - 2 * x / (1 - x) ** 2 * lx - 5 - 2 * x - 2 * x / (1 - x)) / (2 + x); }
  function fnlo(J, s, M, m) { if (m === 0) return f0(J, M * M / s); const r = m / M, v = sqrt(Math.max(1 - (M + m) ** 2 / s, 1e-12)); if (r < 0.16) return bary(TB.slr, TB.st[J].map((row) => bary(TB.sv, row, v)), log(Math.max(r, 0.006))) / v; if (m === M) return bary(TB.v, TB.eq[J], v) / v; return bary(TB.r, TB.bc[J].map((row) => bary(TB.v, row, v)), r) / v; }

  const DEF = DATA.def, ERR = DATA.err;
  class Channel {
    constructor(ch, par = {}) { this.Q = ch[0]; this.q = ch[1]; this.J = ch[2]; this.ch = ch; this.p = { ...DEF, ...par }; this.hh = "cb".includes(this.q); this.run = new Running(this.p.aMZ, this.p.mb); }
    setup(mu) {
      const { p, run: R, Q, q } = this, as = R.at(mu)[0], M = R.mass(p["m" + Q], p["m" + Q], mu), m = q === Q ? M : q === "u" ? 0 : q === "s" ? R.mass(p.ms, 2, mu) : R.mass(p.mc, p.mc, mu), qq = -(p.cbrt ** 3) * R.mass(1, mu, 2) * (q === "s" ? p.kappa : 1), grid = {};
      return { as, M, m, qq, fc: grid };
    }
    terms(T, s0, mu, st) {
      const { J, p } = this, { as, M, m, qq } = st, a = as * p.order, t = {}, th = (M + m) ** 2, vm = sqrt(Math.max(0, 1 - th / s0));
      const I0 = (M, m) => { const th = (M + m) ** 2, vm = sqrt(Math.max(0, 1 - th / s0)); return integrate((v) => { const s = th / (1 - v * v); return rho0(J, s, M, m) * exp(-s * T) * 2 * v * s * s / th; }, 0, vm); };
      t.pert = I0(M, m);
      if (p.order) {
        const h = 1e-4, L = (q) => a * CF / (4 * PI) * (4 + 3 * log(mu * mu / q / q));
        const key = s0, fs = st.fc[key] || (st.fc = { [key]: GL.X.map((x) => { const v = vm / 2 * (1 + x), s = th / (1 - v * v); return fnlo(J, s, M, m); }) })[key]; // independent of T: reuse
        let n1 = 0; for (let i = 0; i < GL.X.length; i++) { const v = vm / 2 * (1 + GL.X[i]), s = th / (1 - v * v); n1 += GL.W[i] * rho0(J, s, M, m) * fs[i] * exp(-s * T) * 2 * v * s * s / th; }
        n1 *= a * CF / PI * vm / 2;
        if (m === M) n1 += L(M) * (I0(M * (1 + h), M * (1 + h)) - I0(M * (1 - h), M * (1 - h))) / (2 * h);
        else { n1 += L(M) * (I0(M * (1 + h), m) - I0(M * (1 - h), m)) / (2 * h); if (m > 0) n1 += L(m) * (I0(M, m * (1 + h)) - I0(M, m * (1 - h))) / (2 * h); }
        t.nlo = n1;
      }
      if (this.hh) {
        const pf = J === "P" ? (M + m) ** 2 : J === "S" ? (m === M ? 4 * M * M : (M - m) ** 2) : 1, g = GG[J], f = (x) => { let s = 0; for (const q in g) s += g[q](x, M, m) * T ** q; return s * exp(-(M * M / (1 - x) + m * m / x) * T); };
        t.GG = pf * p.GG * (integrate(f, 0, 0.5) + integrate(f, 0.5, 1)); return t;
      }
      const z = M * M * T, E = exp(-z), ch = J === "P" || J === "V" ? 1 : -1, L = log(mu * mu / M / M), ps = PS(J), pf = ps ? (M + ch * m) ** 2 * E : E, k = a * CF / (2 * PI);
      const nl = ps ? 1 - k * ((3 * L + 4) * z - 7 - 3 * L + 3 * e1(z) * exp(z)) : 1 + k * (1 - (3 * L + 4) * z + 1 - z * exp(z) * e1(z));
      t.qq = pf * qq * (-ch * M * nl + m / 2 * (ps ? 1 + z : z));
      t.GG = pf * p.GG / 12 * (ps ? 1 : -1);
      t.mix = pf * p.m02 * qq * (ps ? -ch * M * T / 2 * (1 - z / 2) : ch * M * z * T / 4);
      t.d6 = -pf * PI * p.rvac * as * qq * qq * T * (ps ? 16 / 27 * (1 - z / 4 - z * z / 12) : 32 / 81 * (1 + z - z * z / 8));
      return t;
    }
    point(s0, M2, mu, MH, st) {
      st = st || this.setup(mu); const T = 1 / M2, sum = (o) => Object.values(o).reduce((a, b) => a + b, 0), t = this.terms(T, s0, mu, st), P = sum(t), h = 1e-4 * T;
      const dP = (sum(this.terms(T - h, s0, mu, st)) - sum(this.terms(T + h, s0, mu, st))) / (2 * h);
      if (!(P > 0 && dP > 0)) return null;
      const M = sqrt(dP / P), mm = MH || M, share = {}; for (const k in t) share[k] = t[k] / P;
      return { f: sqrt(P * exp(mm * mm * T) / mm ** (PS(this.J) ? 4 : 2)), M, share, st };
    }
    pole(s0, M2, mu, st) { st = st || this.setup(mu); const S = (x) => Object.values(this.terms(1 / M2, x, mu, st)).reduce((a, b) => a + b, 0); return S(s0) / S(s0 + 40 * M2); }
    fitS0(MH, M2, mu, st) {
      st = st || this.setup(mu); const g = (e) => { const r = this.point(e * e, M2, mu, null, st); return r ? r.M - MH : null; }, lo = Math.max(MH, st.M + st.m) + 0.05, hi = MH + 2.5; let prev = null;
      for (let i = 0; i <= 25; i++) {
        const e = lo + (hi - lo) * i / 25, y = g(e);
        if (y !== null && prev && prev[1] < 0 && y >= 0) { let a = prev[0], b = e; for (let k = 0; k < 34; k++) { const c = (a + b) / 2, w = g(c); if (w === null || w < 0) a = c; else b = c; } return ((a + b) / 2) ** 2; }
        if (y !== null) prev = [e, y];
      }
      return null;
    }
    result(MH, M2, mu) { const st = this.setup(mu), s0 = this.fitS0(MH, M2, mu, st); return s0 === null ? null : { ...this.point(s0, M2, mu, MH, st), s0, pole: this.pole(s0, M2, mu, st) }; }
    /* one variation of the error budget: difference in f_H with s0 refitted */
    vary(f0, MH, M2, mu, over) { try { const r = new Channel(this.ch, { ...this.p, ...(over.p || {}) }).result(MH, over.M2 || M2, over.mu || mu); return r ? r.f - f0 : null; } catch (e) { return null; } }
    budgetKeys() { return ["aMZ", "m" + this.Q, ...(this.hh ? [] : ["cbrt", "m02", "rvac"]), "GG", ...(this.q === "s" ? ["ms", "kappa"] : []), ...(this.q === "c" && this.Q === "b" ? ["mc"] : [])]; }
  }

  /* light-cone sum rules, twist 2 and 3 */
  class LCSR {
    constructor(c, l, p, fH) { // c: process, l: LCDA inputs, p: {aMZ, mb, mc, ms}
      this.c = c; const R = new Running(p.aMZ, p.mb), mu = c.mu, r = R.at(mu)[0] / R.at(1)[0], b0 = 11 - 8 / 3, g = (n) => { let h = 0; for (let k = 1; k < n + 2; k++) h += 1 / k; return CF * (4 * h - 3 - 2 / ((n + 1) * (n + 2))); };
      this.mQ = R.mass(p["m" + c.Q], p["m" + c.Q], mu); this.a = {}; for (const n of [1, 2, 4]) this.a[n] = l["a" + n] * r ** (g(n) / b0); this.a[1] *= c.sgn;
      this.muP = c.mP ** 2 / R.mass(c.P === "pi" ? 2 * p.mud : p.ms + p.mud, 2, mu); this.fP = l.f; this.fH = fH;
    }
    phi(u) { const x = 2 * u - 1, a = this.a; return 6 * u * (1 - u) * (1 + a[1] * 3 * x + a[2] * 1.5 * (5 * x * x - 1) + a[4] * 1.875 * (21 * x ** 4 - 14 * x * x + 1)); }
    ff(q2, twist = 3) {
      const { mH, mP, M2, s0 } = this.c, m = this.mQ, k = mP * mP; if (!(s0 > m * m)) throw new Error("s₀ must lie above m_Q²"); if (!(q2 < m * m)) throw new Error("q² must stay below m_Q²");
      const su = (u) => (m * m - q2 * (1 - u)) / u + (1 - u) * k, b = s0 - q2 - k, u0 = k > 0 ? (-b + sqrt(b * b + 4 * k * (m * m - q2))) / (2 * k) : (m * m - q2) / (s0 - q2);
      const N = m * m * this.fP / (2 * mH * mH * this.fH), I = (f) => integrate((u) => exp((mH * mH - su(u)) / M2) * f(u), u0, 1), r = twist >= 3 ? this.muP / m : 0, ps = (u) => 6 * u * (1 - u), d = (u) => 6 * (1 - 2 * u);
      const fp = N * I((u) => this.phi(u) / u + r * (1 + (2 * ps(u) / u - (m * m + q2) / (m * m - q2) * d(u)) / 6)), fs = 2 * N * I((u) => r * (1 / u + d(u) / (6 * u))), fT = N * (mH + mP) / m * I((u) => this.phi(u) / u - r * m * m / (3 * (m * m - q2)) * d(u));
      return { fp, f0: fp + q2 / (mH * mH - mP * mP) * (fs - fp), fT };
    }
  }

  /* FLAG BCL curves, central values */
  function bcl(b, mH, mP) {
    const tp = b.tp === "own" ? (mH + mP) ** 2 : (5.27966 + 0.13957) ** 2, tm = (mH - mP) ** 2, t0 = tp - sqrt(tp * (tp - tm)), z = (t) => { const x = sqrt(tp - t), y = sqrt(tp - t0); return (x - y) / (x + y); };
    const N = b.fp.length, fp = (q) => b.fp.reduce((s, a, n) => s + a * (z(q) ** n - (-1) ** (n - N) * n / N * z(q) ** N), 0) / (1 - q / b.mp ** 2), z0 = z(0), last = (fp(0) - b.f0.reduce((s, a, n) => s + a * z0 ** n, 0)) / z0 ** b.f0.length, c0 = [...b.f0, last];
    return { fp, f0: (q) => c0.reduce((s, a, n) => s + a * z(q) ** n, 0) / (b.m0 ? 1 - q / b.m0 ** 2 : 1) };
  }
  return { Channel, LCSR, Running, bcl, rho0, fnlo, integrate, DEF, ERR };
})();
if (typeof module !== "undefined" && typeof document === "undefined") module.exports = SRCORE;
