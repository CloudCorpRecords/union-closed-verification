"""Independent checker for the Session-3 case-2 run record.

Float64/mpmath-mp code paths, independent of the tool's interval code:
- G_case2 is implemented in the direct pair-sum form (the tool uses a
  quadratic-in-beta Horner form and a mean-value form); agreement at
  seeded random points cross-checks the evaluation algebra.
- The diagonal identity G(s,s) = G_atomic(amax(s), s) is checked
  against the session-1 atomic function (separate implementation).
- The corner braces are recomputed in float on a beta grid from the
  formulas in tools/case2_certificate.py's docstring; the reported
  interval lower bounds must not exceed the float minima, and the
  float braces must be positive.
- 50-digit spot checks verify G >= s*s_brace_lo + t*t_brace_lo inside
  the corner box and G > 0 near the diagonal minimum.
Spot checks are NUMERICAL evidence; the certificate itself is the
run record's interval computation.
"""
import argparse, json, math, os, random, sys
from mpmath import mp, mpf, log as mplog

mp.dps = 50

ALPHA_F = 0.035606980437448121
C_F = 0.38234


def hf(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1 - x) * math.log2(1 - x))


def h_mp(x):
    x = mpf(x)
    if x == 0 or x == 1:
        return mpf(0)
    return -(x * mplog(x) + (1 - x) * mplog(1 - x)) / mplog(2)


def G_case2_direct(s, t, c=C_F, al=ALPHA_F):
    """Direct pair-sum over the three atoms (independent form)."""
    beta = 2 * (c - s) / (1 + t - 2 * s)
    vals = [(s, 1 - beta), (1.0, beta / 2), (t, beta / 2)]
    Eh = sum(p * hf(v) for v, p in vals)
    Eiid = sum(p1 * p2 * hf(v1 + v2 - v1 * v2)
               for v1, p1 in vals for v2, p2 in vals)
    Emax = (1 - beta) * hf(min(2 * s, 0.5))
    return (1 - al) * Eiid + al * Emax - Eh


def G_case2_quad(s, t, c=C_F, al=ALPHA_F):
    beta = 2 * (c - s) / (1 + t - 2 * s)
    A1, A2, A3 = hf(2 * s - s * s), hf(s + t - s * t), hf(2 * t - t * t)
    P, U, V = hf(min(2 * s, 0.5)), hf(s), hf(t)
    g0 = (1 - al) * A1 + al * P - U
    g1 = (1 - al) * (A2 - 2 * A1) - al * P + U - V / 2
    g2 = (1 - al) * (A1 - A2 + A3 / 4)
    return (g2 * beta + g1) * beta + g0


def G_atomic(a, b, al=ALPHA_F):
    return ((1 - al) * (1 - a) ** 2 * hf(2 * b - b * b)
            + al * (1 - 2 * a) * hf(min(2 * b, 0.5)) - (1 - a) * hf(b))


def G_case2_mp(s, t):
    s, t = mpf(s), mpf(t)
    c, al = mpf("0.38234"), mpf("0.035606980437448121224084376915")
    beta = 2 * (c - s) / (1 + t - 2 * s)
    vals = [(s, 1 - beta), (mpf(1), beta / 2), (t, beta / 2)]
    Eh = sum(p * h_mp(v) for v, p in vals)
    Eiid = sum(p1 * p2 * h_mp(v1 + v2 - v1 * v2)
               for v1, p1 in vals for v2, p2 in vals)
    Emax = (1 - beta) * h_mp(min(2 * s, mpf("0.5")))
    return (1 - al) * Eiid + al * Emax - Eh


def corner_braces_float(beta, al, delta=1e-3):
    """The docstring's brace formulas, plain float, at one (beta, alpha)."""
    W = 1 - beta
    Ld = math.log2(1 / delta)
    gam = (1 - al) * W * beta * (1 - delta)
    kap = W - (1 - al) * W ** 2 * (2 - delta) - 2 * al * W
    K1 = (1 - al) * W ** 2 * (2 - delta) + 2 * al * W
    Theta = gam + (1 - al) * beta ** 2 / 4 * (2 - delta) - beta / 2
    Phi = gam + (1 - al) * beta ** 2 / 4 * (2 - delta)
    PS = (1 - al) * W ** 2 * (2 - delta) + gam + 2 * al * W
    PT = gam + (1 - al) * beta ** 2 / 4 * (2 - delta)
    Rs = ((1 - 2 * delta) * PS - W) / math.log(2)
    Rt = ((1 - 2 * delta) * PT - beta / 2) / math.log(2)
    s_brace = (gam - kap) * Ld - gam - K1 + Rs
    t_brace = Theta * Ld - Phi - kap / (math.e * math.log(2)) + Rt
    return {"gamma": gam, "kappa": kap, "gamma_minus_kappa": gam - kap,
            "Theta": Theta, "s_brace": s_brace, "t_brace": t_brace}


def check_case2(rec, seed):
    out = []
    res = json.load(open(os.path.join(rec, "results.json")))
    corner, sub = res["corner"], res["subdivision"]
    delta = corner["delta"]
    # --- corner braces: float grid over the beta range x alpha ends ---
    b_lo_r, b_hi_r = corner["beta_range"]
    mins = {}
    for i in range(401):
        beta = b_lo_r + (b_hi_r - b_lo_r) * i / 400
        for al in (0.035606980437448, 0.035606980437449):
            br = corner_braces_float(beta, al, delta)
            for k, v in br.items():
                mins[k] = min(mins.get(k, 1e9), v)
    out.append(("corner float gamma-kappa min > 0",
                mins["gamma_minus_kappa"] > 0, mins["gamma_minus_kappa"]))
    out.append(("corner float Theta min > 0",
                mins["Theta"] > 0, mins["Theta"]))
    out.append(("reported gamma-kappa lo <= float min + 1e-9",
                corner["gamma_minus_kappa_lo"]
                <= mins["gamma_minus_kappa"] + 1e-9,
                (corner["gamma_minus_kappa_lo"], mins["gamma_minus_kappa"])))
    out.append(("reported Theta lo <= float min + 1e-9",
                corner["Theta_interval"][0] <= mins["Theta"] + 1e-9,
                (corner["Theta_interval"][0], mins["Theta"])))
    out.append(("corner float s_brace min > 0 and reported lo <= it + 1e-9",
                mins["s_brace"] > 0
                and corner["s_brace_interval"][0] <= mins["s_brace"] + 1e-9,
                (corner["s_brace_interval"][0], mins["s_brace"])))
    out.append(("corner float t_brace min > 0 and reported lo <= it + 1e-9",
                mins["t_brace"] > 0
                and corner["t_brace_interval"][0] <= mins["t_brace"] + 1e-9,
                (corner["t_brace_interval"][0], mins["t_brace"])))
    out.append(("corner_certified flag", corner["corner_certified"] is True,
                None))
    # --- the claimed linear bound inside the corner box (50-digit) ---
    sb, tb = corner["s_brace_interval"][0], corner["t_brace_interval"][0]
    rng = random.Random(seed)
    worst = 1e9
    for _ in range(60):
        s = delta * 10 ** rng.uniform(-6, 0)
        t = s + (delta - s) * rng.random()
        g = G_case2_mp(repr(s), repr(t))
        worst = min(worst, float(g) - (sb * s + tb * t))
    out.append(("50-digit: G >= s*s_brace_lo + t*t_brace_lo in corner box",
                worst >= -1e-12, worst))
    # --- tight point ---
    out.append(("G(0,0) == 0 exactly (50-digit)",
                G_case2_mp("0", "0") == 0, None))
    # --- algebra cross-checks (float) ---
    worst_alg, worst_diag, worst_g = 0.0, 0.0, 1e9
    for _ in range(3000):
        s = C_F * rng.random()
        t = s + (0.5 - s) * rng.random()
        worst_alg = max(worst_alg, abs(G_case2_direct(s, t)
                                       - G_case2_quad(s, t)))
        worst_g = min(worst_g, G_case2_direct(s, t))
        a = (C_F - s) / (1 - s)
        worst_diag = max(worst_diag,
                         abs(G_case2_direct(s, s) - G_atomic(a, s)))
    out.append(("direct vs quadratic G agree (float, 1e-9)",
                worst_alg < 1e-9, worst_alg))
    out.append(("diagonal identity G(s,s) = G_atomic(amax(s), s) (1e-9)",
                worst_diag < 1e-9, worst_diag))
    out.append(("spot: 3000 random G(s,t) > 0 (float)", worst_g > 0, worst_g))
    # --- near the diagonal minimum (50-digit) ---
    g_min = float(G_case2_mp("0.329418065", "0.329418065"))
    out.append(("50-digit G at diagonal min in (7e-6, 8.5e-6)",
                7e-6 < g_min < 8.5e-6, g_min))
    worst_nd = 1e9
    for _ in range(40):
        s = 0.329418065 + rng.uniform(-0.01, 0.01)
        t = s + 0.01 * rng.random()
        worst_nd = min(worst_nd, float(G_case2_mp(repr(s), repr(t))))
    out.append(("50-digit: 40 near-diagonal G > 0", worst_nd > 0, worst_nd))
    # --- subdivision accounting ---
    tot = (sub["certified_area_fraction_excluding_corner"]
           + sub["corner_area_fraction"]
           + sub["unresolved_area_fraction"]
           + sub["leftover_area_fraction"])
    out.append(("case2 area accounting sums to 1 (1e-6)",
                abs(tot - 1.0) < 1e-6, tot))
    out.append(("case2 fully certified flag + no unresolved/leftover",
                res["case2_fully_certified"] is True
                and sub["unresolved_count"] == 0
                and sub["leftover_unprocessed_count"] == 0, None))
    out.append(("min certified subdivision lower bound > 0",
                sub["min_certified_G_lower_bound_subdivision"] > 0,
                sub["min_certified_G_lower_bound_subdivision"]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case2-dir", required=True)
    ap.add_argument("--seed", type=int, default=20261128)
    args = ap.parse_args()
    print(f"== CASE2: {args.case2_dir}")
    allok = True
    for name, ok, val in check_case2(args.case2_dir, args.seed):
        print(("PASS " if ok else "FAIL ") + name
              + ("" if val is None else f"  [{val}]"))
        allok = allok and ok
    print("OVERALL:", "PASS" if allok else "FAIL")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
