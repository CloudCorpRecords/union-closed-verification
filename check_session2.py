"""Independent checker for Session-2 run records (strip + case1).

Float64/mpmath-mp code path, independent of the tools' interval code:
- G for case 1 is implemented in the direct (1-beta)^2 form (the tools use
  a quadratic-in-beta Horner form and a mean-value form); agreement at
  seeded random points cross-checks the evaluation algebra.
- The strip analytic brackets are recomputed from the formulas stated in
  tools/strip_certificate.py and compared against the reported interval
  enclosures (reported lower bounds must not exceed the float values).
- Spot checks are NUMERICAL evidence only; the certificates themselves are
  the run records' interval computations.
"""
import argparse, json, math, os, random, sys
from mpmath import mp, mpf, log as mplog

mp.dps = 50


def hf(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1 - x) * math.log2(1 - x))


def h_mp(x):
    x = mpf(x)
    if x == 0 or x == 1:
        return mpf(0)
    return -(x * mplog(x) + (1 - x) * mplog(1 - x)) / mplog(2)


ALPHA_F = 0.035606980437448121
C_F = 0.38234


def G_case1_direct(u, v, c=C_F, al=ALPHA_F):
    if v - u < 1e-13:
        return (1 - al) * hf(2 * u - u * u) + al * 1.0 - hf(u)
    beta = (c - u) / (v - u)
    Eiid = ((1 - beta) ** 2 * hf(2 * u - u * u)
            + 2 * beta * (1 - beta) * hf(u + v - u * v)
            + beta ** 2 * hf(2 * v - v * v))
    Ediag = (1 - beta) * hf(min(2 * u, 0.5)) + beta * hf(min(2 * v, 0.5))
    Eh = (1 - beta) * hf(u) + beta * hf(v)
    return (1 - al) * Eiid + al * Ediag - Eh


def G_case1_quad(u, v, c=C_F, al=ALPHA_F):
    beta = (c - u) / (v - u) if v - u >= 1e-13 else 1.0
    A, B, Cc = hf(2 * u - u * u), hf(u + v - u * v), hf(2 * v - v * v)
    P, Q, U, V = hf(min(2 * u, 0.5)), hf(min(2 * v, 0.5)), hf(u), hf(v)
    g0 = (1 - al) * A + al * P - U
    g1 = (1 - al) * 2 * (B - A) + al * (Q - P) - (V - U)
    g2 = (1 - al) * (A - 2 * B + Cc)
    return (g2 * beta + g1) * beta + g0


def G_atomic(a, b, al=ALPHA_F):
    return ((1 - al) * (1 - a) ** 2 * hf(2 * b - b * b)
            + al * (1 - 2 * a) * hf(min(2 * b, 0.5)) - (1 - a) * hf(b))


def check_strip(rec, seed):
    out = []
    res = json.load(open(os.path.join(rec, "results.json")))
    tail = res["strip_analytic_tail"]
    part = res["strip_interval_part"]
    b1 = tail["b1"]
    # float recomputation of the analytic brackets at b1
    c, al = C_F, ALPHA_F
    L = math.log2(1 / b1)
    S = (1 - al) * (1 - c) ** 2 * (2 - b1) + 2 * al * (1 - 2 * c)
    T = (1 - c) / (1 - b1)
    bracket2 = L * (S - T) - S - T / math.log(2)
    SV = 2 * (1 - c) * (1 - al) * (2 - b1) + 4 * al
    bracketV = L * (SV - 1) - SV - 1 / math.log(2)
    out.append(("strip B2 float bracket > 0", bracket2 > 0, bracket2))
    out.append(("strip B2 reported lo <= float bracket",
                tail["B2_bracket_interval"][0] <= bracket2 + 1e-9,
                (tail["B2_bracket_interval"][0], bracket2)))
    out.append(("strip B1 float bracket > 0", bracketV > 0, bracketV))
    out.append(("strip B1 reported lo <= float bracket",
                tail["B1_bracket_interval"][0] <= bracketV + 1e-9,
                (tail["B1_bracket_interval"][0], bracketV)))
    out.append(("strip tail_certified flag", tail["tail_certified"] is True, None))
    out.append(("strip interval fraction == 1, no unresolved/leftover",
                part["certified_length_fraction"] >= 1 - 1e-12
                and part["unresolved_count"] == 0
                and part["leftover_unprocessed_count"] == 0, None))
    # seeded spot checks on (0, b1]: vertex >= amax and G(amax, b) > 0
    rng = random.Random(seed)
    worst_v, worst_g = 1e9, 1e9
    for _ in range(300):
        b = b1 * 10 ** rng.uniform(-3, 0)
        hb, H2, M = hf(b), hf(2 * b - b * b), hf(2 * b)
        a_star = 1 + (2 * al * M - hb) / (2 * (1 - al) * H2)
        amax = (c - b) / (1 - b)
        worst_v = min(worst_v, a_star - amax)
        worst_g = min(worst_g, G_atomic(amax, b))
    out.append(("spot (0,b1]: a* - amax > 0 (float)", worst_v > 0, worst_v))
    out.append(("spot (0,b1]: G(amax,b) > 0 (float)", worst_g > 0, worst_g))
    # seeded spot checks on [b1, 0.005]: min over a-grid of G(a, b) (float)
    worst = 1e9
    for _ in range(60):
        b = b1 + (0.005 - b1) * rng.random()
        amax = (c - b) / (1 - b)
        for j in range(41):
            worst = min(worst, G_atomic(amax * j / 40, b))
    out.append(("spot [b1,0.005]: grid min G(a,b) > -1e-9 (float)",
                worst > -1e-9, worst))
    return out


def check_case1(rec, seed):
    out = []
    res = json.load(open(os.path.join(rec, "results.json")))
    corner, sub = res["corner"], res["subdivision"]
    # G_pt at 50 digits (non-interval) inside reported enclosure
    c = mpf("0.38234")
    al = mpf("0.035606980437448121224084376915")
    Gpt = (1 - al) * h_mp(2 * c - c ** 2) + al - h_mp(c)
    lo_e, hi_e = corner["G_pt_enclosure"]
    out.append(("G_pt (50-digit) inside reported enclosure",
                lo_e - 1e-12 <= float(Gpt) <= hi_e + 1e-12,
                (float(Gpt), lo_e, hi_e)))
    # corner constants recomputed in float
    s = corner["s"]
    def hp(x):
        return math.log2((1 - x) / x)
    L1 = max(abs(hp(float(c) - s)), abs(hp(float(c) + s)))
    mid = 2 * float(c) - float(c) ** 2
    L2 = max(abs(hp(mid - 3 * s)), abs(hp(mid + 3 * s)))
    K = (1 - ALPHA_F) * 3 * L2 + 3 * L1
    out.append(("corner K: reported >= float K - 1e-9",
                corner["K_lipschitz"] >= K - 1e-9, (corner["K_lipschitz"], K)))
    out.append(("corner lower bound > 0 and <= float bound + 1e-9",
                0 < corner["corner_lower_bound"]
                <= float(Gpt) - K * s + 1e-9,
                (corner["corner_lower_bound"], float(Gpt) - K * s)))
    tot = (sub["certified_area_fraction_excluding_corner"]
           + sub["corner_area_fraction"]
           + sub["unresolved_area_fraction"]
           + sub["leftover_area_fraction"])
    out.append(("case1 area accounting sums to 1 (1e-6)",
                abs(tot - 1.0) < 1e-6, tot))
    out.append(("case1 fully certified flag + no unresolved/leftover",
                res["case1_fully_certified"] is True
                and sub["unresolved_count"] == 0
                and sub["leftover_unprocessed_count"] == 0, None))
    # algebra cross-check: direct vs quadratic form at seeded points
    rng = random.Random(seed)
    worst_alg, worst_g = 0.0, 1e9
    for _ in range(2000):
        u = C_F * rng.random()
        v = C_F + (0.5 - C_F) * rng.random()
        worst_alg = max(worst_alg,
                        abs(G_case1_direct(u, v) - G_case1_quad(u, v)))
        worst_g = min(worst_g, G_case1_direct(u, v))
    out.append(("direct vs quadratic G agree (float, 1e-9)",
                worst_alg < 1e-9, worst_alg))
    out.append(("spot: 2000 random G(u,v) > 0 (float)", worst_g > 0, worst_g))
    # near-corner / near-edge spot checks
    worst_nc = 1e9
    for _ in range(500):
        u = C_F - 10 ** rng.uniform(-6, -3.3)
        v = C_F + 10 ** rng.uniform(-6, -3.3)
        worst_nc = min(worst_nc, G_case1_direct(u, v))
    out.append(("spot: 500 near-corner G > 0 (float)", worst_nc > 0, worst_nc))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--strip-dir")
    ap.add_argument("--case1-dir")
    ap.add_argument("--seed", type=int, default=20261128)
    args = ap.parse_args()
    allok = True
    for label, rec, fn in (("STRIP", args.strip_dir, check_strip),
                           ("CASE1", args.case1_dir, check_case1)):
        if not rec:
            continue
        print(f"== {label}: {rec}")
        for name, ok, val in fn(rec, args.seed):
            print(("PASS " if ok else "FAIL ") + name
                  + ("" if val is None else f"  [{val}]"))
            allok = allok and ok
    print("OVERALL:", "PASS" if allok else "FAIL")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
