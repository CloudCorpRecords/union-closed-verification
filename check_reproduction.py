"""Independent checker: verifies run artifacts from scratch using ONLY float64 math (independent code path: own bisection, finite differences, seeded random spot checks). Usage: check_reproduction.py [--reproduce-dir DIR] [--interval-dir DIR] [--seed N]. Exit 0 iff all checks PASS."""
import argparse, json, math, os, random, sys


def hf(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1 - x) * math.log2(1 - x))


def Ff(b):
    return hf(b) * (2 - hf(b)) - hf((1 - b) ** 2)


def bisect(f, lo, hi):
    flo = f(lo)
    for _ in range(200):
        mid = (lo + hi) / 2
        if flo * f(mid) <= 0:
            hi = mid
        else:
            lo, flo = mid, f(mid)
    return (lo + hi) / 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reproduce-dir")
    ap.add_argument("--interval-dir")
    ap.add_argument("--seed", type=int, default=20261128)
    args = ap.parse_args()
    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        print(("PASS" if cond else "FAIL"), name, detail)
        ok = ok and bool(cond)

    # Independent float recomputation of the constants
    b2 = bisect(Ff, 0.25, 0.45)
    hb = hf(b2)
    a = (1 - hb) / (2 - hb)
    c = a + (1 - a) * b2
    check("independent float b2 in (0.3294547, 0.3294548)", 0.3294547 < b2 < 0.3294548, f"b2={b2:.15f}")
    check("independent float c* in (0.38234553336670, 0.38234553336671)",
          0.38234553336670 < c < 0.38234553336671, f"c={c:.15f}")

    if args.reproduce_dir:
        R = json.load(open(os.path.join(args.reproduce_dir, "results.json")))
        K = R["constants_mpmath_NUMERICAL"]
        check("artifact c* agrees with independent float to 2e-12",
              abs(float(K["c_star"]) - c) < 2e-12, K["c_star"])
        check("artifact b2 agrees to 2e-12", abs(float(K["b2_bisection"]) - b2) < 2e-12)
        check("artifact a* agrees to 2e-12", abs(float(K["a_star"]) - a) < 2e-12)
        check("artifact E_iid-E_h ~ 0", abs(float(K["E_iid_minus_E_h"])) < 1e-30,
              K["E_iid_minus_E_h"])
        check("artifact E_maxent-E_h ~ 0", abs(float(K["E_maxent_minus_E_h"])) < 1e-30,
              K["E_maxent_minus_E_h"])
        alpha_art = float(K["alpha_star"])
        # Tangency via central finite differences of g1, g2 along mean-c curve
        def A_of(x):
            return (c - x) / (1 - x)
        def g1(x):
            A = A_of(x)
            return (1 - A) ** 2 * hf(2 * x - x * x) - (1 - A) * hf(x)
        def g2(x):
            A = A_of(x)
            return (1 - 2 * A) * hf(min(2 * x, 0.5)) - (1 - A) * hf(x)
        e = 1e-6
        d1 = (g1(b2 + e) - g1(b2 - e)) / (2 * e)
        d2 = (g2(b2 + e) - g2(b2 - e)) / (2 * e)
        alpha_fd = d1 / (d1 - d2)
        check("alpha tangency: artifact alpha vs finite-difference alpha < 1e-6",
              abs(alpha_art - alpha_fd) < 1e-6, f"artifact={alpha_art}, fd={alpha_fd}")
        check("g1(b2), g2(b2) ~ 0 in float", abs(g1(b2)) < 1e-9 and abs(g2(b2)) < 1e-9,
              f"g1={g1(b2):.2e} g2={g2(b2):.2e}")
        S = R["float64_scans_NUMERICAL_ONLY"]
        check("scan atomic min_G >= -1e-9", S["scan_atomic_min_G"] >= -1e-9,
              str(S["scan_atomic_min_G"]))
        check("scan atomic argmin near (0.3295, 0.0789)",
              abs(S["scan_atomic_argmin_b_a"][0] - 0.3295) < 0.01
              and abs(S["scan_atomic_argmin_b_a"][1] - 0.0789) < 0.01,
              str(S["scan_atomic_argmin_b_a"]))
        check("scan p=r min_G > 0 (strict regime)", S["scan_case_pr_equal_min_G"] > 0,
              str(S["scan_case_pr_equal_min_G"]))
        check("scan Q1t (s>=0.05) min_G >= -1e-9", S["scan_case_Q1t_min_G_s>=0.05"] >= -1e-9,
              str(S["scan_case_Q1t_min_G_s>=0.05"]))
        # Seeded random spot check of the atomic inequality (independent eval)
        rng = random.Random(args.seed)
        worst = 1e9
        for _ in range(5000):
            b = rng.uniform(0.001, c)
            amax = (c - b) / (1 - b)
            av = rng.uniform(0, amax)
            G = ((1 - alpha_art) * (1 - av) ** 2 * hf(2 * b - b * b)
                 + alpha_art * (1 - 2 * av) * hf(min(2 * b, 0.5)) - (1 - av) * hf(b))
            worst = min(worst, G)
        check("seeded random spot check: min G over 5000 atomic points >= -1e-9",
              worst >= -1e-9, f"worst={worst:.3e} seed={args.seed}")

    if args.interval_dir:
        I = json.load(open(os.path.join(args.interval_dir, "results.json")))
        lo_e, hi_e = I["c_star_enclosure"]
        check("interval enclosure of c* contains independent float c*",
              lo_e <= c <= hi_e, f"[{lo_e}, {hi_e}] vs {c}")
        check("enclosure width <= 1e-12", I["c_star_enclosure_width"] <= 1e-12,
              str(I["c_star_enclosure_width"]))
        check("enclosure matches published Cambie digits 0.382345533366702..703",
              lo_e >= 0.382345533366702 and hi_e <= 0.382345533366704,
              f"[{lo_e}, {hi_e}]")
        check("Part B: c_test below enclosure", I["partB_c_test"] < lo_e,
              str(I["partB_c_test"]))
        check("Part B: certified fraction == 1.0 on stated domain",
              I["partB_certified_length_fraction"] >= 0.999999999,
              str(I["partB_certified_length_fraction"]))
        check("Part B: zero unresolved boxes", I["partB_unresolved_count"] == 0)
        check("Part B: zero leftover boxes", len(I["partB_leftover_unprocessed"]) == 0)
        check("Part B: min certified G lower bound > 0",
              I["partB_min_certified_G_lower_bound"] > 0,
              str(I["partB_min_certified_G_lower_bound"]))

    print("OVERALL:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
