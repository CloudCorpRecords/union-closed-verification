"""Reusable optimizer for the Sawin/Yu/Cambie coupling bound (union-closed): computes b1, b2, a*, c*, alpha* at arbitrary precision and float64 scans of the reduced families. Sources: Cambie arXiv:2212.12500 Sec. 2.3/3/3.4; Yu arXiv:2212.00658."""
import math
from mpmath import mp, mpf, log, sqrt, findroot, diff, nstr

LN2 = None  # set per precision inside functions


def h_mp(p):
    p = mpf(p)
    if p == 0 or p == 1:
        return mpf(0)
    return -(p * log(p) + (1 - p) * log(1 - p)) / log(2)


def hf(x):
    """Float64 binary entropy (bits)."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * math.log2(x) + (1 - x) * math.log2(1 - x))


def F_mp(b):
    return h_mp(b) * (2 - h_mp(b)) - h_mp((1 - b) ** 2)


def _bisect(f, lo, hi, tol_exp=-45):
    flo = f(lo)
    assert flo * f(hi) < 0, "no sign change"
    tol = mpf(10) ** tol_exp
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if flo * f(mid) <= 0:
            hi = mid
        else:
            lo, flo = mid, f(mid)
    return (lo + hi) / 2


def compute_constants(dps=50):
    """High-precision constants of Cambie Sec. 2.3/3. NUMERICAL (labelled)."""
    mp.dps = dps
    out = {}
    phi = (3 - sqrt(5)) / 2
    out["gilmer_phi"] = nstr(phi, 30)
    out["gilmer_check_h(2phi-phi^2)-h(phi)"] = nstr(h_mp(2 * phi - phi ** 2) - h_mp(phi), 5)
    b1 = _bisect(F_mp, mpf("0.05"), mpf("0.25"))
    b2 = _bisect(F_mp, mpf("0.25"), mpf("0.45"))
    out["b1"] = nstr(b1, 30)
    out["b2_bisection"] = nstr(b2, 30)
    out["b2_findroot"] = nstr(findroot(F_mp, mpf("0.33")), 30)
    out["F(b2)"] = nstr(F_mp(b2), 5)
    hb = h_mp(b2)
    a = (1 - hb) / (2 - hb)
    c = a + (1 - a) * b2
    out["h(b2)"] = nstr(hb, 30)
    out["a_star"] = nstr(a, 30)
    out["c_star"] = nstr(c, 30)
    out["c_star_published_cambie"] = "0.382345533366702 / 0.382345533366703"
    E_h = (1 - a) * hb
    out["E_h"] = nstr(E_h, 30)
    out["E_iid_minus_E_h"] = nstr((1 - a) ** 2 * h_mp(2 * b2 - b2 ** 2) - E_h, 5)
    out["E_maxent_minus_E_h"] = nstr((1 - 2 * a) * h_mp(min(2 * b2, mpf("0.5"))) - E_h, 5)

    def A_of(x):
        return (c - x) / (1 - x)

    def g1(x):
        A = A_of(x)
        return (1 - A) ** 2 * h_mp(2 * x - x ** 2) - (1 - A) * h_mp(x)

    def g2(x):
        A = A_of(x)
        return (1 - 2 * A) * h_mp(min(2 * x, mpf("0.5"))) - (1 - A) * h_mp(x)

    g1p, g2p = diff(g1, b2), diff(g2, b2)
    alpha = g1p / (g1p - g2p)
    out["g1(b2)"] = nstr(g1(b2), 5)
    out["g2(b2)"] = nstr(g2(b2), 5)
    out["g1'(b2)"] = nstr(g1p, 20)
    out["g2'(b2)"] = nstr(g2p, 20)
    out["alpha_star"] = nstr(alpha, 30)
    out["alpha_published_cambie"] = "0.0356069 (Cambie Thm 3 proof, 7 digits)"

    # Analytic-derivative cross-check (h'(x) = log2((1-x)/x)).
    def hp(x):
        return log((1 - x) / x) / log(2)

    u, up = 1 - a, (1 - c) / (1 - b2) ** 2
    H2 = h_mp(2 * b2 - b2 ** 2)
    g1p_an = 2 * u * up * H2 + u ** 2 * hp(2 * b2 - b2 ** 2) * (2 - 2 * b2) - up * hb - u * hp(b2)
    g2p_an = 2 * up - up * hb - u * hp(b2)
    out["g1'_analytic"] = nstr(g1p_an, 20)
    out["g2'_analytic"] = nstr(g2p_an, 20)
    out["alpha_star_analytic_deriv"] = nstr(g1p_an / (g1p_an - g2p_an), 30)
    out["_floats"] = {"b2": float(b2), "a": float(a), "c": float(c), "alpha": float(alpha)}
    return out


def run_scans(c_float, alpha_float, NB=900, NA=60, N=320):
    """Float64 grid scans of the reduced families. NUMERICAL evidence only."""
    al, cs = alpha_float, c_float
    res = {}
    minG, argmin = 1e9, None
    for i in range(NB + 1):
        b = 0.0005 + (cs - 0.0005) * i / NB
        amax = (cs - b) / (1 - b)
        for j in range(NA + 1):
            av = amax * j / NA
            G = ((1 - al) * (1 - av) ** 2 * hf(2 * b - b * b)
                 + al * (1 - 2 * av) * hf(min(2 * b, 0.5)) - (1 - av) * hf(b))
            if G < minG:
                minG, argmin = G, (b, av)
    res["scan_atomic_min_G"] = minG
    res["scan_atomic_argmin_b_a"] = argmin

    minG, argmin = 1e9, None
    for i in range(N + 1):
        u = 0.5 * i / N
        if u > cs:
            continue
        for j in range(N + 1):
            v = 0.5 * j / N
            if v <= u or v < cs:
                continue
            beta = (cs - u) / (v - u)
            pu, pv = 1 - beta, beta
            Eh = pu * hf(u) + pv * hf(v)
            Eiid = (pu * pu * hf(u + u - u * u) + 2 * pu * pv * hf(u + v - u * v)
                    + pv * pv * hf(v + v - v * v))
            Ediag = pu * hf(min(2 * u, 0.5)) + pv * hf(min(2 * v, 0.5))
            G = (1 - al) * Eiid + al * Ediag - Eh
            if G < minG:
                minG, argmin = G, (u, v)
    res["scan_case_pr_equal_min_G"] = minG
    res["scan_case_pr_equal_argmin_u_v"] = argmin

    minG, argmin = 1e9, None
    minG2, argmin2 = 1e9, None
    for i in range(N + 1):
        s = 0.5 * i / N
        if s > cs:
            continue
        for j in range(N + 1):
            t = 0.5 * j / N
            if t < s:
                continue
            beta = 2 * (cs - s) / (1 + t - 2 * s)
            if beta < 0 or beta > 1:
                continue
            vals = [(s, 1 - beta), (1.0, beta / 2), (t, beta / 2)]
            Eh = sum(p * hf(v) for v, p in vals)
            Eiid = sum(p1 * p2 * hf(v1 + v2 - v1 * v2) for v1, p1 in vals for v2, p2 in vals)
            Emax = (1 - beta) * hf(min(2 * s, 0.5))
            G = (1 - al) * Eiid + al * Emax - Eh
            if G < minG:
                minG, argmin = G, (s, t)
            if s >= 0.05 and G < minG2:
                minG2, argmin2 = G, (s, t)
    res["scan_case_Q1t_min_G"] = minG
    res["scan_case_Q1t_argmin_s_t"] = argmin
    res["scan_case_Q1t_min_G_s>=0.05"] = minG2
    res["scan_case_Q1t_argmin_s_t_s>=0.05"] = argmin2
    return res
