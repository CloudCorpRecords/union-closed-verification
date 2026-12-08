r"""Session-3 interval certificate for Cambie Sec. 3.4 case 2 (Yu Q_{1,t}).

Case 2 (Cambie arXiv:2212.12500 Sec. 3.4; session-1 scan definition):
the joint law has atoms {s : 1-beta, 1 : beta/2, t : beta/2} with
beta = 2(c-s)/(1+t-2s) (mean exactly c), domain
D2 = {0 <= s <= c, s <= t <= 1/2}. With Sawin's Question 2 functional
at the given alpha, the quantity to certify >= 0 on D2 is

  G(s,t) = (1-alpha) Eiid + alpha Emax - Eh,
  Eiid = (1-beta)^2 h(2s-s^2) + (1-beta) beta h(s+t-st)
         + (beta/2)^2 h(2t-t^2)     [pairs with the atom 1 give h(1) = 0]
  Emax = (1-beta) h(min(2s, 1/2)),
  Eh   = (1-beta) h(s) + (beta/2) h(t).

Facts used (all elementary):
- beta in [0,1] on the whole rectangle [0,c] x [0,1/2] (beta >= 0 iff
  s <= c; beta <= 1 iff t >= 2c-1, true as t >= 0; denominator
  1+t-2s >= 1-2c > 0), and the formula defines a mean-c law there, so
  interval enclosures over rectangle boxes cover the triangular D2.
- beta is decreasing in s (d/ds numerator factor 2c-1-t < 0) and in t,
  so over any box, range(beta) = [beta(s_hi,t_hi), beta(s_lo,t_lo)]
  by thin corner evaluations.
- G is a quadratic in beta: G = g0 + g1 beta + g2 beta^2 with
    g0 = (1-a) A1 + a P - U
    g1 = (1-a)(A2 - 2 A1) - a P + U - V/2
    g2 = (1-a)(A1 - A2 + A3/4)
  where A1 = h(2s-s^2), A2 = h(s+t-st), A3 = h(2t-t^2),
  P = h(min(2s,1/2)), U = h(s), V = h(t), a = alpha.
- G(0,0) = 0 EXACTLY (the Bernoulli(c) law: every entropy vanishes).
  This is a genuine tight point of the inequality, not a failure:
  the corner bound below proves G >= 0 on [0,delta]^2 with equality
  only at (0,0). Everywhere else the margin is positive; the global
  minimum on D2 \ {(0,0)} is ~ +7.6e-6 at s = t ~ 0.329418 (the
  diagonal point, where case 2 collapses to the atomic law at
  a = amax(s); at c_test = c* - 5.5e-6 that atomic value is lifted
  from its c* tangency value 0 to ~7.6e-6 -- the session-1 scan's
  +1.5e-8 was at c = c*, not at c_test).

Method:
- CORNER [0,delta]^2, delta = 1e-3: write h(x) = x log2(1/x) + r(x),
  r(x) = (1-x) log2(1/(1-x)), with x(1-x)/ln2 <= r(x) <= x/ln2
  (from x <= -ln(1-x) <= x/(1-x)). G = Lambda + R accordingly.
  Lambda is bounded below by the elementary estimates (all arguments
  in (0, 2 delta], s <= t, Ls = log2(1/s), Lt = log2(1/t),
  L_delta = log2(1/delta) <= Lt <= Ls):
    A1 := (2s-s^2) log2(1/(2s-s^2)) >= s(2-delta)(Ls - 1)
    A2 := (s+t-st) log2(1/(s+t-st)) >= (s+t)(1-delta)(Lt - 1)
    A3 := (2t-t^2) log2(1/(2t-t^2)) >= t(2-delta)(Lt - 1)
    A4 := 2s log2(1/(2s)) = 2s(Ls - 1)          [Emax, min(2s,1/2)=2s]
  Collecting (gamma = (1-a)(1-beta) beta (1-delta),
  kappa = (1-beta) - (1-a)(1-beta)^2 (2-delta) - 2 a (1-beta),
  K1 = (1-a)(1-beta)^2 (2-delta) + 2 a (1-beta),
  Theta = gamma + (1-a)(beta^2/4)(2-delta) - beta/2,
  Phi = gamma + (1-a)(beta^2/4)(2-delta)):
    Lambda >= s[(gamma-kappa) L_delta - gamma - K1]
              - kappa * t/(e ln 2)
              + t[Theta * L_delta - Phi]
  using Ls = Lt + log2(t/s), s log2(t/s) <= t/(e ln 2)
  (max of x log2(1/x) on (0,1] is 1/(e ln 2), at x = 1/e), and
  gamma - kappa > 0. R is bounded below by
    R >= (1/ln2) ( s[(1-2delta) PS - (1-beta)]
                   + t[(1-2delta) PT - beta/2] ),
  PS = (1-a)(1-beta)^2 (2-delta) + gamma + 2 a (1-beta),
  PT = gamma + (1-a)(beta^2/4)(2-delta).
  All constants are interval-evaluated over beta in
  [beta(delta,delta), beta(0,0)] and alpha in its interval; the
  corner is certified iff (gamma-kappa)_lo > 0, Theta_lo > 0 and
  both final braces (with the R coefficients added) have lower
  bound >= 0. Then G >= s * s_brace + t * t_brace >= 0 on the box.
- ELSEWHERE: adaptive interval subdivision of the rectangle, boxes
  classified against D2 by exact polygon-clipped area; mean-value
  form evaluation (composed partial derivatives), falling back to
  the direct Horner form on boxes touching s = 0 (h' unbounded).
"""
from mpmath import iv

import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from case1_certificate import _lo, _hi, h_iv, hp_iv, h_iv_safe, min2_iv


def make_G2(c_test_s, alpha_interval):
    C = iv.mpf([c_test_s, c_test_s])
    ALPHA = iv.mpf([alpha_interval[0], alpha_interval[1]])

    def beta_range(s, t):
        """Exact range of beta over a box (decreasing in both args)."""
        b_lo = 2 * (C - _hi(s)) / (1 + _hi(t) - 2 * _hi(s))
        b_hi = 2 * (C - _lo(s)) / (1 + _lo(t) - 2 * _lo(s))
        return iv.mpf([max(0.0, _lo(b_lo)), min(1.0, _hi(b_hi))])

    def q_iv(x):
        """2x - x^2 in monotone form 1 - (1-x)^2 (naive interval
        evaluation of 2x - x^2 dips below 0 on wide boxes)."""
        return 1 - (1 - x) ** 2

    def a2_iv(s, t):
        """s + t - s t in monotone form 1 - (1-s)(1-t)."""
        return 1 - (1 - s) * (1 - t)

    def coeffs(s, t):
        A1 = h_iv_safe(q_iv(s))
        A2 = h_iv_safe(a2_iv(s, t))
        A3 = h_iv_safe(q_iv(t))
        P = h_iv_safe(min2_iv(s))
        U = h_iv_safe(s)
        V = h_iv_safe(t)
        g0 = (1 - ALPHA) * A1 + ALPHA * P - U
        g1 = (1 - ALPHA) * (A2 - 2 * A1) - ALPHA * P + U - V / 2
        g2 = (1 - ALPHA) * (A1 - A2 + A3 / 4)
        return g0, g1, g2

    def _clip(s, t):
        """Clip a box to the domain closure {t >= s}: in-domain points
        have s <= min(s_hi, t_hi) and t >= max(t_lo, s_lo), so enclosures
        over the clipped box are valid for the in-domain part (and keep
        every h' argument positive when s_lo > 0)."""
        s = iv.mpf([repr(_lo(s)), repr(min(_hi(s), _hi(t)))])
        t = iv.mpf([repr(max(_lo(t), _lo(s))), repr(_hi(t))])
        return s, t

    def G_direct(s, t):
        s, t = _clip(s, t)
        beta = beta_range(s, t)
        g0, g1, g2 = coeffs(s, t)
        return (g2 * beta + g1) * beta + g0

    def G_iv(s, t):
        """Mean-value form enclosure; G_direct on boxes touching s = 0."""
        if _lo(s) == 0:
            return G_direct(s, t)
        s, t = _clip(s, t)
        s1, s2, t1, t2 = _lo(s), _hi(s), _lo(t), _hi(t)
        sc, tc = (s1 + s2) / 2, (t1 + t2) / 2
        sm = iv.mpf([repr(sc), repr(sc)])
        tm = iv.mpf([repr(tc), repr(tc)])
        bc = 2 * (C - sm) / (1 + tm - 2 * sm)
        g0c, g1c, g2c = coeffs(sm, tm)
        Gc = (g2c * bc + g1c) * bc + g0c
        beta_box = beta_range(s, t)
        den = 1 + t - 2 * s
        beta_s = 2 * (2 * C - 1 - t) / den ** 2
        beta_t = -2 * (C - s) / den ** 2
        a1 = q_iv(s)
        a2 = a2_iv(s, t)
        a3 = q_iv(t)
        A1s = hp_iv(a1) * (2 - 2 * s)
        A2s = hp_iv(a2) * (1 - t)
        A2t = hp_iv(a2) * (1 - s)
        A3t = hp_iv(a3) * (2 - 2 * t)
        if s2 <= 0.25:
            sfac = iv.mpf([2, 2])
        elif s1 >= 0.25:
            sfac = iv.mpf([0, 0])
        else:
            sfac = iv.mpf([0, 2])
        Ps = hp_iv(min2_iv(s)) * sfac
        Us = hp_iv(s)
        Vt = hp_iv(t)
        g0b, g1b, g2b = coeffs(s, t)
        fac = g1b + 2 * g2b * beta_box
        g0s = (1 - ALPHA) * A1s + ALPHA * Ps - Us
        g1s = (1 - ALPHA) * (A2s - 2 * A1s) - ALPHA * Ps + Us
        g1t = (1 - ALPHA) * A2t - Vt / 2
        g2s = (1 - ALPHA) * (A1s - A2s)
        g2t = (1 - ALPHA) * (A3t / 4 - A2t)
        Gs = g0s + g1s * beta_box + g2s * beta_box ** 2 + fac * beta_s
        Gt = g1t * beta_box + g2t * beta_box ** 2 + fac * beta_t
        ds = iv.mpf([repr(s1 - sc), repr(s2 - sc)])
        dt = iv.mpf([repr(t1 - tc), repr(t2 - tc)])
        return Gc + Gs * ds + Gt * dt

    return G_iv


def corner_certificate(c_test_s="0.38234",
                       alpha_interval=("0.035606980437448",
                                       "0.035606980437449"),
                       delta=1e-3, iv_dps=40):
    iv.dps = iv_dps
    C = iv.mpf([c_test_s, c_test_s])
    A = iv.mpf([alpha_interval[0], alpha_interval[1]])
    D = iv.mpf([repr(delta), repr(delta)])
    LN2 = iv.log(2)
    Ld = iv.log(1 / D) / LN2                      # log2(1/delta), thin
    # beta range over the corner box (decreasing in s and t)
    b_lo = 2 * (C - D) / (1 + D - 2 * D)          # beta(delta, delta)
    b_hi = 2 * C                                  # beta(0, 0)
    B = iv.mpf([_lo(b_lo), _hi(b_hi)])
    W = 1 - B                                     # (1 - beta) range
    gam = (1 - A) * W * B * (1 - D)
    kap = W - (1 - A) * W ** 2 * (2 - D) - 2 * A * W
    K1 = (1 - A) * W ** 2 * (2 - D) + 2 * A * W
    Theta = gam + (1 - A) * B ** 2 / 4 * (2 - D) - B / 2
    Phi = gam + (1 - A) * B ** 2 / 4 * (2 - D)
    PS = (1 - A) * W ** 2 * (2 - D) + gam + 2 * A * W
    PT = gam + (1 - A) * B ** 2 / 4 * (2 - D)
    Rs = ((1 - 2 * D) * PS - W) / LN2
    Rt = ((1 - 2 * D) * PT - B / 2) / LN2
    s_brace = (gam - kap) * Ld - gam - K1 + Rs
    t_brace = Theta * Ld - Phi - kap / (iv.exp(1) * LN2) + Rt
    out = {
        "delta": delta,
        "L_delta": [_lo(Ld), _hi(Ld)],
        "beta_range": [_lo(B), _hi(B)],
        "gamma_interval": [_lo(gam), _hi(gam)],
        "kappa_interval": [_lo(kap), _hi(kap)],
        "gamma_minus_kappa_lo": _lo(gam - kap),
        "K1_interval": [_lo(K1), _hi(K1)],
        "Theta_interval": [_lo(Theta), _hi(Theta)],
        "Phi_interval": [_lo(Phi), _hi(Phi)],
        "R_s_coeff_interval": [_lo(Rs), _hi(Rs)],
        "R_t_coeff_interval": [_lo(Rt), _hi(Rt)],
        "s_brace_interval": [_lo(s_brace), _hi(s_brace)],
        "t_brace_interval": [_lo(t_brace), _hi(t_brace)],
        "corner_certified": bool(_lo(gam - kap) > 0 and _lo(Theta) > 0
                                 and _lo(s_brace) >= 0
                                 and _lo(t_brace) >= 0),
    }
    return out


def _clip_area(s1, s2, t1, t2):
    """Exact area of [s1,s2]x[t1,t2] cap {t >= s} (polygon clip)."""
    poly = [(s1, t1), (s2, t1), (s2, t2), (s1, t2)]

    def clip(poly):
        out = []
        n = len(poly)
        for i in range(n):
            x0, y0 = poly[i]
            x1, y1 = poly[(i + 1) % n]
            d0, d1 = y0 - x0, y1 - x1
            if d1 >= 0:
                if d0 < 0:
                    f = d0 / (d0 - d1)
                    out.append((x0 + f * (x1 - x0), y0 + f * (y1 - y0)))
                out.append((x1, y1))
            elif d0 >= 0:
                f = d0 / (d0 - d1)
                out.append((x0 + f * (x1 - x0), y0 + f * (y1 - y0)))
        return out

    poly = clip(poly)
    area = 0.0
    for i in range(len(poly)):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % len(poly)]
        area += x0 * y1 - x1 * y0
    return abs(area) / 2


def subdivide_case2(G_iv, c_test, delta, max_boxes=2000000,
                    min_width=2e-6, init_ns=16, init_nt=8):
    """Adaptive subdivision of [0,c]x[0,1/2]; area accounting against
    the triangular domain D2 = {t >= s}. The corner cell
    [0,delta]x[0,delta] is credited to the analytic corner bound."""
    cs = float(c_test)
    s_edges = [0.0, delta] + [delta + (cs - delta) * i / init_ns
                              for i in range(1, init_ns + 1)]
    t_edges = [0.0, delta] + [delta + (0.5 - delta) * j / init_nt
                              for j in range(1, init_nt + 1)]
    stack = [(s_edges[i], s_edges[i + 1], t_edges[j], t_edges[j + 1])
             for i in range(len(s_edges) - 1)
             for j in range(len(t_edges) - 1)]
    total_area = cs / 2 - cs ** 2 / 2
    cert_area, corner_area, outside_area = 0.0, 0.0, 0.0
    unresolved, n_boxes = [], 0
    min_cert_lo = 1e9
    while stack and n_boxes < max_boxes:
        s1, s2, t1, t2 = stack.pop()
        n_boxes += 1
        ia = _clip_area(s1, s2, t1, t2)
        if ia == 0.0:
            outside_area += (s2 - s1) * (t2 - t1)
            continue
        if s2 <= delta and t2 <= delta:
            corner_area += ia
            continue

        def split(s1, s2, t1, t2):
            if (s2 - s1) >= (t2 - t1):
                m = (s1 + s2) / 2
                return [(s1, m, t1, t2), (m, s2, t1, t2)]
            m = (t1 + t2) / 2
            return [(s1, s2, t1, m), (s1, s2, m, t2)]

        G = G_iv(iv.mpf([repr(s1), repr(s2)]), iv.mpf([repr(t1), repr(t2)]))
        if G is not None and _lo(G) >= 0:
            cert_area += ia
            min_cert_lo = min(min_cert_lo, _lo(G))
        elif (s2 - s1) < min_width and (t2 - t1) < min_width:
            unresolved.append([s1, s2, t1, t2,
                                 None if G is None else [_lo(G), _hi(G)]])
        else:
            stack += split(s1, s2, t1, t2)
    leftover_area = sum(_clip_area(s1, s2, t1, t2)
                         for s1, s2, t1, t2 in stack)
    unres_area = sum(_clip_area(u[0], u[1], u[2], u[3]) for u in unresolved)
    return {
        "domain": "0 <= s <= c, s <= t <= 0.5, c = %s" % c_test,
        "total_domain_area": total_area,
        "boxes_evaluated": n_boxes,
        "certified_area_fraction_excluding_corner": cert_area / total_area,
        "corner_area_fraction": corner_area / total_area,
        "outside_domain_area_counted": outside_area,
        "unresolved_count": len(unresolved),
        "unresolved_area_fraction": unres_area / total_area,
        "unresolved_boxes": unresolved[:50],
        "leftover_unprocessed_count": len(stack),
        "leftover_area_fraction": leftover_area / total_area,
        "min_certified_G_lower_bound_subdivision": min_cert_lo,
        "fully_certified": bool(unresolved == [] and len(stack) == 0),
    }


def run_case2(iv_dps=30, c_test_s="0.38234",
              alpha_interval=("0.035606980437448", "0.035606980437449"),
              delta=1e-3, max_boxes=2000000, min_width=2e-6):
    corner = corner_certificate(c_test_s, alpha_interval, delta=delta,
                                  iv_dps=40)
    iv.dps = iv_dps
    G_iv = make_G2(c_test_s, alpha_interval)
    sub = subdivide_case2(G_iv, c_test_s, delta, max_boxes=max_boxes,
                          min_width=min_width)
    out = {"corner": corner, "subdivision": sub}
    out["case2_fully_certified"] = bool(corner["corner_certified"]
                                        and sub["fully_certified"])
    return out
