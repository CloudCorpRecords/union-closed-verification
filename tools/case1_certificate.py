"""Session-2 interval certificate for Cambie Sec. 3.4 case 1 (p = r).

Case 1 (Cambie arXiv:2212.12500 Sec. 3.4, Yu's notation): the joint law is
(1-beta) Q_{u,u} + beta Q_{v,v} with 0 <= u < c < v <= 1/2 and
beta = (c-u)/(v-u) (mean exactly c). With Sawin's Question 2 functional at
the given alpha, the quantity to certify >= 0 on the whole domain
D = {0 <= u <= c, c <= v <= 1/2} is

  G(u,v) = (1-alpha) * Eiid + alpha * Ediag - Eh,
  Eiid   = (1-beta)^2 h(2u-u^2) + 2 beta (1-beta) h(u+v-uv) + beta^2 h(2v-v^2),
  Ediag  = (1-beta) h(min(2u,1/2)) + beta h(min(2v,1/2)),
  Eh     = (1-beta) h(u) + beta h(v).

Degenerate edges: v = c forces beta = 1 and u = c forces beta = 0; both are
the point mass at c, with value G_pt(c) = (1-alpha) h(2c-c^2) + alpha - h(c)
(Ediag = h(1/2) = 1 there). The infimum of G on D is G_pt(c) (numerically
~8.757e-4 at c = 0.38234; the corner bound below proves positivity near the
edges' meeting point, subdivision proves it elsewhere).

Method:
- CORNER: on B_s = [c-s, c] x [c, c+s] (s <= 0.1), Ediag = 1 exactly
  (u, v >= 1/4), and with L1 = max |h'| on [c-s, c+s], L2 = max |h'| on
  [2c-c^2-3s, 2c-c^2+3s] (both enclosed by interval evaluation of
  h'(x) = log2((1-x)/x)):
    |Eh - h(c)| <= 3 L1 s        (Eh = h(u) + beta (h(v)-h(u)), beta <= 1)
    |Eiid - h(2c-c^2)| <= 3 L2 s (Eiid is a convex combination of h at
       arguments within 3s of 2c-c^2: |2u-u^2 - (2c-c^2)| <= 2s,
       |u+v-uv - (2c-c^2)| <= s(2+2c+s) <= 3s, |2v-v^2 - (2c-c^2)| <= 2s)
  hence G >= G_pt_lo - [(1-alpha) 3 L2 + 3 L1] s on B_s, all constants
  interval-enclosed. Certified iff that lower bound is >= 0.
- ELSEWHERE: adaptive interval subdivision of D \\ B_s. beta is enclosed by
  interval division and clipped to [0,1] (valid: beta in [0,1] on D).
  Boxes touching the diagonal v = u (only possible at the corner, since
  u <= c <= v) are subdivided until their corner part lies inside B_s.
- h at argument intervals touching 0: for an interval [0, t], t <= 1/2,
  h([0,t]) = [0, h(t)] by monotonicity of h on [0, 1/2] (h(0) = 0);
  for t > 1/2 the trivial enclosure [0, 1] is used (subdivision shrinks it).
"""
from mpmath import iv


def _lo(x):
    return float(x.a)


def _hi(x):
    return float(x.b)


def h_iv(x):
    return -(x * iv.log(x) + (1 - x) * iv.log(1 - x)) / iv.log(2)


def hp_iv(x):
    """h'(x) = log2((1-x)/x), interval evaluation (monotone, hence tight)."""
    return iv.log((1 - x) / x) / iv.log(2)


def h_iv_safe(x):
    """Enclosure of h over an interval x subset of [0, 0.75].

    For lo > 0 uses the mean-value form h(x) in h(mid) + h'(x)(x - mid):
    naive interval evaluation of -(x log x + (1-x) log(1-x))/log 2 loses a
    factor ~3-6 per call because the two terms' derivatives nearly cancel,
    which compounds badly over the 7 h-calls in G. The mean-value form is
    first-order optimal (width ~ |h'| * width(x)).
    For lo = 0 uses monotonicity of h on [0, 1/2] (h(0) = 0)."""
    lo, hi = _lo(x), _hi(x)
    if lo > 0:
        mid = (lo + hi) / 2
        xm = iv.mpf([repr(mid), repr(mid)])
        return h_iv(xm) + hp_iv(x) * (x - xm)
    if hi <= 0.5:
        return iv.mpf([0.0, _hi(h_iv(iv.mpf([repr(hi), repr(hi)])))])
    return iv.mpf([0.0, 1.0])


def min2_iv(x):
    """Enclosure of min(2x, 1/2) over interval x."""
    lo, hi = _lo(x), _hi(x)
    if hi <= 0.25:
        return 2 * x
    if lo >= 0.25:
        return iv.mpf(["0.5", "0.5"])
    return iv.mpf([repr(2 * lo), "0.5"])


def make_G(c_test_s, alpha_interval):
    C = iv.mpf([c_test_s, c_test_s])
    ALPHA = iv.mpf([alpha_interval[0], alpha_interval[1]])

    def beta_range(u, v):
        """Exact range of beta(u,v) = (c-u)/(v-u) over a box: beta is
        decreasing in u (d/du = (c-v)/(v-u)^2 <= 0 as v >= c) and decreasing
        in v (d/dv = -(c-u)/(v-u)^2 <= 0), so the range is
        [beta(u_hi, v_hi), beta(u_lo, v_lo)] via thin corner evaluations.
        (Naive interval division loses the shared-u correlation and is
        ~20x wider near the v = c edge.)"""
        if _lo(v) - _hi(u) <= 0:
            return None
        b_lo = (C - _hi(u)) / (_hi(v) - _hi(u))
        b_hi = (C - _lo(u)) / (_lo(v) - _lo(u))
        return iv.mpf([max(0.0, _lo(b_lo)), min(1.0, _hi(b_hi))])

    def coeffs(u, v):
        """Interval coefficients of G as a quadratic in beta (depend only
        on (u, v)), plus the h-term values. G = g0 + g1 beta + g2 beta^2."""
        A = h_iv_safe(2 * u - u ** 2)
        B = h_iv_safe(u + v - u * v)
        Cc = h_iv_safe(2 * v - v ** 2)
        P = h_iv_safe(min2_iv(u))
        Q = h_iv_safe(min2_iv(v))
        U = h_iv_safe(u)
        V = h_iv_safe(v)
        g0 = (1 - ALPHA) * A + ALPHA * P - U
        g1 = (1 - ALPHA) * 2 * (B - A) + ALPHA * (Q - P) - (V - U)
        g2 = (1 - ALPHA) * (A - 2 * B + Cc)
        return g0, g1, g2

    def G_direct(u, v):
        """Direct Horner evaluation (used on the u = 0 edge, where h' is
        unbounded and the mean-value form does not apply)."""
        beta = beta_range(u, v)
        if beta is None:
            return None
        g0, g1, g2 = coeffs(u, v)
        return (g2 * beta + g1) * beta + g0

    def G_iv(u, v):
        """Mean-value form: G(box) subset of G(centre) + Gu (u - uc) +
        Gv (v - vc), with interval enclosures of the composed partial
        derivatives. Falls back to G_direct on boxes touching u = 0."""
        beta_box = beta_range(u, v)
        if beta_box is None:
            return None  # box touches diagonal: subdivide / corner
        if _lo(u) == 0:
            return G_direct(u, v)
        u1, u2, v1, v2 = _lo(u), _hi(u), _lo(v), _hi(v)
        uc, vc = (u1 + u2) / 2, (v1 + v2) / 2
        ucm = iv.mpf([repr(uc), repr(uc)])
        vcm = iv.mpf([repr(vc), repr(vc)])
        # centre value (thin)
        bc = (C - ucm) / (vcm - ucm)
        g0c, g1c, g2c = coeffs(ucm, vcm)
        Gc = (g2c * bc + g1c) * bc + g0c
        # derivative enclosures over the box
        den = v - u
        beta_u = (C - v) / den ** 2
        beta_v = -(C - u) / den ** 2
        a1 = 2 * u - u ** 2
        a2 = u + v - u * v
        a3 = 2 * v - v ** 2
        a4 = min2_iv(u)
        A_u = hp_iv(a1) * (2 - 2 * u)
        B_u = hp_iv(a2) * (1 - v)
        B_v = hp_iv(a2) * (1 - u)
        Cc_v = hp_iv(a3) * (2 - 2 * v)
        if u2 <= 0.25:
            a4u = iv.mpf([2, 2])
        elif u1 >= 0.25:
            a4u = iv.mpf([0, 0])
        else:
            a4u = iv.mpf([0, 2])
        P_u = hp_iv(a4) * a4u
        U_u = hp_iv(u)
        V_v = hp_iv(v)
        g0b, g1b, g2b = coeffs(u, v)
        fac = g1b + 2 * g2b * beta_box
        g0u = (1 - ALPHA) * A_u + ALPHA * P_u - U_u
        g1u = 2 * (1 - ALPHA) * (B_u - A_u) - ALPHA * P_u + U_u
        g1v = 2 * (1 - ALPHA) * B_v - V_v
        g2u = (1 - ALPHA) * (A_u - 2 * B_u)
        g2v = (1 - ALPHA) * (Cc_v - 2 * B_v)
        Gu = g0u + g1u * beta_box + g2u * beta_box ** 2 + fac * beta_u
        Gv = g1v * beta_box + g2v * beta_box ** 2 + fac * beta_v
        du = iv.mpf([repr(u1 - uc), repr(u2 - uc)])
        dv = iv.mpf([repr(v1 - vc), repr(v2 - vc)])
        return Gc + Gu * du + Gv * dv

    return G_iv


def corner_certificate(c_test_s="0.38234",
                       alpha_interval=("0.035606980437448", "0.035606980437449"),
                       s=1e-4, iv_dps=40):
    iv.dps = iv_dps
    c = iv.mpf([c_test_s, c_test_s])
    A_lo = iv.mpf([alpha_interval[0], alpha_interval[0]])
    A_hi = iv.mpf([alpha_interval[1], alpha_interval[1]])
    # G_pt with alpha as an interval: (1-ALPHA) h(2c-c^2) + ALPHA * 1 - h(c)
    ALPHA = iv.mpf([alpha_interval[0], alpha_interval[1]])
    Gpt = (1 - ALPHA) * h_iv(2 * c - c ** 2) + ALPHA - h_iv(c)
    hp1 = hp_iv(iv.mpf([repr(float(c_test_s) - s), repr(float(c_test_s) + s)]))
    L1 = max(abs(_lo(hp1)), abs(_hi(hp1)))
    mid = 2 * float(c_test_s) - float(c_test_s) ** 2
    hp2 = hp_iv(iv.mpf([repr(mid - 3 * s), repr(mid + 3 * s)]))
    L2 = max(abs(_lo(hp2)), abs(_hi(hp2)))
    K = (1 - float(alpha_interval[0])) * 3 * L2 + 3 * L1
    margin = _lo(Gpt) - K * s
    return {
        "s": s,
        "G_pt_enclosure": [_lo(Gpt), _hi(Gpt)],
        "L1_max_abs_hprime_near_c": L1,
        "L2_max_abs_hprime_near_2c-c2": L2,
        "K_lipschitz": K,
        "corner_lower_bound": margin,
        "corner_certified": bool(margin >= 0),
    }


def subdivide_case1(G_iv, c_test, s_corner, s_cert=None, max_boxes=600000,
                    min_width=5e-6, init_nu=16, init_nv=8):
    """Adaptive subdivision of D \\ B_s. Containment is tested against
    s_cert (>= s_corner, the radius at which the corner Lipschitz bound is
    certified); intersection is tested against s_corner. Taking
    s_cert = s_corner + 2*min_width guarantees no corner-straddle box can
    remain unresolved: a box meeting B_{s_corner} with both side lengths
    < min_width lies inside B_{s_cert}."""
    if s_cert is None:
        s_cert = s_corner
    cs = float(c_test)
    u_edges = [cs * i / init_nu for i in range(init_nu + 1)]
    v_edges = [cs + (0.5 - cs) * j / init_nv for j in range(init_nv + 1)]
    stack = [(u_edges[i], u_edges[i + 1], v_edges[j], v_edges[j + 1])
             for i in range(init_nu) for j in range(init_nv)]
    total_area = cs * (0.5 - cs)
    corner_area = s_cert * s_cert

    def in_corner(u1, u2, v1, v2):
        return u1 >= cs - s_cert and u2 <= cs and v1 >= cs and v2 <= cs + s_cert

    def hits_corner(u1, u2, v1, v2):
        return u2 > cs - s_corner and u1 < cs and v1 < cs + s_corner and v2 > cs

    cert_area, corner_cert_area = 0.0, 0.0
    unresolved, n_boxes = [], 0
    min_cert_lo = 1e9
    while stack and n_boxes < max_boxes:
        u1, u2, v1, v2 = stack.pop()
        n_boxes += 1
        area = (u2 - u1) * (v2 - v1)
        if in_corner(u1, u2, v1, v2):
            corner_cert_area += area
            continue
        def split(u1, u2, v1, v2):
            # longest-side bisection (2 children)
            if (u2 - u1) >= (v2 - v1):
                mu = (u1 + u2) / 2
                return [(u1, mu, v1, v2), (mu, u2, v1, v2)]
            mv = (v1 + v2) / 2
            return [(u1, u2, v1, mv), (u1, u2, mv, v2)]

        if hits_corner(u1, u2, v1, v2):
            if (u2 - u1) < min_width and (v2 - v1) < min_width:
                unresolved.append([u1, u2, v1, v2, "corner-straddle"])
                continue
            stack += split(u1, u2, v1, v2)
            continue
        G = G_iv(iv.mpf([repr(u1), repr(u2)]), iv.mpf([repr(v1), repr(v2)]))
        if G is not None and _lo(G) >= 0:
            cert_area += area
            min_cert_lo = min(min_cert_lo, _lo(G))
        elif (u2 - u1) < min_width and (v2 - v1) < min_width:
            unresolved.append([u1, u2, v1, v2,
                                 None if G is None else [_lo(G), _hi(G)]])
        else:
            stack += split(u1, u2, v1, v2)
    leftover_area = sum((u2 - u1) * (v2 - v1) for u1, u2, v1, v2 in stack)
    unres_area = sum((u2 - u1) * (v2 - v1) for u1, u2, v1, v2, *_ in unresolved)
    return {
        "domain": "u in [0, c], v in [c, 0.5], c = %s" % c_test,
        "total_area": total_area,
        "boxes_evaluated": n_boxes,
        "certified_area_fraction_excluding_corner": cert_area / total_area,
        "corner_area_fraction": corner_cert_area / total_area,
        "corner_area_expected": corner_area / total_area,
        "unresolved_count": len(unresolved),
        "unresolved_area_fraction": unres_area / total_area,
        "unresolved_boxes": unresolved[:50],
        "leftover_unprocessed_count": len(stack),
        "leftover_area_fraction": leftover_area / total_area,
        "min_certified_G_lower_bound_subdivision": min_cert_lo,
        "fully_certified": bool(unresolved == [] and len(stack) == 0),
    }


def run_case1(iv_dps=30, c_test_s="0.38234",
              alpha_interval=("0.035606980437448", "0.035606980437449"),
              s_corner=1e-4, max_boxes=600000, min_width=5e-6):
    s_cert = s_corner + 2 * min_width
    corner = corner_certificate(c_test_s, alpha_interval, s=s_cert,
                                  iv_dps=40)
    corner["s_corner_subdivision"] = s_corner
    iv.dps = iv_dps
    G_iv = make_G(c_test_s, alpha_interval)
    sub = subdivide_case1(G_iv, c_test_s, s_corner, s_cert=s_cert,
                          max_boxes=max_boxes, min_width=min_width)
    out = {"corner": corner, "subdivision": sub}
    out["case1_fully_certified"] = bool(corner["corner_certified"]
                                        and sub["fully_certified"])
    return out
