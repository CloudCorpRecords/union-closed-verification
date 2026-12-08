"""Session-2 strip certificate for the atomic regime, b in (0, b_split].

Two parts (see STATUS.md Session 2 for labelling):
(A) INTERVAL: the session-1 Part B product-box enclosure (Cambie arXiv:2212.12500
    Sec. 3.3: for fixed b, G(a) is quadratic in a opening upwards; the a-box
    [max(0,min(a*_lo,amax_lo)), min(amax_hi,max(a*_hi,0))] always contains the
    graph of a_eff(b)=clip(a*(b),0,amax(b)), so an interval evaluation of G
    over the product box is a valid lower bound for min_a G) run on
    b in [b1, b_split] with b_split = 0.005 (session 1 covered [0.005, c]).
(B) ANALYTIC TAIL on (0, b1]: two single-variable brackets, evaluated with
    interval arithmetic at b = b1 (both brackets are of the form P*L - Q with
    L = log2(1/b) >= log2(1/b1) and P > 0, hence minimised at b = b1).
    Uses only the elementary bounds, for x in (0, 1/2]:
        x*log2(1/x) <= h(x) <= x*log2(1/x) + x/ln 2
    (from h(x) = x log2(1/x) + (1-x) log2(1/(1-x)) and
     x <= -ln(1-x) <= x/(1-x), the integral bounds for -ln(1-x)).
    B1 (vertex): a*(b) >= amax(b) on (0, b1], i.e. with M = h(2b),
    H2 = h(2b-b^2):  2*alpha*M - h(b) + ((1-c)/(1-b))*2(1-alpha)*H2 >= 0.
    Then min over a in [0, amax] of G is at a = amax.
    B2 (value): G(amax(b), b) > 0 on (0, b1] via
    (1-amax) = (1-c)/(1-b), 1-2*amax >= 1-2c, H2 >= (2b-b^2)(L-1),
    M >= 2b(L-1), h(b) <= b*L + b/ln 2.
"""
from mpmath import iv


def _lo(x):
    return float(x.a)


def _hi(x):
    return float(x.b)


def h_iv(x):
    return -(x * iv.log(x) + (1 - x) * iv.log(1 - x)) / iv.log(2)


def make_Gmin(c_test_s, alpha_interval):
    """Product-box enclosure of min_{a in [0,amax]} G(a, b) over a b-interval.
    Same construction as session-1 interval_certificate.run_certificate Part B."""
    C_TEST = iv.mpf([c_test_s, c_test_s])
    ALPHA = iv.mpf([alpha_interval[0], alpha_interval[1]])

    def Gmin_iv(b):
        hb = h_iv(b)
        H2 = h_iv(1 - (1 - b) ** 2)  # h(2b-b^2)
        if _hi(b) <= 0.25:
            M = h_iv(2 * b)
        elif _lo(b) >= 0.25:
            M = iv.mpf([1, 1])
        else:
            M = h_iv(iv.mpf([repr(2 * _lo(b)), "0.5"]))
        a_star = 1 + (2 * ALPHA * M - hb) / (2 * (1 - ALPHA) * H2)
        amax = (C_TEST - b) / (1 - b)
        a_lo = max(0.0, min(_lo(a_star), _lo(amax)))
        a_hi = min(_hi(amax), max(_hi(a_star), 0.0))
        if a_hi < a_lo:
            a_lo = a_hi = max(0.0, min(_lo(amax), _hi(amax)))
        a = iv.mpf([repr(a_lo), repr(a_hi)])
        return (1 - ALPHA) * (1 - a) ** 2 * H2 + ALPHA * (1 - 2 * a) * M - (1 - a) * hb

    return Gmin_iv


def subdivide_strip(Gmin_iv, b_lo, b_hi, max_boxes=2000000, min_width=1e-9):
    stack = [(b_lo, b_hi)]
    certified_len, unresolved = 0.0, []
    min_cert_lo, n_boxes = 1e9, 0
    while stack and n_boxes < max_boxes:
        a_, b_ = stack.pop()
        n_boxes += 1
        G = Gmin_iv(iv.mpf([repr(a_), repr(b_)]))
        if _lo(G) >= 0:
            certified_len += b_ - a_
            min_cert_lo = min(min_cert_lo, _lo(G))
        elif b_ - a_ < min_width:
            unresolved.append([a_, b_, _lo(G), _hi(G)])
        else:
            m = (a_ + b_) / 2
            stack.append((a_, m))
            stack.append((m, b_))
    leftover = [[a_, b_] for a_, b_ in stack]
    total = b_hi - b_lo
    return {
        "domain_b": [b_lo, b_hi],
        "boxes_evaluated": n_boxes,
        "certified_length_fraction": min(1.0, certified_len / total) if total else 1.0,
        "min_certified_G_lower_bound": min_cert_lo,
        "unresolved_count": len(unresolved),
        "unresolved_boxes": unresolved[:50],
        "leftover_unprocessed_count": len(leftover),
        "leftover_unprocessed": leftover[:50],
    }


def analytic_tail(c_test_s="0.38234",
                  alpha_interval=("0.035606980437448", "0.035606980437449"),
                  b1=1e-5, iv_dps=40):
    """Evaluate brackets B1 (vertex) and B2 (value) at b = b1 with iv.
    Returns interval enclosures of P and (P*L - Q) for both; the tail is
    certified iff both P_lo > 0 and (P*L(b1) - Q)_lo > 0."""
    iv.dps = iv_dps
    C = iv.mpf([c_test_s, c_test_s])
    A_lo = iv.mpf([alpha_interval[0], alpha_interval[0]])
    A_hi = iv.mpf([alpha_interval[1], alpha_interval[1]])
    B1 = iv.mpf([repr(b1), repr(b1)])
    L = iv.log(1 / B1) / iv.log(2)          # log2(1/b1), thin
    inv_ln2 = 1 / iv.log(2)

    # ---- B2 (value at a = amax) ----
    # S = (1-alpha)(1-c)^2 (2-b) + 2 alpha (1-2c)   [coeff structure]
    # bracket = L*(S - T) - S - T/ln2,  T = (1-c)/(1-b)
    S_lo = (1 - A_hi) * (1 - C) ** 2 * (2 - B1) + 2 * A_lo * (1 - 2 * C)
    S_hi = (1 - A_lo) * (1 - C) ** 2 * 2 + 2 * A_hi * (1 - 2 * C)
    T_hi = (1 - C) / (1 - B1)
    P2 = S_lo - T_hi
    bracket2 = L * P2 - S_hi - T_hi * inv_ln2
    # ---- B1 (vertex >= amax) ----
    # S_V = 2(1-c)(1-alpha)(2-b) + 4 alpha ; bracket_V = L*(S_V - 1) - S_V - 1/ln2
    SV_lo = 2 * (1 - C) * (1 - A_hi) * (2 - B1) + 4 * A_lo
    SV_hi = 2 * (1 - C) * (1 - A_lo) * 2 + 4 * A_hi
    PV = SV_lo - 1
    bracketV = L * PV - SV_hi - inv_ln2
    return {
        "b1": b1,
        "L_at_b1": [_lo(L), _hi(L)],
        "B2_P_interval": [_lo(P2), _hi(P2)],
        "B2_bracket_interval": [_lo(bracket2), _hi(bracket2)],
        "B2_certified": bool(_lo(P2) > 0 and _lo(bracket2) > 0),
        "B1_P_interval": [_lo(PV), _hi(PV)],
        "B1_bracket_interval": [_lo(bracketV), _hi(bracketV)],
        "B1_certified": bool(_lo(PV) > 0 and _lo(bracketV) > 0),
        "tail_certified": bool(_lo(P2) > 0 and _lo(bracket2) > 0
                               and _lo(PV) > 0 and _lo(bracketV) > 0),
    }


def run_strip(iv_dps=40, c_test_s="0.38234",
              alpha_interval=("0.035606980437448", "0.035606980437449"),
              b1=1e-5, b_split=0.005, max_boxes=2000000, min_width=1e-9):
    iv.dps = iv_dps
    Gmin_iv = make_Gmin(c_test_s, alpha_interval)
    partA = subdivide_strip(Gmin_iv, b1, b_split,
                            max_boxes=max_boxes, min_width=min_width)
    partA["label"] = "INTERVAL (product-box enclosure, Cambie Sec. 3.3 reduction)"
    partB = analytic_tail(c_test_s, alpha_interval, b1, iv_dps=iv_dps)
    partB["label"] = "ANALYTIC TAIL (elementary h bounds + interval-evaluated brackets)"
    out = {"strip_interval_part": partA, "strip_analytic_tail": partB}
    out["strip_fully_certified"] = bool(
        partA["certified_length_fraction"] >= 1.0 - 1e-12
        and partA["unresolved_count"] == 0
        and partA["leftover_unprocessed_count"] == 0
        and partB["tail_certified"])
    return out
