"""Interval-arithmetic certificate tool (mpmath iv): Part A rigorous enclosure of c* via Cambie's closed forms; Part B adaptive-subdivision verification of the atomic-regime inequality at explicit c_test/alpha. See STATUS.md for exact labelling of what is and is not certified."""
from mpmath import iv


def _lo(x):
    return float(x.a)


def _hi(x):
    return float(x.b)


def h_iv(x):
    return -(x * iv.log(x) + (1 - x) * iv.log(1 - x)) / iv.log(2)


def F_iv(b):
    return h_iv(b) * (2 - h_iv(b)) - h_iv((1 - b) ** 2)


def Fp_iv(b):
    def hp(x):
        return iv.log((1 - x) / x) / iv.log(2)
    return hp(b) * (2 - 2 * h_iv(b)) + 2 * (1 - b) * hp((1 - b) ** 2)


def run_certificate(iv_dps=40, bracket=("0.3294547385030369", "0.3294547385030370"),
                    fprime_boxes=64, c_test_s="0.38234",
                    alpha_interval=("0.035606980437448", "0.035606980437449"),
                    b_start=0.005, max_boxes=60000, min_width=2e-7):
    iv.dps = iv_dps
    out = {}
    # ---- Part A ----
    Flo = F_iv(iv.mpf([bracket[0], bracket[0]]))
    Fhi = F_iv(iv.mpf([bracket[1], bracket[1]]))
    out["F(thin at b_lo)"] = [_lo(Flo), _hi(Flo)]
    out["F(thin at b_hi)"] = [_lo(Fhi), _hi(Fhi)]
    assert _hi(Flo) < 0 < _lo(Fhi), "sign change not certified"
    min_Fp = 1e9
    for i in range(fprime_boxes):
        a_ = 0.25 + 0.20 * i / fprime_boxes
        b_ = 0.25 + 0.20 * (i + 1) / fprime_boxes
        v = Fp_iv(iv.mpf([repr(a_), repr(b_)]))
        min_Fp = min(min_Fp, _lo(v))
    out["min_lower_bound_Fprime_on_[0.25,0.45]"] = min_Fp
    assert min_Fp > 0, "monotonicity not certified"
    b_iv = iv.mpf([bracket[0], bracket[1]])
    hb_iv = h_iv(b_iv)
    a_iv = (1 - hb_iv) / (2 - hb_iv)
    c_iv = a_iv + (1 - a_iv) * b_iv
    out["b2_enclosure"] = [_lo(b_iv), _hi(b_iv)]
    out["a_enclosure"] = [_lo(a_iv), _hi(a_iv)]
    out["c_star_enclosure"] = [_lo(c_iv), _hi(c_iv)]
    out["c_star_enclosure_width"] = _hi(c_iv) - _lo(c_iv)

    # ---- Part B ----
    C_TEST = iv.mpf([c_test_s, c_test_s])
    ALPHA = iv.mpf([alpha_interval[0], alpha_interval[1]])
    assert _hi(C_TEST) < _lo(c_iv), "c_test must be below enclosed c*"
    c_test = float(c_test_s)

    def Gmin_iv(b):
        hb = h_iv(b)
        H2 = h_iv(1 - (1 - b) ** 2)  # h(2b-b^2), monotone form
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

    stack = [(b_start, c_test)]
    certified_len, unresolved, leftover = 0.0, [], []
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
    total = c_test - b_start
    out["partB_c_test"] = c_test
    out["partB_alpha_interval"] = [_lo(ALPHA), _hi(ALPHA)]
    out["partB_domain_b"] = [b_start, c_test]
    out["partB_boxes_evaluated"] = n_boxes
    out["partB_certified_length_fraction"] = certified_len / total
    out["partB_min_certified_G_lower_bound"] = min_cert_lo
    out["partB_unresolved_boxes"] = unresolved[:50]
    out["partB_unresolved_count"] = len(unresolved)
    out["partB_leftover_unprocessed"] = leftover[:50]
    out["partB_NOT_certified"] = "b in [0, 0.005) strip (tangential b->0 limit) and any unresolved/leftover boxes above"
    return out
