# An interval-arithmetic verification of the Yu and Cambie bound c = 0.38234 for the union-closed sets problem

Draft note, 2026-12-08. Not yet published. Companion code and data:
this repository.

## Abstract

We verify, by interval arithmetic, the reduced inequalities that
underlie the union-closed sets bound of Yu and Cambie at the explicit
constant c = 0.38234. Following Cambie (arXiv:2212.12500), Sawin's
Question 2 reduces, after Cambie's support reductions, to a finite list
of entropy inequalities in the regimes of his Sec. 3.3 and Sec. 3.4. We
enclose the Yu and Cambie constant c* in the interval
[0.3823455333667023, 0.38234553336670307] and certify every reduced
inequality at c = 0.38234 < c*: the atomic regime on its whole range,
including an analytic treatment of the tangential strip near b = 0, and
both cases of Sec. 3.4, including an analytic corner bound at the tight
Bernoulli point of case 2. All certificates are produced by the code in
this repository and are confirmed by independent checkers written on
separate code paths. This is a verification of a known bound, not a new
bound: nothing here improves the published constant, and nothing here
proves the union-closed conjecture.

## 1. Claim

CERTIFIED (interval-rigorous, modulo Cambie's paper reductions
Sec. 3.1 to Sec. 3.3 taken as given, and Sec. 3.4's formulas): every
regime of Sawin's Question 2 at c_test = 0.38234 with alpha in
[0.035606980437448, 0.035606980437449]: the atomic regime on the whole
b range, Sec. 3.4 case 1, and Sec. 3.4 case 2. In short: 0.38234
rigorous end-to-end given Cambie's reductions.

Scope sentence (must accompany the claim): this certifies, by interval
arithmetic, all the reduced inequalities of Cambie arXiv:2212.12500
Sec. 3.3 to Sec. 3.4 at c = 0.38234 < c*, with c* enclosed in
[0.3823455333667023, 0.38234553336670307], taking Cambie's
Sec. 3.1 to Sec. 3.2 support-reduction lemmas and Yu's Proposition 2.1
on their published paper proofs, which this project has not re-proved.

## 2. Background

The union-closed sets conjecture (Frankl) asks whether, in any finite
union-closed family other than the empty family alone, some element
lies in at least half of the sets. Yu (arXiv:2212.00658), building on
Sawin's coupling formulation, obtained the explicit constant
c* approximately 0.3823455333667, and Cambie (arXiv:2212.12500)
revisited and completed the argument. The value c* is defined by
closed formulas: with h the binary entropy function, b is the larger
root of F(b) = h(b)(2 - h(b)) - h((1-b)^2) = 0, a = (1 - h(b))/(2 -
h(b)), and c* = a + (1 - a)b. Cambie's Sec. 3.1 and Sec. 3.2 reduce the
problem to the regimes analysed in Sec. 3.3 (the atomic regime) and
Sec. 3.4 (two further cases, the two-point case p = r and the
three-element case built from Yu's laws Q_{1,t}). In the papers, parts
of these regime inequalities rest on numerical checks. This note
replaces those checks, at the slightly smaller test constant
c = 0.38234, with interval-arithmetic certificates.

## 3. Method

All computations use mpmath interval arithmetic. Each component writes
a run record (command, parameters, seed, environment, results), and
each is confirmed by an independent checker that shares no code path
with the tool it checks.

1. Enclosure of c* (run_interval.py, Part A). A sign change of F is
   certified on the bracket [0.3294547385030369, 0.3294547385030370],
   and F'(b) > 0 is certified on all of [0.25, 0.45] (64 subdivided
   boxes, minimum lower bound 0.01172), so the root in the bracket is
   unique there. Interval evaluation of Cambie's closed forms then
   gives c* in [0.3823455333667023, 0.38234553336670307], width
   7.8e-16. Hence c_test = 0.38234 < c* is certified.
2. Atomic regime (run_interval.py, Part B, and run_strip.py). For
   fixed b the functional is exactly quadratic in a and opens upwards,
   so by Cambie's Sec. 3.3 it suffices to check the clipped vertex
   value a_eff(b). Adaptive interval subdivision over b in
   [0.005, 0.38234] certifies the inequality on 44,311 boxes with
   minimum certified lower bound +4.47e-10 and no unresolved boxes.
   The strip b in (0, 0.005], where the functional tends to 0
   tangentially, is treated separately: interval subdivision on
   [1e-5, 0.005] (173 boxes, minimum certified lower bound +8.196e-8)
   plus an analytic tail on (0, 1e-5], where two sufficient brackets
   derived from the elementary bounds x log2(1/x) <= h(x) <=
   x log2(1/x) + x/ln 2 are evaluated in interval arithmetic at
   b = 1e-5 and give lower bounds +0.5973969556 and +21.3633056398.
3. Sec. 3.4 case 1, p = r (run_case1.py). Mean-value-form interval
   evaluation with longest-side bisection over the domain
   {0 <= u <= c, c <= v <= 1/2}: 7,406 boxes, certified area fraction
   1.0, minimum certified lower bound +4.136e-7. The diagonal corner,
   where u = v = c, is closed by an analytic Lipschitz bound (corner
   lower bound +4.493e-4).
4. Sec. 3.4 case 2 (run_case2.py). Mean-value-form interval evaluation
   over {0 <= s <= c, s <= t <= 1/2}: 12,627 boxes, certified area
   fraction 1.0, minimum certified lower bound +5.98e-8 at the diagonal
   minimum. The corner box [0, 1e-3]^2 around the tight Bernoulli
   point (0,0), the one exact equality case of the inequality, is
   closed analytically: interval-evaluated constants give
   gamma - kappa >= +0.06004 and Theta >= +0.07165, hence G >= 0 on
   the corner box with equality only at (0,0).
5. Numerical reproduction (run_reproduce.py). The constants b1, b2,
   a*, c* and alpha* are recomputed at 50-digit precision and agree
   with Cambie's published values; float64 grid scans of the reduced
   families are included as orientation. This component is numerical
   evidence only and carries no rigorous weight.

The independent checkers (check_reproduction.py, check_session2.py,
check_case2.py) re-derive the quantities they test on separate code
paths: float64 bisection and finite differences, direct-form (rather
than Horner-form) evaluations of the functionals, independent
re-derivation of the strip brackets from the entropy bounds, and seeded
random spot checks. Each prints OVERALL PASS only if every one of its
checks passes.

## 4. How to reproduce

Requires Python 3.12 and mpmath 1.4.1 (see requirements.txt).

```
python run_reproduce.py
python run_interval.py
python run_strip.py
python run_case1.py --min-width 2e-6
python run_case2.py
python check_session2.py --strip-dir runs/<strip record> --case1-dir runs/<case1 record> --seed 20261128
python check_case2.py --case2-dir runs/<case2 record> --seed 20261128
```

The original session 1 to 3 run records are in examples/. A
fresh-environment re-run performed on 2026-12-08, in a clean Python
3.12.3 environment with mpmath 1.4.1, reproduced all five results
files byte for byte, with every checker printing OVERALL PASS; the
full record, including environment, commands and SHA-256 hashes, is in
verification/FRESH-RERUN-2026-12-08.md.

## 5. Scope limits

- This is a verification of a known bound, not a new bound. It does
  not prove the union-closed conjecture, and it does not improve the
  Yu and Cambie constant.
- Taken on paper proof, not re-proved here: Cambie's Sec. 3.1 to
  Sec. 3.2 support-reduction lemmas and the Sec. 3.3 to Sec. 3.4
  reduction structure itself; Yu's Proposition 2.1 beneath them. The
  certificates cover exactly the reduced inequalities, given those
  reductions.
- The certified test constant is c = 0.38234, strictly below c*. The
  certificates have margin everywhere except near the case 2 diagonal
  minimum, whose true margin scales like 1.37 (c* - c_test), so
  pushing the test constant toward c* raises the subdivision cost; no
  claim is made at c = c*.
- A stronger constant, about 0.38271, appears in the literature (Liu,
  arXiv:2306.08824). In Liu's own Theorem 13 that value is numerical
  and conditional on two hypotheses that were verified only
  numerically. It is not a rigorous result, it is not certified here,
  and no Liu material is part of this package.

## References

- S. Cambie, Revisiting the union-closed set conjecture,
  arXiv:2212.12500.
- H. Yu, arXiv:2212.00658.
- W. Sawin, Question 2.
- S. Liu, arXiv:2306.08824 (cited only for the conditional numerical
  value discussed in Sec. 5).
