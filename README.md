# Union-Closed: interval certification of the Yu/Cambie constant at c = 0.38234

A reproducible verification package. It certifies, by interval
arithmetic, all the reduced inequalities of Cambie (arXiv:2212.12500)
Sec. 3.3 and Sec. 3.4 at c = 0.38234, given Cambie's reductions.

This is a verification of a known bound, not a new bound. It does not
prove the union-closed conjecture, and it does not improve any published
constant.

## The claim, stated precisely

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

## What is in the package

- `tools/` the certificate code.
  - `coupling_optimizer.py` the Yu/Cambie constants at arbitrary
    precision, plus float64 scans of the reduced families (numerical).
  - `interval_certificate.py` Part A (interval enclosure of c*) and
    Part B (atomic-regime subdivision on b in [0.005, 0.38234]).
  - `strip_certificate.py` the b in (0, 0.005] strip: interval
    subdivision on [1e-5, 0.005] plus an analytic tail on (0, 1e-5].
  - `case1_certificate.py` Sec. 3.4 case 1 (p = r): mean-value-form
    interval subdivision plus an analytic corner bound.
  - `case2_certificate.py` Sec. 3.4 case 2 (the Yu Q_{1,t} form):
    mean-value-form interval subdivision plus an analytic corner bound
    at the tight Bernoulli point (0,0).
  - `runrecord.py` run-record writer (command, parameters and seed,
    environment, logs, artifacts).
- Five entry points, each writing a run record under `runs/`:
  `run_reproduce.py`, `run_interval.py`, `run_strip.py`,
  `run_case1.py`, `run_case2.py`.
- Three independent checkers, on separate code paths from the tools:
  `check_reproduction.py` (float64 only: own bisection, finite
  differences, seeded spot checks), `check_session2.py` (strip and
  case 1), `check_case2.py` (case 2). Each prints OVERALL PASS or FAIL.
- `examples/` the original session 1 to 3 run records (2026-11-28 to
  2026-11-29), as worked examples of the expected outputs.
- `verification/` the fresh-environment re-run of 2026-12-08: full run
  records under `verification/runs/`, and the gate record
  `verification/FRESH-RERUN-2026-12-08.md` with environment, commands,
  per-checker verdicts, and SHA-256 hashes. All five fresh results
  files are byte-identical to the records in `examples/`.
- `NOTE.md` a short draft note stating the claim, the method, how to
  reproduce, and the scope limits.
- `requirements.txt` the single dependency, mpmath 1.4.1.

## How to reproduce

Requires Python 3.12 and mpmath 1.4.1.

```
python3 -m venv venv
venv/bin/pip install -r requirements.txt
venv/bin/python run_reproduce.py
venv/bin/python run_interval.py
venv/bin/python run_strip.py
venv/bin/python run_case1.py --min-width 2e-6
venv/bin/python run_case2.py
venv/bin/python check_session2.py --strip-dir runs/<strip record> --case1-dir runs/<case1 record> --seed 20261128
venv/bin/python check_case2.py --case2-dir runs/<case2 record> --seed 20261128
```

run_reproduce.py and run_interval.py run check_reproduction.py
themselves and save its output as check_stdout.log in their records.
The verification succeeds when every checker prints OVERALL PASS and
the numbers match the records in examples/ (in the 2026-12-08 re-run
the results files matched byte for byte).

## Scope limits

- Taken on paper proof, not re-proved here: Cambie's Sec. 3.1 to
  Sec. 3.2 support-reduction lemmas and the Sec. 3.3 to Sec. 3.4
  reduction structure; Yu's Proposition 2.1 beneath them.
- The numerical parts (the 50-digit constant computation and the
  float64 grid scans in run_reproduce.py) are evidence and orientation
  only. The rigorous content is the interval certificates.
- A stronger constant, about 0.38271, appears in the literature (Liu,
  arXiv:2306.08824). In Liu's own Theorem 13 that value is numerical
  and conditional on two hypotheses that were verified only
  numerically. It is not a rigorous result, it is not certified here,
  and no Liu material is part of this package.

## References

- S. Cambie, Revisiting the union-closed set conjecture,
  arXiv:2212.12500. (Reductions and formulas verified here; code
  reference github.com/StijnCambie/UCconjecture.)
- H. Yu, arXiv:2212.00658. (Proposition 2.1 and the coupling
  construction.)
- W. Sawin, Question 2 (the reduced problem this package certifies
  regimes of).
- S. Liu, arXiv:2306.08824. (Cited only for the conditional numerical
  value discussed under Scope limits.)
