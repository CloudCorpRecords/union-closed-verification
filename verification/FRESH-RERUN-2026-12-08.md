# Fresh-environment re-run record, 2026-12-08

Purpose: the ship gate for this package. All five entry points and all
three independent checkers were re-run from a clean copy of the package
code in a fresh Python environment. The gate is every checker printing
OVERALL PASS with the project STATUS numbers reproduced.

## Environment

- Machine: Linux 7.0.0-44-generic, x86_64, glibc 2.39
- Python: 3.12.3 (fresh venv, created for this run)
- mpmath: 1.4.1 (installed from requirements.txt into the venv)
- Working copy: a clean copy of this package's code files (tools/,
  run_*.py, check_*.py, requirements.txt) in a scratch directory, so no
  state from the original project folder could leak into the run.
- Seed: 20261128 (the project seed, default in every entry point)

## Commands, in order

```
python run_reproduce.py
python run_interval.py
python run_strip.py
python run_case1.py --min-width 2e-6
python run_case2.py
python check_session2.py --strip-dir runs/20261208-182739-strip --case1-dir runs/20261208-182739-case1 --seed 20261128
python check_case2.py --case2-dir runs/20261208-182805-case2 --seed 20261128
```

run_reproduce.py and run_interval.py invoke check_reproduction.py
themselves and save its output as check_stdout.log inside their run
records. The check_session2.py output was saved as check_stdout.log in
both the strip and the case1 records (it is one combined log covering
both sections); the check_case2.py output was saved as check_stdout.log
in the case2 record. The run records are in verification/runs/.

## Verdicts

| Step | Checker | Result |
| --- | --- | --- |
| run_reproduce.py | check_reproduction.py (reproduce mode) | OVERALL PASS, 14 PASS, 0 FAIL |
| run_interval.py | check_reproduction.py (full mode) | OVERALL PASS, 22 PASS, 0 FAIL |
| run_strip.py + run_case1.py | check_session2.py | OVERALL PASS, 17 PASS (9 strip, 8 case 1), 0 FAIL |
| run_case2.py | check_case2.py | OVERALL PASS, 17 PASS, 0 FAIL |

## Key numbers reproduced

- c* enclosure [0.3823455333667023, 0.38234553336670307], width
  7.77e-16 (STATUS session 1, Part A).
- Atomic regime, b in [0.005, 0.38234]: 44,311 boxes, certified length
  fraction 1.0, zero unresolved, min certified G lower bound
  +4.472708697641421e-10 (STATUS session 1, Part B).
- Strip b in [1e-5, 0.005]: 173 boxes, certified fraction 1.0, min
  certified G lower bound +8.196e-8; analytic tail brackets B2 lower
  bound +0.5973969556, B1 lower bound +21.3633056398 (STATUS S2.1).
- Case 1: 7,406 boxes, certified area fraction 1.0 including the corner,
  corner lower bound +4.493e-4, min certified G lower bound +4.136e-7
  (STATUS S2.2).
- Case 2: 12,627 boxes, certified area fraction 1.0 including the
  corner, corner constants gamma minus kappa at least +0.06004 and
  Theta at least +0.07165, min certified G lower bound +5.98e-8
  (STATUS S3.2).

All five fresh results.json files are byte-identical to the historical
session 1 to 3 run records included in examples/. The gate passes.

## SHA-256 hashes

Code:

```
f7637e4ad5e0a32569d29a8e97d624dac44ec0e4448810355d86a3295b5f5609  run_case1.py
18728489b49abb5889f4daf3adc9ce6e8b039f1fa712962227e33cc9f5230e2f  run_case2.py
8e9fa375e16fe3a54cb3ede7fd3f1f47cd97b40a627ac4f97060c89d36532215  run_interval.py
7ce4de0ae7377223fab4915449aed75e0ba30e19ad7b27b607d8f78c0e05f8de  run_reproduce.py
cc752dfd816e2094069d4f8540f6ece3997750f7eeb0bbc52888ff12832a4968  run_strip.py
acf8ce4f71ada938e27a6b1570b4ed144f77317a1c368d440daf4d9ad6411633  check_case2.py
9a1f0942a743290f3ba41b588f008fe50eb9b8a76b5f652511b8fac1c6ec92a0  check_reproduction.py
20a6ed519ae2a7acd6108ccb6408a5b8d527674472a086ad67130ef1ee00ea73  check_session2.py
f370107c8c372bcbd9b019ff7c3a866410469ba821922005c3337c41257b98fd  tools/case1_certificate.py
05b1137224e031d021993f7866cacfa30df363cdde134dbaa2db5641d5293e5e  tools/case2_certificate.py
a787f42f26e5444b6cc79cbb2e21e5b7cd853fadb9c4c70f3c29cc37637786ff  tools/coupling_optimizer.py
594278d0ed4b26199d9a2f11d6ef0268079b8975498ba98e0adc24bc006bf3fa  tools/interval_certificate.py
f4a4479162770f9d0a04516d920d84f6993d0975f250d66fe1b178544c533573  tools/runrecord.py
08bcea7c6c09da9a8a4def5c92842c14206543784da3e1ad0205a2cc80856e44  tools/strip_certificate.py
```

Fresh run artifacts:

```
6b67922dc3bd5aba484575ed2045e71c50a6279c8e212f939978fc8f6514f651  verification/runs/20261208-182710-reproduce/results.json
17f4e9f8612b3245824ab26ccf438c97fed4b0e8dad6c74f788896bcd9b297c0  verification/runs/20261208-182713-interval/results.json
9e249fb1f2ab04c13e903184f93bf940ac5e9e2e8e51ac86ee7f39664d0cd750  verification/runs/20261208-182739-case1/results.json
5c340ed7628ed05a7e624ac6ba77c2cdc967e4df80f943820089335d83f01557  verification/runs/20261208-182739-strip/results.json
ba3b2da9b7f3fa10b0530160169f7e957eef7e77fe348e092508bad04810577b  verification/runs/20261208-182805-case2/results.json
c3531dd5742bf44336d8f7a2cc9f4c87ba71c9142bbf6967d362463365071d19  verification/runs/20261208-182710-reproduce/check_stdout.log
6c01e7d371cc31599692b92813b8ea8691045ddeda00e394dc54f08db6ad7dc2  verification/runs/20261208-182713-interval/check_stdout.log
a15c1da7ce1b7acde527ea89508637249382be74f807cbc837aa0e3440fe1454  verification/runs/20261208-182739-case1/check_stdout.log
a15c1da7ce1b7acde527ea89508637249382be74f807cbc837aa0e3440fe1454  verification/runs/20261208-182739-strip/check_stdout.log
f4c7e820daab37c8bed6e424b187ef658c7c0e2e7eb103e56f36d32fc8c6e849  verification/runs/20261208-182805-case2/check_stdout.log
```

(The strip and case1 check logs are identical files because
check_session2.py emits one combined log for both records.)
