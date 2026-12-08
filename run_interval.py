"""Entry point: interval-arithmetic certificate (Part A enclosure of c*, Part B atomic-regime verification), write a run record, run the independent checker (full mode if a reproduce record exists)."""
import argparse, glob, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "tools"))
from interval_certificate import run_certificate
from runrecord import RunRecord


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iv-dps", type=int, default=40)
    ap.add_argument("--seed", type=int, default=20261128)
    ap.add_argument("--c-test", default="0.38234")
    ap.add_argument("--alpha-lo", default="0.035606980437448")
    ap.add_argument("--alpha-hi", default="0.035606980437449")
    ap.add_argument("--b-start", type=float, default=0.005)
    ap.add_argument("--max-boxes", type=int, default=60000)
    ap.add_argument("--min-width", type=float, default=2e-7)
    args = ap.parse_args()

    rec = RunRecord(HERE, "interval",
                    {"iv_dps": args.iv_dps, "c_test": args.c_test,
                     "alpha_interval": [args.alpha_lo, args.alpha_hi],
                     "b_start": args.b_start, "max_boxes": args.max_boxes,
                     "min_width": args.min_width},
                    args.seed, [sys.executable] + sys.argv)
    out = run_certificate(iv_dps=args.iv_dps, c_test_s=args.c_test,
                          alpha_interval=(args.alpha_lo, args.alpha_hi),
                          b_start=args.b_start, max_boxes=args.max_boxes,
                          min_width=args.min_width)
    rec.write_json("results.json", out)
    log = json.dumps(out, indent=2, default=str)
    rec.write_text("stdout.log", log + "\n")
    print(log)

    cmd = [sys.executable, os.path.join(HERE, "check_reproduction.py"),
           "--interval-dir", rec.dir, "--seed", str(args.seed)]
    reps = sorted(glob.glob(os.path.join(HERE, "runs", "*-reproduce")))
    if reps:
        cmd += ["--reproduce-dir", reps[-1]]
    chk = subprocess.run(cmd, capture_output=True, text=True)
    rec.write_text("check_stdout.log", chk.stdout + chk.stderr)
    print(chk.stdout)
    print("RUN_RECORD:", rec.dir)
    return 0 if chk.returncode == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
