"""Entry point (Session 2): atomic-regime strip certificate on b in (0, 0.005]:
interval subdivision on [b1, 0.005] + analytic tail on (0, b1]. Writes a run
record per REPRODUCIBILITY.md."""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "tools"))
from strip_certificate import run_strip
from runrecord import RunRecord


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iv-dps", type=int, default=40)
    ap.add_argument("--seed", type=int, default=20261128)
    ap.add_argument("--c-test", default="0.38234")
    ap.add_argument("--alpha-lo", default="0.035606980437448")
    ap.add_argument("--alpha-hi", default="0.035606980437449")
    ap.add_argument("--b1", type=float, default=1e-5)
    ap.add_argument("--b-split", type=float, default=0.005)
    ap.add_argument("--max-boxes", type=int, default=2000000)
    ap.add_argument("--min-width", type=float, default=1e-9)
    args = ap.parse_args()

    rec = RunRecord(HERE, "strip",
                    {"iv_dps": args.iv_dps, "c_test": args.c_test,
                     "alpha_interval": [args.alpha_lo, args.alpha_hi],
                     "b1": args.b1, "b_split": args.b_split,
                     "max_boxes": args.max_boxes, "min_width": args.min_width},
                    args.seed, [sys.executable] + sys.argv)
    out = run_strip(iv_dps=args.iv_dps, c_test_s=args.c_test,
                    alpha_interval=(args.alpha_lo, args.alpha_hi),
                    b1=args.b1, b_split=args.b_split,
                    max_boxes=args.max_boxes, min_width=args.min_width)
    rec.write_json("results.json", out)
    log = json.dumps(out, indent=2, default=str)
    rec.write_text("stdout.log", log + "\n")
    print(log)
    print("RUN_RECORD:", rec.dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
