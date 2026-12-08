"""Entry point: reproduce the Yu/Cambie constant + scans, write a run record, run the independent checker (reproduce mode)."""
import argparse, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "tools"))
from coupling_optimizer import compute_constants, run_scans
from runrecord import RunRecord


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dps", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261128)
    ap.add_argument("--scan-nb", type=int, default=900)
    ap.add_argument("--scan-na", type=int, default=60)
    ap.add_argument("--scan-n", type=int, default=320)
    args = ap.parse_args()

    rec = RunRecord(HERE, "reproduce",
                    {"dps": args.dps, "scan_nb": args.scan_nb,
                     "scan_na": args.scan_na, "scan_n": args.scan_n},
                    args.seed, [sys.executable] + sys.argv)
    consts = compute_constants(args.dps)
    floats = consts.pop("_floats")
    scans = run_scans(floats["c"], floats["alpha"], args.scan_nb, args.scan_na, args.scan_n)
    results = {"constants_mpmath_NUMERICAL": consts,
               "float64_scans_NUMERICAL_ONLY": scans}
    rec.write_json("results.json", results)
    log = json.dumps(results, indent=2, default=str)
    rec.write_text("stdout.log", log + "\n")
    print(log)

    chk = subprocess.run([sys.executable, os.path.join(HERE, "check_reproduction.py"),
                          "--reproduce-dir", rec.dir, "--seed", str(args.seed)],
                         capture_output=True, text=True)
    rec.write_text("check_stdout.log", chk.stdout + chk.stderr)
    print(chk.stdout)
    print("RUN_RECORD:", rec.dir)
    return 0 if chk.returncode == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
