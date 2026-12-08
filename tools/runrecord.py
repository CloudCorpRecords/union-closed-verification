"""Run-record helper: creates runs/<timestamp>-<label>/ with command, params+seed, env, logs, artifacts (REPRODUCIBILITY.md standard)."""
import datetime, importlib.metadata, json, os, platform, sys


class RunRecord:
    def __init__(self, project_root, label, params, seed, argv):
        ts = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        self.dir = os.path.join(project_root, "runs", f"{ts}-{label}")
        os.makedirs(self.dir, exist_ok=True)
        self.write_text("command.txt", " ".join(argv) + "\n")
        p = dict(params)
        p["seed"] = seed
        self.write_json("params.json", p)
        env = {
            "python_version": sys.version,
            "python_executable": sys.executable,
            "platform": platform.platform(),
            "mpmath_version": importlib.metadata.version("mpmath"),
        }
        self.write_json("env.json", env)

    def write_text(self, name, text):
        with open(os.path.join(self.dir, name), "w", encoding="utf-8") as f:
            f.write(text)

    def write_json(self, name, obj):
        self.write_text(name, json.dumps(obj, indent=2, default=str))
