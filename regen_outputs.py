"""Regenerate the pinned outputs (record verdicts, self-test output) as UTF-8 with LF line endings."""
import subprocess
import sys

for args, out in (([sys.executable, "check.py", "example_e90.json"], "record_verdict_e90.json"),
                  ([sys.executable, "check.py", "example_e70.json"], "record_verdict_e70.json"),
                  ([sys.executable, "check.py", "--selftest"], "selftest_output.txt")):
    r = subprocess.run(args, capture_output=True, text=True, encoding="utf-8")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(r.stdout)
    print(out, "exit", r.returncode)
