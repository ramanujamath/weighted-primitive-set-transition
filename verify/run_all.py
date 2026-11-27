"""Run every certificate and the numerical cross-check; exit nonzero on failure.

    python3 run_all.py          # about 5 minutes on one core

Logs are written to outputs/.
"""
import subprocess
import sys
import time

SCRIPTS = ["check_lemmas.py", "check_appendix_A.py", "check_appendix_C.py",
           "check_appendix_D.py"]
failed = []
for s in SCRIPTS:
    t = time.time()
    print(f"=== {s}", flush=True)
    r = subprocess.run([sys.executable, s])
    print(f"=== {s}: {'ok' if r.returncode == 0 else 'FAILED'} ({time.time() - t:.0f}s)\n", flush=True)
    if r.returncode != 0:
        failed.append(s)
print("=== crosscheck_numeric.py (floating point, not a proof)", flush=True)
with open("outputs/crosscheck_numeric.txt", "w") as f:
    subprocess.run([sys.executable, "crosscheck_numeric.py"], stdout=f)
print(open("outputs/crosscheck_numeric.txt").read())
if failed:
    print("FAILED:", ", ".join(failed))
    sys.exit(1)
print("All certificates verified.")
