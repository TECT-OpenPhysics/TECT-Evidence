"""Compare standalone exact calculations with the public result."""
import json
from pathlib import Path
import subprocess
import sys

base = Path(__file__).resolve().parent
expected = json.loads((base/"expected.json").read_bytes())
actual = json.loads(subprocess.check_output([sys.executable, "-B", str(base/"check.py")]))
if actual != expected:
    raise SystemExit("Public algebra differs from expected.json")
print("PASS: exact loop and energy identities match expected.json")
