"""Replay the level-79 local pipeline; existing atomic chunks are verified and reused."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(script, log, *args):
    command = [sys.executable, "-B", "-X", "utf8", str(ROOT / script), *map(str, args)]
    print("+", " ".join(command), flush=True)
    with (ROOT / log).open("w", encoding="utf-8") as fp:
        subprocess.run(command, cwd=ROOT, stdout=fp, stderr=subprocess.STDOUT, check=True)


if not __debug__:
    raise RuntimeError("run without -O")

run("direct79.py", "direct79.out")
run("multiplicity79.py", "multiplicity79.out")
run("cartan79.py", "cartan317.out", 317)
run("sieve79.py", "sieve317.out", 317)
run("audit79.py", "audit.out", 317)
run("report79.py", "report79.out")
print("REPLAY_OK", flush=True)
