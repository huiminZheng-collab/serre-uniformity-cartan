"""Make a separate working copy of the collected level-73 proof for bash replay.sh 73."""
import argparse
from pathlib import Path
import shutil
import subprocess

PIN = "e713c3ff48163c4f59357b260868720b4204297b"
ROOT = Path(__file__).resolve().parents[1]
PDFS = {"EP.pdf", "HLLMP.pdf", "HY.pdf", "Jaswal.pdf"}


def git(*args):
    return subprocess.check_output(["git", *map(str, args)], text=True).strip()


def prepare(target):
    target = target.resolve()
    if target == ROOT or target.is_relative_to(ROOT) or target.exists():
        raise SystemExit("Choose a new directory outside the repository.")
    if git("-C", ROOT, "rev-parse", "--verify", PIN + "^{commit}") != PIN:
        raise SystemExit("The historical commit is required. Use a full Git clone.")
    source = ROOT / "replay/73/proof73"
    paths = git("-C", ROOT, "ls-files", "-z", "--", "replay/73/proof73").split("\0")
    target.mkdir(parents=True, exist_ok=False)
    for name in filter(None, paths):
        original = ROOT / name
        relative = original.relative_to(source)
        if original.is_symlink() or not original.resolve().is_relative_to(source):
            raise SystemExit(f"Unrecognized source file {name}")
        dest = target / relative
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(original, dest)
    checkout = target / "evidence/source"
    git("clone", "--quiet", "--local", "--no-checkout", ROOT, checkout)
    git("-C", checkout, "-c", "core.autocrlf=false", "checkout", "--quiet", "--detach", PIN)
    if git("-C", checkout, "rev-parse", "HEAD") != PIN:
        raise SystemExit("Wrong input revision")

    # Exclude the four reference PDFs from the input manifest in the copy only.
    manifest = target / "height/evidence.sha256"
    lines = manifest.read_bytes().splitlines(keepends=True)
    names = [line.decode().strip().split("  ", 1)[1] for line in lines]
    if {name for name in names if name.endswith(".pdf")} != PDFS:
        raise SystemExit("Unexpected list of references")
    manifest.write_bytes(b"".join(line for line, name in zip(lines, names) if name not in PDFS))
    # The fifth reference appears only in the list of files to hash after computation.
    rank = target / "rank/replay.sh"
    body = rank.read_bytes()
    old = b" logs/*.json sources/Dogra.pdf > logs/manifest.sha256"
    if body.count(old) != 1:
        raise SystemExit("Review the rank driver before proceeding")
    rank.write_bytes(body.replace(old, b" logs/*.json > logs/manifest.sha256"))
    print("Prepared", target, "with pinned inputs", PIN)
    print("In this copy, run bash replay.sh 73 on Linux.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    prepare(parser.parse_args().target)
