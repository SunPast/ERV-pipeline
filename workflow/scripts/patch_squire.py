#!/usr/bin/env python3
"""Build a patched copy of the SQuIRE package used by the container image.

Why: stock `squire Count` separates unique from multi-mapping reads with

    awk 'FNR==NR{a[$4]++;next}!a[$4]{print $0}' dupe first

When `dupe` is empty -- a sample whose reads are all uniquely mapped, or where
no read pair falls within 500 bp -- awk sees only one input file, so FNR==NR is
true for every line of `first` and all of them are skipped. The unique bed ends
up empty and `uniquecount()` dies with ZeroDivisionError.

The fix replaces `FNR==NR` with `FILENAME==ARGV[1]`, which is equivalent when
the first file is non-empty and correct when it is empty.

This script copies the package out of the image into a writable directory and
patches the copy; the run then sets PYTHONPATH to that directory. Removing the
directory restores the stock behaviour.

Usage:
    patch_squire.py --apptainer /path/apptainer --sif /path/squire.sif
                    --dest results/_squire_patched
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

BUG = "FNR==NR"
FIX = "FILENAME==ARGV[1]"


def run(cmd):
    return subprocess.check_output(cmd, stderr=subprocess.STDOUT).decode().strip()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--apptainer", required=True)
    ap.add_argument("--sif", required=True)
    ap.add_argument("--dest", required=True)
    args = ap.parse_args()

    dest = os.path.abspath(args.dest)
    if os.path.exists(os.path.join(dest, "squire", "Count.py")):
        print(f"already patched: {dest}")
        return 0

    bind_root = os.path.dirname(dest.rstrip("/")) or "."
    tmp = f"{dest}.tmp.{os.getpid()}"
    container = [args.apptainer, "exec",
                 "--bind", f"{bind_root}:{bind_root}", args.sif]

    # 1. interpreter that has SQuIRE installed (from the `squire` entry point)
    interp = run(container + ["sh", "-c", "head -n1 $(command -v squire)"])
    interp = interp.lstrip("#!").strip()
    if not interp:
        raise SystemExit("cannot locate the squire interpreter in the image")

    # 2. package location inside the image
    src = run(container + [interp, "-c",
                           "import squire,os;print(os.path.dirname(squire.__file__))"])
    if not src:
        raise SystemExit("cannot locate the squire package in the image")

    # 3. copy into a private temp directory, patch, then publish atomically
    shutil.rmtree(tmp, ignore_errors=True)
    run(container + ["mkdir", "-p", f"{tmp}/squire"])
    run(container + ["cp", "-a", f"{src}/.", f"{tmp}/squire"])
    target = os.path.join(tmp, "squire", "Count.py")
    with open(target) as fh:
        text = fh.read()
    n = text.count(BUG)
    if n == 0 and FIX in text:
        print("image already carries the fix; nothing to patch")
    else:
        if n == 0:
            raise SystemExit(f"{target}: pattern {BUG} not found; refusing to patch")
        with open(target, "w") as fh:
            fh.write(text.replace(BUG, FIX))
        print(f"patched {n} occurrence(s) in {target}")

    os.makedirs(dest, exist_ok=True)
    if os.path.exists(os.path.join(dest, "squire")):
        shutil.rmtree(tmp, ignore_errors=True)          # another job won the race
    else:
        os.rename(os.path.join(tmp, "squire"), os.path.join(dest, "squire"))
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"ready: {dest}/squire")
    return 0


if __name__ == "__main__":
    sys.exit(main())
