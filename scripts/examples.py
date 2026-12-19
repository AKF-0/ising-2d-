"""Verify the published intervals or write a fresh table."""
import argparse
import csv
import io
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pressure import bounds, endpoints
from coefficients import load


def example(params):
    u, z, n = params
    a, b = bounds(load(), u, z, n)
    return [u, z, n, *endpoints(a), *endpoints(b)]


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--output", type=Path, help="create a new CSV instead of comparing")
    args = cmd.parse_args()
    cases = [(Q(1, j), z, n) for j in (2, 4, 10)
             for z in (Q(1), Q(1, 2)) for n in (10, 26)]
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["u", "z", "N", "cheb_lo", "cheb_hi", "moment_lo", "moment_hi"])
    with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
        writer.writerows(pool.map(example, cases))
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="") as dest:
            dest.write(stream.getvalue())
    elif stream.getvalue() != (ROOT / "results" / "examples.csv").read_text(encoding="utf-8"):
        raise ArithmeticError("intervals differ from examples.csv")
    print(f"{len(cases)} pairs of pressure intervals " + ("written" if args.output else "verified"))


if __name__ == "__main__":
    main()
