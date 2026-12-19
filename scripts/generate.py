"""Recompute D from scratch. Compare by default, never overwrite a table."""
import argparse
import csv
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from coefficients import generate, load


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--order", type=int, default=26)
    cmd.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1))
    cmd.add_argument("--output", type=Path, help="create a new CSV instead of comparing")
    args = cmd.parse_args()
    if args.output and args.output.exists():
        cmd.error("choose a new output path")
    rows = generate(args.order, args.jobs)
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["n", "j", "D_n_j"])
            for n, row in enumerate(rows):
                writer.writerows((n, j, c) for j, c in enumerate(row))
        if load(args.output) != rows:
            raise ArithmeticError("CSV round trip failed")
    elif rows != load()[:args.order+1]:
        raise ArithmeticError("different from D.csv or order exceeds table")
    print(f"orders=1..{args.order}, coefficients={sum(map(len, rows))}, "
          f"positive={sum(c > 0 for row in rows for c in row)}")
    print("table verified" if not args.output else "new table verified")


if __name__ == "__main__":
    main()
