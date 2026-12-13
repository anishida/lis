#!/usr/bin/env python3
"""Convert a symmetric CalculiX matrixstorage .sti/.con export to Matrix Market.

The native writer emits one-based row, column, value, sorted by column
then row, with the upper triangle and every diagonal. No RHS is present.
Only that format is supported. No assumption of positive definiteness.
Two passes and constant auxiliary storage; no NumPy/SciPy dependency.
"""
import argparse
import math
from pathlib import Path
import tempfile
import os


def entries(stream):
    previous = (0, 0)
    for lineno, line in enumerate(stream, 1):
        fields = line.split()
        if not fields:
            continue
        if len(fields) != 3:
            raise ValueError(f"line {lineno}: expected row column value")
        row, col = map(int, fields[:2])
        value = float(fields[2].replace("D", "E").replace("d", "e"))
        if row < 1 or col < row or col > 2147483647 or not math.isfinite(value):
            raise ValueError(f"line {lineno}: invalid upper-triangle entry")
        if (col, row) <= previous:
            raise ValueError(f"line {lineno}: duplicate or unsorted entry")
        previous = (col, row)
        yield row, col, value


def convert(source, output):
    if source.resolve() == output.resolve():
        raise ValueError("input and output must be different files")
    count = diag = rows = 0
    with source.open("r", encoding="ascii") as stream:
        for row, col, value in entries(stream):
            rows = col
            count += 1
            if row == col:
                diag += 1
        if not rows or diag != rows or 2 * count - diag > 2147483647:
            raise ValueError("missing diagonal, empty matrix, or int32 CSR limit exceeded")
        stream.seek(0)
        # Write lower triangle as specified by Matrix Market symmetry.
        output.parent.mkdir(parents=True, exist_ok=True)
        name = None
        try:
            with tempfile.NamedTemporaryFile(mode="w", encoding="ascii", dir=output.parent,
                                             delete=False) as target:
                name = target.name
                target.write("%%MatrixMarket matrix coordinate real symmetric\n")
                target.write(f"{rows} {rows} {count}\n")
                copied = 0
                for row, col, value in entries(stream):
                    target.write(f"{col} {row} {value:.17g}\n")
                    copied += 1
                if copied != count:
                    raise ValueError("input changed during conversion")
            os.replace(name, output)
            name = None
        finally:
            if name is not None:
                os.unlink(name)
    return rows, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows, entries_count = convert(args.source, args.output)
    print(f"Converted {rows} rows, {entries_count} stored symmetric entries")


if __name__ == "__main__":
    main()
