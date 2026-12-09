#!/usr/bin/env python3
"""Markov chain: iterate v <- v * P until a steady state is found.

Tells you whether the sequence of vectors CONVERGES to one vector or
OSCILLATES (repeats a cycle of 2, 3, ... different vectors).

Usage:
    python main.py matrix.txt                  # matrix from a file
    python main.py matrix.txt --start C        # start in state C
    python main.py matrix.txt --start "0.2 0.8 0 0 0"
    python main.py matrix.txt --start uniform
    python main.py -m "0 1 | 1 0"              # inline matrix, rows separated by |
    python main.py --demo                      # the 5-state chain from the board
    python main.py                             # type the matrix, empty line to finish

Matrix file format: one row per line, numbers separated by spaces
(or ; or ,). Decimal comma (0,5), decimal point (0.5) and fractions
(1/3) are all accepted. Lines starting with # are ignored.
"""
import argparse
import sys
from collections import deque
from fractions import Fraction

MIN_CYCLE_AMPLITUDE = 1e-6   # a "real" oscillation has clearly different vectors

DEMO = [
    [0.5, 0.5, 0, 0, 0],
    [0.5, 0, 0.5, 0, 0],
    [0, 0, 1, 0, 0],
    [0, 0, 1 / 3, 1 / 3, 1 / 3],
    [0, 0, 0, 1, 0],
]


# ---------------------------------------------------------------- parsing
def parse_number(token):
    try:
        return float(Fraction(token.strip().replace(",", ".")))
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"cannot read '{token.strip()}' as a number")


def parse_row(line):
    line = line.strip()
    if ";" in line:
        tokens = line.split(";")
    elif len(line.split()) > 1:
        tokens = line.split()          # "0,5 0,5 0" -> decimal commas are fine
    else:
        tokens = line.split(",")       # "0.5,0.5,0"
    return [parse_number(t) for t in tokens if t.strip()]


def parse_matrix(lines):
    rows = [parse_row(l) for l in lines if l.strip() and not l.strip().startswith("#")]
    if not rows:
        raise ValueError("the matrix is empty")
    return rows


def make_labels(n):
    return [chr(65 + i) for i in range(n)] if n <= 26 else [f"S{i}" for i in range(n)]


def validate(P, labels, normalize):
    n = len(P)
    for i, row in enumerate(P):
        if len(row) != n:
            raise ValueError(f"row {i + 1} has {len(row)} values, expected {n} (the matrix must be square)")
        if any(x < 0 for x in row):
            raise ValueError(f"row {labels[i]} has a negative probability")
        s = sum(row)
        if abs(s - 1) > 1e-6:
            if normalize and s > 0:
                P[i] = [x / s for x in row]
            else:
                raise ValueError(f"row {labels[i]} sums to {s:g}, not 1 (use --normalize to rescale rows)")
    return P


def parse_start(text, labels):
    n = len(labels)
    if text is None:
        return [1.0] + [0.0] * (n - 1)
    if text.strip().lower() == "uniform":
        return [1.0 / n] * n
    if text.strip().upper() in labels:
        return [1.0 if l == text.strip().upper() else 0.0 for l in labels]
    v = parse_row(text)
    if len(v) != n:
        raise ValueError(f"start vector has {len(v)} values, expected {n}")
    if abs(sum(v) - 1) > 1e-6:
        raise ValueError(f"start vector sums to {sum(v):g}, not 1")
    return v


# ---------------------------------------------------------------- maths
def step(v, P):
    n = len(v)
    return [sum(v[i] * P[i][j] for i in range(n)) for j in range(n)]


def dist(a, b):
    return max(abs(x - y) for x, y in zip(a, b))


def fmt(v):
    return "[" + ", ".join(f"{x:.6f}" for x in v) + "]"


def iterate(P, v, tol, max_iter, max_period, show):
    """Returns (verdict, steps, vector, cycle). verdict: converged / oscillating / undecided."""
    history = deque([v], maxlen=max_period)       # newest vector last
    print(f"step   0: {fmt(v)}")
    for k in range(1, max_iter + 1):
        nxt = step(v, P)
        if show == 0 or k <= show:
            print(f"step {k:3d}: {fmt(nxt)}")
        elif k == show + 1:
            print("   ...")

        # compare with v(k-1), v(k-2), ... : period 1 = convergence, period p>1 = cycle
        for period, old in enumerate(reversed(history), start=1):
            if dist(nxt, old) >= tol:
                continue
            if period == 1:
                return "converged", k, nxt, None
            cycle = list(history)[-period:]        # the `period` vectors that repeat
            amplitude = max(dist(a, b) for a in cycle for b in cycle)
            if amplitude > MIN_CYCLE_AMPLITUDE:    # clearly different vectors -> real oscillation
                avg = [sum(c[j] for c in cycle) / period for j in range(len(v))]
                return "oscillating", k, avg, cycle
        history.append(nxt)
        v = nxt
    return "undecided", max_iter, v, None


# ---------------------------------------------------------------- main
def read_matrix_text(args):
    if args.demo:
        return None
    if args.matrix:
        return args.matrix.split("|")
    if args.file:
        with open(args.file, encoding="utf-8") as f:
            return f.read().splitlines()
    if not sys.stdin.isatty():
        return sys.stdin.read().splitlines()
    print("Enter the transition matrix, one row per line (empty line to finish):")
    lines = []
    while True:
        line = input("> ")
        if not line.strip():
            break
        lines.append(line)
    return lines


def main():
    ap = argparse.ArgumentParser(description="Markov chain steady state: convergence or oscillation?")
    ap.add_argument("file", nargs="?", help="text file with the transition matrix")
    ap.add_argument("-m", "--matrix", help='inline matrix, rows separated by "|"')
    ap.add_argument("-s", "--start", help='start vector: state label (A), "uniform", or numbers; default = first state')
    ap.add_argument("--demo", action="store_true", help="use the 5-state chain A-E from the board")
    ap.add_argument("--normalize", action="store_true", help="rescale rows that do not sum to 1")
    ap.add_argument("--tol", type=float, default=1e-12, help="convergence tolerance (default 1e-12)")
    ap.add_argument("--max-iter", type=int, default=100000, help="iteration limit (default 100000)")
    ap.add_argument("--max-period", type=int, default=100, help="longest cycle to look for (default 100)")
    ap.add_argument("--show", type=int, default=10, help="steps to print, 0 = all (default 10)")
    args = ap.parse_args()

    try:
        lines = read_matrix_text(args)
        P = [list(r) for r in DEMO] if lines is None else parse_matrix(lines)
        labels = make_labels(len(P))
        P = validate(P, labels, args.normalize)
        v0 = parse_start(args.start, labels)
    except (ValueError, OSError) as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(2)

    n = len(P)
    print("Transition matrix P (row = from, column = to):")
    print("      " + "  ".join(f"{l:>8}" for l in labels))
    for l, row in zip(labels, P):
        print(f"  {l:>2}  " + "  ".join(f"{x:8.4f}" for x in row))
    absorbing = [labels[i] for i in range(n) if abs(P[i][i] - 1) < 1e-12]
    if absorbing:
        print("Absorbing states: " + ", ".join(absorbing))
    print(f"\nStart vector: {fmt(v0)}   (labels: {' '.join(labels)})\n")

    verdict, k, vec, cycle = iterate(P, v0, args.tol, args.max_iter, args.max_period, args.show)

    print()
    if verdict == "converged":
        print(f"RESULT: CONVERGENCE after {k} steps ")#(v(k) = v(k-1) within {args.tol:g}).
        print("Steady state vector:")
    elif verdict == "oscillating":
        p = len(cycle)
        print(f"RESULT: OSCILLATION - no single limit; the vectors repeat with period {p} (detected at step {k}).")
        print("The cycle:")
        for c in cycle[:10]:
            print("   " + fmt(c))
        if p > 10:
            print(f"   ... ({p - 10} more)")
        print("Average over one cycle (the stationary distribution, v*P = v):")
    else:
        print(f"RESULT: UNDECIDED after {args.max_iter} steps - no convergence and no cycle "
              f"of length <= {args.max_period} found.")
        print("Last vector:")

    print("   " + "   ".join(f"{l}={x:.6f}" for l, x in zip(labels, vec)))
    residual = dist(step(vec, P), vec)
    #print(f"Check: max |v*P - v| = {residual:.2e}")


if __name__ == "__main__":
    main()