"""
Nucleotide transition (dinucleotide) tables for DNA sequences.

For each sequence we build a 4x4 table with rows and columns A, T, C, G:

    cell [row][col] = how many times nucleotide `row` is immediately followed
                      by nucleotide `col`

A sequence of length n has n-1 such pairs, so the counts add up to n-1.
Dividing every cell by its row total gives the transition probabilities
(each row then sums to 1).

Usage
  python main.py                          # S1 = ACGTCCATAG, S2 = ATTCGGATGC
  python main.py ACGTAC GGATCCA ...       # your own sequences (named S1, S2, ...)
"""
import argparse

BASES = "ATCG"  # row / column order used in the tables
DEFAULT_SEQUENCES = {"S1": "ACGTCCATAG", "S2": "ATTCGGATGC"}


def clean(seq):
    """Upper-case the sequence and check it only has A, T, C, G."""
    seq = seq.strip().upper()
    bad = sorted(set(seq) - set(BASES))
    if bad:
        raise ValueError(f"invalid character(s) in {seq!r}: {', '.join(bad)}")
    if len(seq) < 2:
        raise ValueError("a sequence needs at least 2 nucleotides")
    return seq


def count_matrix(seq):
    """counts[first][second] = number of times `first` is followed by `second`."""
    counts = {a: {b: 0 for b in BASES} for a in BASES}
    for first, second in zip(seq, seq[1:]):
        counts[first][second] += 1
    return counts


def probability_matrix(counts):
    """Each count divided by its row total (0 if the row is empty)."""
    probs = {}
    for a in BASES:
        total = sum(counts[a].values())
        probs[a] = {b: (counts[a][b] / total if total else 0.0) for b in BASES}
    return probs


def print_table(title, table, fmt, with_totals=False):
    print(f"\n{title}")
    header = "  |" + "|".join(f"{b:^6}" for b in BASES) + "|"
    if with_totals:
        header += " total"
    print(header)
    print("--+" + "+".join("------" for _ in BASES) + "+" + ("------" if with_totals else ""))
    for a in BASES:
        row = "|".join(f"{fmt(table[a][b]):^6}" for b in BASES)
        line = f"{a} |{row}|"
        if with_totals:
            line += f" {sum(table[a].values()):>4}"
        print(line)


def process(name, seq):
    pairs = [first + second for first, second in zip(seq, seq[1:])]
    counts = count_matrix(seq)
    probs = probability_matrix(counts)

    print("=" * 60)
    print(f"{name} = {seq}   (length {len(seq)}, {len(pairs)} pairs)")
    print("pairs: " + ", ".join(pairs))

    print_table("Count matrix (row nucleotide -> next nucleotide)",
                counts, fmt=lambda v: str(v), with_totals=True)
    print_table("Transition probability matrix (count / row total)",
                probs, fmt=lambda v: f"{v:.2f}")

    # sanity check: all counts together must equal the number of pairs
    assert sum(sum(r.values()) for r in counts.values()) == len(pairs)
    return counts, probs


def main():
    ap = argparse.ArgumentParser(description="Dinucleotide count / transition tables")
    ap.add_argument("sequences", nargs="*",
                    help="DNA sequences (default: the built-in S1 and S2)")
    args = ap.parse_args()

    if args.sequences:
        seqs = {f"S{i}": s for i, s in enumerate(args.sequences, 1)}
    else:
        seqs = DEFAULT_SEQUENCES

    for name, seq in seqs.items():
        process(name, clean(seq))


if __name__ == "__main__":
    main()