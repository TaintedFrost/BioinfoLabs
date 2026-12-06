"""
DNA motif finder (exon-intron / splice-site boundary)

Steps
  1. Count matrix             - how many times each base appears at each position
  2. Relative frequency (PWM) - count / number of sequences
  3. Log-likelihood matrix    - ln( P(base at position) / P(base in random sequence) )
                                random model: P(A)=P(T)=P(C)=P(G)=0.25
  4. Scan a sequence          - score every window of motif length; higher = better match
                                Course convention (default): a zero frequency (-inf) is IGNORED,
                                i.e. that position adds nothing to the sum.

Usage
  python motif_finder.py                       # built-in 10 sequences + example S
  python motif_finder.py -s AATTGCATCGG        # score another sequence
  python motif_finder.py --strict              # zero frequency gives -inf (no skipping)
  python motif_finder.py -p 0.5                # add a pseudocount (removes -inf)
  python motif_finder.py -m motifs.txt         # one motif sequence per line
"""
import argparse
import math

BASES = "ATCG"  
NULL_P = 0.25   # null model: every base equally likely

DEFAULT_MOTIFS = [
    "GAGGTAAAC",
    "TCCGTAAGT",
    "CAGGTTGGA",
    "ACAGTCAGT",
    "TAGGTCATT",
    "TAGGTACTG",
    "ATGGTAACT",
    "CAGGTATAC",
    "TGTGTGAGT",
    "AAGGTAAGT",
]
DEFAULT_SEQUENCE = "AATTGCATCGG"


# --------------------------------------------------------------------------- #
# core functions
# --------------------------------------------------------------------------- #
def count_matrix(motifs):
    """Step 1: counts[base][position]."""
    length = len(motifs[0])
    if any(len(m) != length for m in motifs):
        raise ValueError("all motif sequences must have the same length")
    counts = {b: [0] * length for b in BASES}
    for m in motifs:
        for pos, base in enumerate(m):
            counts[base][pos] += 1
    return counts


def frequency_matrix(counts, n_seqs, pseudocount=0.0):
    """Step 2/3: relative frequency (PWM). With pseudocount: (c+pc)/(N+4*pc)."""
    length = len(counts[BASES[0]])
    denom = n_seqs + pseudocount * len(BASES)
    return {b: [(counts[b][i] + pseudocount) / denom for i in range(length)]
            for b in BASES}


def log_likelihood_matrix(freq):
    """Step 4: ln(p / 0.25); a frequency of 0 gives -inf."""
    return {b: [math.log(p / NULL_P) if p > 0 else float("-inf") for p in row]
            for b, row in freq.items()}


def score_window(window, llm, ignore_zeros=True):
    """Sum of the log-likelihood values of each base in the window.

    ignore_zeros=True : terms equal to -inf (frequency 0) are skipped.
    ignore_zeros=False: such a term makes the whole score -inf.
    Returns (score, number_of_skipped_terms).
    """
    total, skipped = 0.0, 0
    for i, base in enumerate(window):
        v = llm[base][i]
        if v == float("-inf") and ignore_zeros:
            skipped += 1
        else:
            total += v
    return total, skipped


def scan(sequence, llm, ignore_zeros=True):
    """Score every window of motif length -> list of (start, window, score, skipped)."""
    k = len(llm[BASES[0]])
    hits = []
    for i in range(len(sequence) - k + 1):
        w = sequence[i:i + k]
        score, skipped = score_window(w, llm, ignore_zeros)
        hits.append((i + 1, w, score, skipped))
    return hits


def consensus(counts):
    length = len(counts[BASES[0]])
    return "".join(max(BASES, key=lambda b: counts[b][i]) for i in range(length))


# --------------------------------------------------------------------------- #
# printing
# --------------------------------------------------------------------------- #
def fmt(x, digits):
    if x == float("-inf"):
        return "-inf"
    return f"{x:.{digits}f}"


def print_matrix(title, matrix, digits=2):
    length = len(matrix[BASES[0]])
    print(f"\n{title}")
    print("   | " + " | ".join(f"{i + 1:>5}" for i in range(length)))
    print("---+-" + "-+-".join("-----" for _ in range(length)))
    for b in BASES:
        print(f" {b} | " + " | ".join(f"{fmt(v, digits):>5}" for v in matrix[b]))


def print_scores(sequence, hits):
    print(f"\nSequence S = {sequence}")
    print("window | start | subsequence |   score | skipped (-inf) terms")
    for n, (start, w, s, skipped) in enumerate(hits, 1):
        print(f"  Sw{n:<2} | {start:>5} | {w} | {fmt(s, 3):>7} | {skipped}")
    finite = [h for h in hits if h[2] != float("-inf")]
    if finite:
        best = max(finite, key=lambda h: h[2])
        print(f"\nBest window: {best[1]} at position {best[0]} (score {best[2]:.3f})")
        if any(h[3] for h in hits):
            print("Note: zero-frequency terms were skipped, so windows that break the")
            print("invariant positions (here: G at 4, T at 5) are not penalised for it.")
    else:
        print("\nEvery window contains a base with frequency 0 at some position (-inf).")
        print("Re-run without --strict, or with a pseudocount (-p 0.5).")


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="DNA motif finder (count / PWM / log-likelihood)")
    ap.add_argument("-m", "--motifs", help="file with one known motif per line (default: built-in 10)")
    ap.add_argument("-s", "--sequence", default=DEFAULT_SEQUENCE, help="sequence to scan")
    ap.add_argument("-p", "--pseudocount", type=float, default=0.0,
                    help="pseudocount added to every cell (default 0 = classic method)")
    ap.add_argument("--strict", action="store_true",
                    help="a zero frequency makes the window score -inf (default: ignore such terms)")
    args = ap.parse_args()

    if args.motifs:
        with open(args.motifs) as fh:
            motifs = [l.strip().upper() for l in fh if l.strip()]
    else:
        motifs = DEFAULT_MOTIFS
    sequence = args.sequence.upper()

    n = len(motifs)
    print(f"{n} known motifs of length {len(motifs[0])}:")
    for i, m in enumerate(motifs, 1):
        print(f"  {i:>2}  {' '.join(m)}")

    counts = count_matrix(motifs)
    freq = frequency_matrix(counts, n, args.pseudocount)
    llm = log_likelihood_matrix(freq)

    print_matrix("1) Count matrix", counts, digits=0)
    print_matrix("2) Relative frequency matrix (PWM)", freq, digits=2)
    print_matrix("3) Log-likelihood matrix  ln(P / 0.25)", llm, digits=2)
    print(f"\nConsensus: {consensus(counts)}")

    print_scores(sequence, scan(sequence, llm, ignore_zeros=not args.strict))


if __name__ == "__main__":
    main()