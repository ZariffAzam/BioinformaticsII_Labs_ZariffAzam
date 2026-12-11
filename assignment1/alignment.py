"""
Task 2 - Align and measure conservation.

    needleman_wunsch(a, b)      global pairwise alignment, BLOSUM62, linear gap penalty
    build_msa(sequences)        centre-star multiple alignment built from the pairwise aligner
    sp_score(alignment)         sum-of-pairs score
    column_entropy(column)      Shannon entropy of one column in bits, gaps ignored
    column_conservation(aln)    log2(20) - entropy for every column (NaN if > 50 % gaps)
    conservation_score(aln)     mean of the above over the kept columns
"""

from collections import Counter
from math import log2

import numpy as np

# Scoring: BLOSUM62 substitution matrix
_B62_ORDER = "ARNDCQEGHILKMFPSTWYVBZX"
_B62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1
-2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1
-1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1
 0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1
"""
BLOSUM62 = np.array([[int(x) for x in line.split()] for line in _B62_ROWS.strip().splitlines()])
_AA_INDEX = {aa: i for i, aa in enumerate(_B62_ORDER)}
_X = _AA_INDEX["X"]

GAP = -6  # linear gap penalty per gap position
GAP_CHAR = "-"


def _encode(seq: str) -> np.ndarray:
    return np.array([_AA_INDEX.get(c, _X) for c in seq.upper()], dtype=np.int64)




# Pairwise: Needleman-Wunsch (global), vectorised one row at a time
def needleman_wunsch(a: str, b: str, gap: int = GAP):
    """Global alignment of a and b. Returns (aligned_a, aligned_b, score).

    Recurrence:  H[i][j] = max( H[i-1][j-1] + s(a_i, b_j),   # diagonal: align a_i with b_j
                                H[i-1][j]   + gap,           # up:   a_i against a gap
                                H[i][j-1]   + gap )          # left: b_j against a gap
    """
    n, m = len(a), len(b)
    S = BLOSUM62[np.ix_(_encode(a), _encode(b))]  # S[i][j] = s(a_i, b_j)
    H = np.zeros((n + 1, m + 1), dtype=np.int64)
    P = np.zeros((n + 1, m + 1), dtype=np.int8)     # pointer: 0 diag, 1 up, 2 left
    H[0, :] = gap * np.arange(m + 1)
    H[:, 0] = gap * np.arange(n + 1)
    P[0, 1:] = 2
    P[1:, 0] = 1
    jj = gap * np.arange(m + 1)

    for i in range(1, n + 1):
        diag = H[i - 1, :-1] + S[i - 1]
        up = H[i - 1, 1:] + gap
        best = np.maximum(diag, up)
        T = np.empty(m + 1, dtype=np.int64)
        T[0] = H[i, 0]
        T[1:] = best
        row = np.maximum.accumulate(T - jj) + jj
        H[i] = row
        ptr = np.where(diag >= up, 0, 1).astype(np.int8)
        ptr[row[1:] > best] = 2
        P[i, 1:] = ptr

    # traceback from the bottom-right corner
    out_a, out_b = [], []
    i, j = n, m
    while i > 0 or j > 0:
        p = P[i, j]
        if p == 0:
            out_a.append(a[i - 1]); out_b.append(b[j - 1]); i -= 1; j -= 1
        elif p == 1:
            out_a.append(a[i - 1]); out_b.append(GAP_CHAR); i -= 1
        else:
            out_a.append(GAP_CHAR); out_b.append(b[j - 1]); j -= 1
    return "".join(reversed(out_a)), "".join(reversed(out_b)), int(H[n, m])




# Multiple alignment: centre-star
def _merge_into_msa(msa_rows, centre_pair, other_pair):
    """Add one sequence to the MSA using its pairwise alignment to the centre.

    msa_rows[0] is the centre as it already appears in the MSA; centre_pair/other_pair is the
    new pairwise alignment.
    """
    c_msa = msa_rows[0]
    new_rows = [[] for _ in msa_rows]
    new_seq = []
    i = j = 0
    while i < len(c_msa) or j < len(centre_pair):
        a = c_msa[i] if i < len(c_msa) else None
        b = centre_pair[j] if j < len(centre_pair) else None
        if a == GAP_CHAR:                       # existing gap column: new sequence gets a gap
            for r, row in enumerate(msa_rows):
                new_rows[r].append(row[i])
            new_seq.append(GAP_CHAR)
            i += 1
        elif b == GAP_CHAR:                     # new insertion: gap column for the old rows
            for r in new_rows:
                r.append(GAP_CHAR)
            new_seq.append(other_pair[j])
            j += 1
        else:                                   # same centre residue in both: one column
            for r, row in enumerate(msa_rows):
                new_rows[r].append(row[i])
            new_seq.append(other_pair[j])
            i += 1
            j += 1
    return ["".join(r) for r in new_rows] + ["".join(new_seq)]


def build_msa(sequences, gap: int = GAP, return_info: bool = False):
    """Centre-star multiple sequence alignment.

    sequences : dict {label: sequence} (or a list of sequences)
    returns   : dict {label: aligned sequence} in the input order, all the same length
                (with return_info=True also {"centre": label, "pair_scores": matrix})

    1. Align every pair with needleman_wunsch  -> k(k-1)/2 alignments.
    2. Centre = the sequence with the highest total score to all others (most 'typical').
    3. Add the other sequences one by one via their alignment to the centre.
    """
    if not isinstance(sequences, dict):
        sequences = {f"seq{i + 1}": s for i, s in enumerate(sequences)}
    labels = list(sequences)
    seqs = [sequences[l] for l in labels]
    k = len(seqs)
    if k == 1:
        result = {labels[0]: seqs[0]}
        return (result, {"centre": labels[0], "pair_scores": np.zeros((1, 1))}) if return_info else result

    scores = np.zeros((k, k))
    pairs = {}
    for x in range(k):
        for y in range(x + 1, k):
            ax, ay, s = needleman_wunsch(seqs[x], seqs[y], gap)
            scores[x, y] = scores[y, x] = s
            pairs[(x, y)] = (ax, ay)

    c = int(np.argmax(scores.sum(axis=1)))
    order = [c]
    rows = [seqs[c]]
    for o in range(k):
        if o == c:
            continue
        ac, ao = pairs[(c, o)] if c < o else pairs[(o, c)][::-1]
        rows = _merge_into_msa(rows, ac, ao)
        order.append(o)

    aligned = dict(zip([labels[i] for i in order], rows))
    result = {l: aligned[l] for l in labels}
    if return_info:
        return result, {"centre": labels[c], "pair_scores": scores}
    return result




# Scoring an alignment
def _rows(alignment):
    return list(alignment.values()) if isinstance(alignment, dict) else list(alignment)


def sp_score(alignment, match: int = 2, mismatch: int = -1, gap: int = -2) -> int:
    """Sum-of-pairs: add up the score of every pair of rows in every column.
    Residue-residue: match/mismatch; residue-gap: gap; gap-gap: 0."""
    rows = _rows(alignment)
    total = 0
    for col in zip(*rows):
        for x in range(len(col)):
            for y in range(x + 1, len(col)):
                a, b = col[x], col[y]
                if a == GAP_CHAR and b == GAP_CHAR:
                    continue
                if a == GAP_CHAR or b == GAP_CHAR:
                    total += gap
                else:
                    total += match if a == b else mismatch
    return total


def column_entropy(column) -> float:
    """Shannon entropy H = -sum p log2 p over the residues in one column, gaps ignored."""
    residues = [c for c in column if c != GAP_CHAR]
    if not residues:
        return 0.0
    n = len(residues)
    return -sum((c / n) * log2(c / n) for c in Counter(residues).values()) + 0.0


def column_conservation(alignment, max_gap_fraction: float = 0.5):
    """log2(20) - entropy for every column; NaN for columns with more than 50 % gaps."""
    rows = _rows(alignment)
    k = len(rows)
    out = []
    for col in zip(*rows):
        if col.count(GAP_CHAR) / k > max_gap_fraction:
            out.append(float("nan"))
        else:
            out.append(log2(20) - column_entropy(col))
    return out


def conservation_score(alignment, max_gap_fraction: float = 0.5) -> float:
    """One number per family: mean of log2(20) - entropy over columns with <= 50 % gaps."""
    vals = [v for v in column_conservation(alignment, max_gap_fraction) if v == v]  # drop NaN
    return float(np.mean(vals)) if vals else float("nan")
