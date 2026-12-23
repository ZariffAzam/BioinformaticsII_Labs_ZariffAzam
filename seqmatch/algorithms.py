"""
Exact string matching, written from scratch (no str.find, no re).

Both functions return the list of ALL offsets (0-based) where pattern p occurs in text t,
including overlapping occurrences, in increasing order.
"""

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq: str) -> str:
    """Reverse complement: reverse the sequence, then swap A<->T and C<->G.
    revcomp("CTGTCGA") == "TCGACAG".  Other letters (e.g. N) are left unchanged."""
    return seq[::-1].translate(_COMPLEMENT)


def naive(p: str, t: str) -> list:
    """Naive algorithm: slide p along t one position at a time; at each position compare
    left to right and stop at the first mismatch. Worst case O(n*m) comparisons."""
    n, m = len(t), len(p)
    hits = []
    if m == 0 or m > n:
        return hits
    for i in range(n - m + 1):
        j = 0
        while j < m and t[i + j] == p[j]:
            j += 1
        if j == m:
            hits.append(i)
    return hits


def _last_occurrence(p: str) -> dict:
    """Bad-character table: for each character, the index of its LAST occurrence in p."""
    return {c: k for k, c in enumerate(p)}


def boyer_moore(p: str, t: str) -> list:
    """Boyer-Moore with the bad character rule.

    The pattern is compared with the text from RIGHT to LEFT. On a mismatch at pattern index j
    against text character c = t[i + j], we may slide p right so that the last occurrence of c
    in p lines up with that text character:
        shift = max(1, j - last[c])        (last[c] = -1 if c is not in p)
    If c does not occur in p at all, the whole pattern jumps past it. After a full match we
    shift by 1 so overlapping matches are not missed.
    """
    n, m = len(t), len(p)
    hits = []
    if m == 0 or m > n:
        return hits
    last = _last_occurrence(p)
    i = 0                                   # alignment: p[0] sits over t[i]
    while i <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[i + j]:  # right to left
            j -= 1
        if j < 0:                           # all m characters matched
            hits.append(i)
            i += 1
        else:
            i += max(1, j - last.get(t[i + j], -1))
    return hits
