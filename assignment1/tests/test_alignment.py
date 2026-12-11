"""Run:  python -m pytest tests"""
import random
import sys
from math import isclose
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from assignment1.alignment import (BLOSUM62, _B62_ORDER, build_msa, column_entropy,  # noqa: E402
                       conservation_score, needleman_wunsch, sp_score)


def test_lecture_sp_score():
    assert sp_score(["GA-TT", "GACTT", "GA-TA"]) == 14


def test_lecture_entropy():
    assert isclose(column_entropy("KKVE"), 1.5)


def test_entropy_ignores_gaps():
    assert column_entropy("KK--") == 0.0


def _rand_seq(n, rng):
    return "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(n))


def _mutate(s, rng, rate=0.2):
    out = []
    for c in s:
        r = rng.random()
        if r < rate / 3:
            continue                                            # deletion
        elif r < 2 * rate / 3:
            out.append(rng.choice("ACDEFGHIKLMNPQRSTVWY"))      # substitution
        elif r < rate:
            out += [c, rng.choice("ACDEFGHIKLMNPQRSTVWY")]      # insertion
        else:
            out.append(c)
    return "".join(out)


def test_nw_matches_biopython():
    """Optimal score must equal Biopython's (only used here, to check)."""
    try:
        from Bio.Align import PairwiseAligner, substitution_matrices
    except ImportError:
        return
    m = substitution_matrices.load("BLOSUM62")
    for a in _B62_ORDER:                       # our hard-coded matrix is the real BLOSUM62
        for b in _B62_ORDER:
            assert BLOSUM62[_B62_ORDER.index(a), _B62_ORDER.index(b)] == m[a][b]
    al = PairwiseAligner(substitution_matrix=m, open_gap_score=-6, extend_gap_score=-6,
                         mode="global")
    rng = random.Random(1)
    for _ in range(30):
        a = _rand_seq(rng.randint(1, 120), rng)
        b = _mutate(a, rng, 0.4)
        if not b:
            continue
        x, y, s = needleman_wunsch(a, b)
        assert s == al.score(a, b)
        assert x.replace("-", "") == a and y.replace("-", "") == b
        # the traceback really has the score it claims
        recomputed = sum(-6 if "-" in (p, q) else m[p][q] for p, q in zip(x, y))
        assert recomputed == s


def test_msa_shape_and_content():
    rng = random.Random(7)
    base = _rand_seq(200, rng)
    fam = {f"sp{i}": _mutate(base, rng, 0.15) for i in range(6)}
    msa = build_msa(fam)
    assert list(msa) == list(fam)                              # same order
    assert len({len(s) for s in msa.values()}) == 1           # same length
    for k in fam:
        assert msa[k].replace("-", "") == fam[k]               # no residue lost or changed
    assert not any(all(c == "-" for c in col) for col in zip(*msa.values()))
    assert 0 < conservation_score(msa) <= 4.33


def test_identical_sequences_max_conservation():
    s = "MKTAYIAKQR"
    assert isclose(conservation_score(build_msa([s, s, s])), 4.321928, rel_tol=1e-5)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
