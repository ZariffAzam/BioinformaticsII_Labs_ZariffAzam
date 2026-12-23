"""Run from the app folder:  python seqmatch/tests/test_seqmatch.py"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from seqmatch.algorithms import boyer_moore, naive, revcomp  # noqa: E402
from seqmatch.reads import match_reads, parse_fastq  # noqa: E402


def test_revcomp():
    assert revcomp("CTGTCGA") == "TCGACAG"
    assert revcomp(revcomp("GATTACAN")) == "GATTACAN"


def test_lab_example():
    for f in (naive, boyer_moore):
        assert f("GCGTA", "GTCTAAGCTAGGCGTA") == [11]


def test_overlaps_and_edges():
    for f in (naive, boyer_moore):
        assert f("AA", "AAAA") == [0, 1, 2]
        assert f("ACGT", "ACGT") == [0]
        assert f("ACGTA", "ACGT") == []
        assert f("T", "ACGT") == [3]
        assert f("G", "AAAA") == []


def test_agree_on_random_dna():
    """Both algorithms must always return identical offsets (and equal Python's own search)."""
    rng = random.Random(11)
    for _ in range(3000):
        alphabet = rng.choice(["AC", "ACGT", "ACGTN"])
        t = "".join(rng.choice(alphabet) for _ in range(rng.randint(1, 60)))
        p = "".join(rng.choice(alphabet) for _ in range(rng.randint(1, 6)))
        expected = [i for i in range(len(t) - len(p) + 1) if t[i:i + len(p)] == p]
        assert naive(p, t) == expected, (p, t)
        assert boyer_moore(p, t) == expected, (p, t)


def test_strands_end_to_end():
    rng = random.Random(2)
    genome = "".join(rng.choice("ACGT") for _ in range(5000))
    fwd = genome[100:200]
    rev = revcomp(genome[3000:3100])
    junk = "".join(rng.choice("ACGT") for _ in range(100))
    text = "".join(f"@r{i} x\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate([fwd, rev, junk]))
    reads = parse_fastq(text)
    assert [n for n, _ in reads] == ["r0", "r1", "r2"]
    for f in (naive, boyer_moore):
        rows, secs = match_reads(reads, genome, f)
        assert [r["strand"] for r in rows] == ["forward", "reverse", "none"]
        assert rows[0]["offsets"] == [100] and rows[1]["offsets"] == [3000] and secs >= 0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
