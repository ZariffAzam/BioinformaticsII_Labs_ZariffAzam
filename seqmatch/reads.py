"""Tab 2 helpers: read a FASTQ file and match every read to a genome on both strands."""
import time

from .algorithms import boyer_moore, naive, revcomp

ALGORITHMS = {"Naive": naive, "Boyer-Moore": boyer_moore}


def parse_fastq(text: str, limit=None):
    """Return a list of (name, bases). Each record is 4 lines: @name, bases, +, qualities.
    The quality line is not needed in this lab. `limit` stops after that many reads."""
    lines = text.splitlines()
    reads = []
    for k in range(0, len(lines) - 3, 4):
        header, bases = lines[k], lines[k + 1].strip().upper()
        if not header.startswith("@"):
            raise ValueError(f"Line {k + 1} should start with '@' (is this a FASTQ file?)")
        reads.append((header[1:].split()[0], bases))
        if limit and len(reads) >= limit:
            break
    return reads


def match_reads(reads, genome: str, algorithm):
    """Run `algorithm` on every read and on its reverse complement.

    Returns (rows, seconds). One row per read:
        name, strand ('forward' | 'reverse' | 'none'), n_matches, offsets (list)
    Every read is searched twice (as it is, and as its reverse complement), as the lab asks, so
    the time covers both searches. A read that matches as it is counts as 'forward'; a read that
    matches only as its reverse complement is 'reverse'; otherwise 'none'. 'offsets' belong to
    that strand. (A read matching both ways would be reported as forward; `rev_offsets` keeps the
    reverse hits so nothing is lost.)
    """
    rows = []
    start = time.perf_counter()
    for name, bases in reads:
        fwd = algorithm(bases, genome)
        rev = algorithm(revcomp(bases), genome)
        if fwd:
            strand, offsets = "forward", fwd
        elif rev:
            strand, offsets = "reverse", rev
        else:
            strand, offsets = "none", []
        rows.append({"name": name, "strand": strand, "n_matches": len(offsets),
                     "offsets": offsets, "rev_offsets": rev if fwd else []})
    return rows, time.perf_counter() - start
