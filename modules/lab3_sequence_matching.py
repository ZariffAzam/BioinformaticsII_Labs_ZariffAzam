"""Lab 3 - Sequence matching: match sequencing reads to a genome (naive vs Boyer-Moore).

Algorithms and helpers live in the `seqmatch/` package; this file only draws the page.
    seqmatch/algorithms.py   revcomp, naive, boyer_moore
    seqmatch/genome.py       fetch_genome (NCBI efetch), gc_content
    seqmatch/reads.py        parse_fastq, match_reads (both strands, timed)
"""
import pandas as pd
import streamlit as st

from seqmatch.algorithms import revcomp
from seqmatch.genome import SAMPLE_GENOMES, GenomeError, fetch_genome, gc_content
from seqmatch.reads import ALGORITHMS, match_reads, parse_fastq

PAGE = {
    "title": "Lab 3: Sequence Matching",
    "icon": "🧩",
    "section": "Labs",
    "order": 3,
    "description": "Download a genome, match FASTQ reads on both strands with naive / Boyer-Moore.",
}

EXPECTED_LENGTH = {"NC_001416.1": 48502, "NC_001422.1": 5386}   # from the lab sheet
OTHER = "Other (type an accession)"
FLANK = 20                                                       # bases of context in the drawing


@st.cache_data(show_spinner=False)
def _fetch(accession: str):
    return fetch_genome(accession)


# ---------------------------------------------------------------------
# Tab 1 - Genome
# ---------------------------------------------------------------------
def tab_genome():
    choice = st.selectbox("Genome", list(SAMPLE_GENOMES) + [OTHER])
    if choice == OTHER:
        accession = st.text_input("NCBI nucleotide accession", placeholder="e.g. NC_001416.1")
    else:
        accession = SAMPLE_GENOMES[choice]
        st.caption(f"Accession: `{accession}`")

    if st.button("Retrieve genome", type="primary"):
        try:
            with st.spinner(f"Downloading {accession} from NCBI..."):
                description, sequence = _fetch(accession)
            st.session_state["seq_genome"] = {"accession": accession.strip(),
                                              "description": description, "sequence": sequence}
        except GenomeError as e:
            st.error(str(e))
        except Exception as e:                       # never crash the page
            st.error(f"Something went wrong while retrieving '{accession}': {e}")

    g = st.session_state.get("seq_genome")
    if not g:
        st.info("Choose a genome and press **Retrieve genome**. The other tabs use it.")
        return

    seq = g["sequence"]
    st.success(f"Loaded **{g['accession']}**")
    st.markdown(f"**Description:** {g['description']}")
    c1, c2, c3 = st.columns(3)
    c1.metric("Length (bases)", f"{len(seq):,}")
    c2.metric("GC content", f"{gc_content(seq):.2f} %")
    c3.metric("Other characters", sum(1 for ch in seq if ch not in "ACGT"),
              help="Anything that is not A, C, G or T (e.g. N).")

    expected = EXPECTED_LENGTH.get(g["accession"])
    if expected is not None:
        if len(seq) == expected:
            st.caption(f"✓ Length matches the lab sheet ({expected:,} bases).")
        else:
            st.warning(f"Lab sheet says {expected:,} bases, but this record has {len(seq):,}.")
    with st.expander("Show the first 300 bases"):
        st.code(seq[:300], language=None)


# ---------------------------------------------------------------------
# Tab 2 - Matching
# ---------------------------------------------------------------------
def draw_match(genome: str, read: str, strand: str, offset: int) -> str:
    """The read drawn under the part of the genome it matches (with FLANK bases of context)."""
    shown = read if strand == "forward" else revcomp(read)   # what really occurs in the genome
    pad = min(FLANK, offset)
    start = offset - pad
    window = genome[start: offset + len(shown) + FLANK]
    label = 18                                     # wider than the longest label below
    label_read = "read" if strand == "forward" else "read (rev.comp.)"
    return "\n".join([
        f"{'genome':<{label}}{window}",
        f"{'':<{label}}{' ' * pad}{'|' * len(shown)}",
        f"{label_read:<{label}}{' ' * pad}{shown}",
        "",
        f"genome positions {offset + 1:,} to {offset + len(shown):,} (1-based), "
        f"offset {offset:,}, {strand} strand",
    ])


def results_frame(rows):
    df = pd.DataFrame(rows)
    df["offsets"] = df["offsets"].apply(lambda o: ", ".join(map(str, o)))
    return df[["name", "strand", "n_matches", "offsets"]]


def tab_matching():
    g = st.session_state.get("seq_genome")
    if not g:
        st.info("Retrieve a genome in the **Genome** tab first.")
        return
    st.caption(f"Genome in use: **{g['accession']}** ({len(g['sequence']):,} bases)")

    up = st.file_uploader("Reads file (FASTQ)", type=["fastq", "fq", "txt"])
    if up is None:
        st.info("Upload `lambda_sim_reads.fastq`.")
    else:
        text = up.getvalue().decode("utf-8", errors="replace")
        total = text.count("\n") // 4
        c1, c2 = st.columns(2)
        n = c1.number_input(f"How many reads to match (file has about {total:,})",
                            min_value=1, max_value=max(total, 1), value=min(100, max(total, 1)), step=100)
        algo_choice = c2.radio("Algorithm", ["Naive", "Boyer-Moore", "Both"], horizontal=True)
        if algo_choice in ("Naive", "Both") and n > 1000:
            st.warning("The naive algorithm in pure Python is slow on a long genome: "
                       "many reads can take minutes. Try a smaller number first.")

        if st.button("Match reads", type="primary"):
            try:
                reads = parse_fastq(text, limit=int(n))
            except ValueError as e:
                st.error(str(e))
                return
            names = list(ALGORITHMS) if algo_choice == "Both" else [algo_choice]
            algos = {}
            with st.spinner(f"Matching {len(reads):,} reads..."):
                for name in names:
                    rows, secs = match_reads(reads, g["sequence"], ALGORITHMS[name])
                    algos[name] = {"rows": rows, "seconds": secs}
            st.session_state["seq_results"] = {
                "accession": g["accession"], "description": g["description"],
                "sequence": g["sequence"], "reads": dict(reads), "algos": algos,
                "file": up.name,
            }

    res = st.session_state.get("seq_results")
    if not res:
        return

    st.divider()
    st.markdown(f"**Results** for `{res['file']}` against `{res['accession']}` "
                f"({len(res['reads']):,} reads)")
    algos = res["algos"]
    cols = st.columns(len(algos))
    for col, (name, a) in zip(cols, algos.items()):
        with col:
            st.subheader(name)
            st.metric("Execution time", f"{a['seconds']:.3f} s")
            st.dataframe(results_frame(a["rows"]), hide_index=True, height=300)
    if len(algos) == 2:
        same = ([r["offsets"] for r in algos["Naive"]["rows"]]
                == [r["offsets"] for r in algos["Boyer-Moore"]["rows"]])
        (st.success if same else st.error)(
            "Both algorithms returned the same offsets for every read." if same
            else "The algorithms disagree on some reads: there is a bug to fix.")

    st.markdown("**Draw one read against the genome**")
    first = next(iter(algos.values()))["rows"]
    matched = [r for r in first if r["strand"] != "none"]
    if not matched:
        st.info("None of these reads matched, so there is nothing to draw.")
        return
    pick = st.selectbox("Read", [r["name"] for r in matched],
                        format_func=lambda nme: f"{nme}  ({next(r for r in matched if r['name'] == nme)['strand']})")
    row = next(r for r in matched if r["name"] == pick)
    offset = row["offsets"][0]
    if len(row["offsets"]) > 1:
        offset = st.selectbox("This read matches several times; offset", row["offsets"])
    st.code(draw_match(res["sequence"], res["reads"][pick], row["strand"], offset), language=None)


# ---------------------------------------------------------------------
# Tab 3 - Report
# ---------------------------------------------------------------------
def tab_report():
    res = st.session_state.get("seq_results")
    if not res:
        st.info("Run a match in the **Matching** tab first.")
        return
    algos = res["algos"]
    rows = next(iter(algos.values()))["rows"]
    n = len(rows)
    fwd = sum(r["strand"] == "forward" for r in rows)
    rev = sum(r["strand"] == "reverse" for r in rows)
    none = n - fwd - rev
    matched = fwd + rev

    st.subheader("Summary")
    st.markdown(f"- **Genome:** {res['description']} (`{res['accession']}`, {len(res['sequence']):,} bases)\n"
                f"- **Number of reads:** {n:,} (from `{res['file']}`)\n"
                f"- **Algorithm:** {' and '.join(algos)}")

    summary = pd.DataFrame({
        "": ["Reads that match", "Reads that do not match", "Match on forward strand",
             "Match only as reverse complement"],
        "Reads": [matched, none, fwd, rev],
        "Percent": [f"{100 * k / n:.1f} %" for k in (matched, none, fwd, rev)],
    })
    st.dataframe(summary, hide_index=True)

    st.subheader("Execution time")
    t = pd.DataFrame({"Algorithm": list(algos), "Seconds": [f"{a['seconds']:.3f}" for a in algos.values()]})
    st.dataframe(t, hide_index=True)
    if len(algos) == 2:
        tn, tb = algos["Naive"]["seconds"], algos["Boyer-Moore"]["seconds"]
        faster, ratio = ("Boyer-Moore", tn / tb) if tb < tn else ("Naive", tb / tn)
        st.caption(f"{faster} was faster, by a factor of {ratio:.2f}.")

    st.subheader("Per-read table")
    df = results_frame(rows)
    st.dataframe(df, hide_index=True, height=350)
    st.download_button("Download as CSV", df.to_csv(index=False).encode(),
                       file_name=f"matches_{res['accession']}_{n}reads.csv", mime="text/csv")


# ---------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------
def render():
    st.header("Sequence matching")
    st.caption("Match sequencing reads to a genome on both strands: naive algorithm vs Boyer-Moore.")
    t1, t2, t3 = st.tabs(["1 · Genome", "2 · Matching", "3 · Report"])
    with t1:
        tab_genome()
    with t2:
        tab_matching()
    with t3:
        tab_report()
