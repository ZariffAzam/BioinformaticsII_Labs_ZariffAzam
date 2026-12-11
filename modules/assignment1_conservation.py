"""Assignment 1 - Are well-connected proteins well conserved?  
"""
import html
import re
from math import log2
from pathlib import Path

import altair as alt
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import streamlit as st

from assignment1.alignment import column_conservation
from assignment1.network_analysis import CENTRALITIES, spearman_table
from assignment1.ppi_data import DATA_DIR, retrieval_date
from assignment1.run_pipeline import run

PAGE = {
    "title": "Assignment 1: PPI Conservation",
    "icon": "🕸️",
    "section": "Assignments",
    "order": 10,
    "description": "Are well-connected proteins well conserved? STRING network + own MSA + centrality.",
}

DEFAULT_SEED = "RAD51"
MAX_CONS = log2(20)
INTERPRETATION_FILE = Path(__file__).resolve().parents[1] / "assignment1" / "interpretation.md"

MEANING = {
    "degree": "Many interaction partners (a hub). Hubs are often essential or linked to disease pathways.",
    "betweenness": "Lies on many shortest paths: a connector between parts of the network.",
    "closeness": "Few steps from every other protein, so it can influence the network quickly.",
    "eigenvector": "Connected to proteins that are themselves well connected.",
    "pagerank": "Important by its own links and by the links of its neighbours.",
}


# ---------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------
def _has_data(seed):
    return (DATA_DIR / seed / "results.csv").exists()


@st.cache_resource(show_spinner="Loading saved results...")
def _load(seed):
    """Everything is on disk, so this only reads files (no network, no re-alignment)."""
    return run(seed, verbose=False)


def _strength(rho):
    a = abs(rho)
    word = ("negligible" if a < 0.1 else "weak" if a < 0.3 else
            "moderate" if a < 0.5 else "strong")
    return word if a < 0.1 else f"{word} {'positive' if rho > 0 else 'negative'}"


# ---------------------------------------------------------------------
# Section 1 - PPI data
# ---------------------------------------------------------------------
def draw_network(G, results, seed):
    fig, ax = plt.subplots(figsize=(8, 6.5))
    pos = nx.spring_layout(G, seed=42, k=0.9)
    nodes = list(G.nodes)
    cons = [results.loc[n, "conservation"] for n in nodes]
    sizes = [250 + 2200 * results.loc[n, "degree"] for n in nodes]
    widths = [0.5 + 3 * (d["weight"] - 0.7) / 0.3 for _, _, d in G.edges(data=True)]
    nx.draw_networkx_edges(G, pos, ax=ax, width=widths, edge_color="#9aa0a6", alpha=0.6)
    pc = nx.draw_networkx_nodes(G, pos, nodelist=nodes, node_color=cons, cmap="viridis",
                                node_size=sizes, ax=ax, edgecolors="white", linewidths=1.2)
    nx.draw_networkx_nodes(G, pos, nodelist=[seed], node_color="none", node_size=sizes[nodes.index(seed)] + 350,
                           edgecolors="#d62728", linewidths=2.5, ax=ax)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=8,
                            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
    cb = fig.colorbar(pc, ax=ax, shrink=0.7)
    cb.set_label("Conservation (bits)")
    ax.set_title(f"{seed} STRING network (score ≥ 0.7)\nnode size = degree · colour = conservation · "
                 "edge width = STRING score · red ring = seed", fontsize=9)
    ax.axis("off")
    fig.tight_layout()
    return fig


def section_ppi(out, seed):
    ds = out["dataset"]
    G = out["graph"]
    net = ds["network"]
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Nodes (proteins)", G.number_of_nodes())
    c2.metric("Edges (interactions)", G.number_of_edges())
    c3.metric("Density", f"{nx.density(G):.2f}",
              help="Edges present / edges possible. 1.0 = every protein touches every other.")
    c4.metric("Partners of seed in STRING", len(ds["partners"]),
              help="All partners with score ≥ 0.7, before the UniProt filter picked 20.")

    left, right = st.columns([1.15, 1])
    with left:
        st.pyplot(draw_network(G, out["results"], seed), clear_figure=True)
    with right:
        st.markdown("**Interaction table** (STRING `network`, score ≥ 0.7)")
        cols = ["preferredName_A", "preferredName_B", "score", "escore", "dscore", "tscore", "ascore"]
        show = net[[c for c in cols if c in net.columns]].rename(columns={
            "preferredName_A": "Protein A", "preferredName_B": "Protein B", "score": "combined",
            "escore": "experiments", "dscore": "databases", "tscore": "text mining",
            "ascore": "co-expression"})
        st.dataframe(show, hide_index=True, height=480)

    with st.expander("How the 21 proteins were chosen (Task 1 selection log)"):
        st.caption("Partners are checked from the highest STRING score down. A partner is kept if a "
                   "reviewed UniProt entry with the same gene name exists in ≥ 3 of the 8 species and "
                   "the human sequence is ≤ 1,000 residues.")
        st.dataframe(ds["selection_log"], hide_index=True)


# ---------------------------------------------------------------------
# Section 2 - Centrality
# ---------------------------------------------------------------------
def section_centrality(out, seed):
    res = out["results"]
    cent = res[["n_partners"] + CENTRALITIES]

    st.markdown("Each column is shaded from low (light) to high (dark). Sorted by degree.")
    st.dataframe(cent.style.background_gradient(cmap="Blues", subset=CENTRALITIES)
                 .format("{:.3f}", subset=CENTRALITIES), height=600)

    st.markdown("**What the numbers say**")
    lines = []
    for c in CENTRALITIES:
        s = res[c].sort_values(ascending=False)
        top = [n for n in s.index if n != seed][:3]
        lines.append(f"- **{c.capitalize()}**: {MEANING[c]} Highest apart from the seed: "
                     + ", ".join(f"{n} ({s[n]:.2f})" for n in top) + ".")
    st.markdown("\n".join(lines))

    bridges = res.loc[(res["betweenness"] > 0) & (res.index != seed)].sort_values("betweenness", ascending=False)
    st.info(f"**The seed effect.** {seed} is linked to every other protein, so it has the top value "
            f"for every measure by construction: this is an *ego network* built around one protein. "
            f"Only {len(bridges)} other protein(s) carry any shortest paths at all "
            f"(betweenness > 0), because almost every path can go through {seed} instead.")

    with st.expander("How similar are the five measures? (Spearman between centralities)"):
        st.caption("In a small, dense network the measures tend to rank proteins almost the same "
                   "way. Values near 1 mean two measures tell the same story.")
        st.dataframe(res[CENTRALITIES].corr(method="spearman").style.background_gradient(
            cmap="Blues", vmin=0, vmax=1).format("{:.2f}"))


# ---------------------------------------------------------------------
# Section 3 - Conservation
# ---------------------------------------------------------------------
def _cons_colour(v):
    if v != v:                                   # NaN: column skipped (> 50 % gaps)
        return "rgba(128,128,128,0.18)"
    a = max(0.0, min(1.0, v / MAX_CONS))
    return f"rgba(31,119,180,{0.08 + 0.75 * a:.2f})"


def alignment_html(aln, cons, width=60):
    labels = list(aln)
    pad = max(len(l) for l in labels) + 2
    L = len(next(iter(aln.values())))
    blocks = []
    for start in range(0, L, width):
        end = min(start + width, L)
        lines = [f'<span style="opacity:.6">{"":{pad}}{start + 1}</span>']
        for lab in labels:
            row = aln[lab][start:end]
            cells = "".join(f'<span style="background:{_cons_colour(cons[start + i])}">{html.escape(ch)}</span>'
                            for i, ch in enumerate(row))
            lines.append(html.escape(lab).ljust(pad) + cells)
        blocks.append("<br>".join(lines))
    body = "<br><br>".join(blocks)
    return (f'<div style="font-family:monospace;font-size:13px;line-height:1.35;white-space:pre;'
            f'overflow:auto;max-height:520px;padding:8px;border:1px solid rgba(128,128,128,.3);'
            f'border-radius:6px">{body}</div>')


def section_conservation(out, seed):
    res = out["results"]
    proteins = list(res.sort_values("conservation", ascending=False).index)
    gene = st.selectbox("Protein", proteins, index=proteins.index(seed),
                        format_func=lambda g: f"{g}  (conservation {res.loc[g, 'conservation']:.2f})")
    rec = out["msas"][gene]
    aln = rec["alignment"]
    cons = column_conservation(aln)
    L = len(next(iter(aln.values())))
    kept = sum(1 for v in cons if v == v)

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Sequences (species)", len(aln))
    c2.metric("Alignment length", L)
    c3.metric("Columns scored (≤ 50 % gaps)", f"{kept} / {L}")
    c4.metric("Conservation score", f"{res.loc[gene, 'conservation']:.3f}",
              help=f"Mean of log2(20) − entropy over scored columns. Maximum is {MAX_CONS:.2f} bits.")

    st.caption(f"Centre sequence (centre-star): **{rec['centre']}** · sum-of-pairs score "
               f"{int(res.loc[gene, 'sp_score'])} · accessions: "
               + ", ".join(f"{sp} {acc}" for sp, acc in rec["accessions"].items()))

    st.markdown("**Per-column conservation** (log₂20 − entropy; grey = column skipped, > 50 % gaps)")
    # skipped columns are drawn as short grey bars so they stay visible
    df = pd.DataFrame({"position": np.arange(1, L + 1),
                       "conservation": [v if v == v else 0.3 for v in cons],
                       "status": ["scored" if v == v else "skipped (gappy)" for v in cons]})
    chart = alt.Chart(df).mark_bar(size=max(1.0, 900 / L)).encode(
        x=alt.X("position:Q", title="Alignment column", scale=alt.Scale(domain=[1, L])),
        y=alt.Y("conservation:Q", title="bits", scale=alt.Scale(domain=[0, MAX_CONS])),
        color=alt.Color("status:N", scale=alt.Scale(domain=["scored", "skipped (gappy)"],
                                                    range=["#1f77b4", "#c7c7c7"]),
                        legend=alt.Legend(orient="bottom", title=None)),
        tooltip=["position", alt.Tooltip("conservation:Q", format=".2f"), "status"],
    ).properties(height=220)
    st.altair_chart(chart, width="stretch", height=260)

    st.markdown("**Multiple sequence alignment** (darker blue = more conserved column)")
    st.markdown(alignment_html(aln, cons), unsafe_allow_html=True)

    with st.expander("How to read this"):
        st.markdown(
            f"- Each column's entropy H = −Σ p·log₂p is computed from the residues in it, ignoring gaps.\n"
            f"- Conservation = log₂20 − H. A column with one amino acid in every species scores "
            f"{MAX_CONS:.2f} (the maximum); a column where every species differs scores lower.\n"
            f"- With only {len(aln)} sequences, the entropy of a column can be at most log₂{len(aln)} = "
            f"{log2(len(aln)):.2f}, so the lowest possible score here is {MAX_CONS - log2(len(aln)):.2f}. "
            f"Families with few species therefore look more conserved than they may really be.")


# ---------------------------------------------------------------------
# Section 4 - Analysis
# ---------------------------------------------------------------------
def section_analysis(out, seed):
    res = out["results"].reset_index()
    c1, c2, c3 = st.columns([1.2, 1, 1])
    measure = c1.selectbox("Centrality on the x-axis", CENTRALITIES)
    use_rank = c2.toggle("Plot ranks instead of values", help="Spearman correlation is the ordinary "
                         "correlation of the ranks, so this view shows exactly what it measures.")
    drop_seed = c3.toggle(f"Leave out {seed}", help="The seed is the hub by construction. "
                          "Does the pattern hold among the 20 partners alone?")

    data = res[res["protein"] != seed] if drop_seed else res
    data = data.copy()
    data["is_seed"] = np.where(data["protein"] == seed, "seed", "partner")
    x, y = measure, "conservation"
    if use_rank:
        data["x_rank"] = data[measure].rank()
        data["y_rank"] = data["conservation"].rank()
        x, y = "x_rank", "y_rank"

    base = alt.Chart(data).encode(
        x=alt.X(f"{x}:Q", title=f"{measure} {'rank' if use_rank else ''}".strip(), scale=alt.Scale(zero=False)),
        y=alt.Y(f"{y}:Q", title="conservation rank" if use_rank else "conservation (bits)",
                scale=alt.Scale(zero=False)),
        tooltip=["protein", alt.Tooltip(f"{measure}:Q", format=".3f"),
                 alt.Tooltip("conservation:Q", format=".3f"), "n_sequences"],
    )
    pts = base.mark_circle(size=110, opacity=0.85).encode(
        color=alt.Color("is_seed:N", scale=alt.Scale(domain=["partner", "seed"], range=["#1f77b4", "#d62728"]),
                        legend=None))
    labels = base.mark_text(dx=7, dy=-7, align="left", fontSize=11).encode(text="protein")
    trend = base.transform_regression(x, y).mark_line(strokeDash=[4, 4], color="#888")

    sp = spearman_table(data.set_index("protein"))
    sp["strength"] = sp["spearman_rho"].apply(_strength)
    sp["n"] = len(data)

    left, right = st.columns([1.5, 1])
    with left:
        st.altair_chart((pts + labels + trend).properties(height=430), width="stretch")
    with right:
        st.markdown("**Spearman correlation with conservation**")
        st.dataframe(sp.style.format({"spearman_rho": "{:+.3f}", "p_value": "{:.3f}"})
                     .background_gradient(cmap="RdBu", vmin=-1, vmax=1, subset=["spearman_rho"]),
                     hide_index=True)
        st.caption("ρ runs from −1 to +1. A p-value above 0.05 means a correlation this size could "
                   "easily appear by chance with only this many proteins.")

    st.markdown("### Interpretation")
    if INTERPRETATION_FILE.exists():
        text = re.sub(r"<!--.*?-->", "", INTERPRETATION_FILE.read_text(), flags=re.S).strip()
    else:
        text = ""
    if text:
        n_words = len(text.split())
        st.markdown(text)
        (st.caption if n_words <= 200 else st.warning)(f"{n_words} / 200 words")
    else:
        st.info("Write your answer (≤ 200 words) in `assignment1/interpretation.md`; it appears here.")


# ---------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------
def render():
    st.header("Are well-connected proteins well conserved?")
    st.caption("STRING interaction network of a seed protein, centre-star alignments of each "
               "protein's orthologues, and five centrality measures.")

    c1, c2 = st.columns([2, 1])
    seed = c1.text_input("Seed protein (gene name)", value=st.session_state.get("a1_seed", DEFAULT_SEED)
                         ).strip().upper()
    c2.write("")
    c2.write("")
    go = c2.button("Retrieve and analyse", type="primary", use_container_width=True)

    if go:
        st.session_state["a1_seed"] = seed
        if not _has_data(seed):
            with st.status(f"Running pipeline for {seed} (first run downloads data)...", expanded=True) as status:
                try:
                    run(seed, log=lambda line: st.write(f"`{line}`"))
                    status.update(label=f"{seed}: done", state="complete", expanded=False)
                except Exception as e:
                    status.update(label="Pipeline failed", state="error")
                    st.error(f"Could not complete the pipeline: {e}")
                    return

    if not _has_data(seed):
        st.info(f"No saved data for **{seed}** yet. Press **Retrieve and analyse** "
                "(needs internet the first time; afterwards everything loads from disk).")
        return

    out = _load(seed)
    date = retrieval_date(DATA_DIR / seed / "string_partners.json")
    st.success(f"**{seed}**: {len(out['results'])} proteins · data retrieved from STRING and UniProt on "
               f"**{date}** · loaded from local files (no network needed).")

    t1, t2, t3, t4 = st.tabs(["1 · PPI data", "2 · Centrality", "3 · Conservation", "4 · Analysis"])
    with t1:
        section_ppi(out, seed)
    with t2:
        section_centrality(out, seed)
    with t3:
        section_conservation(out, seed)
    with t4:
        section_analysis(out, seed)
