"""Lab 2 - Pairwise sequence alignment"""
import html

import streamlit as st

PAGE = {
    "title": "Lab 2: Sequence Alignment",
    "icon": "🧬",
    "section": "Labs",
    "order": 2,
    "description": "Needleman-Wunsch / Smith-Waterman with the DP matrix and backtrace path.",
}


def align(seq1, seq2, mode, match, mismatch, gap):
    """Needleman-Wunsch (mode='Global') or Smith-Waterman (mode='Local').

    Returns: score, aligned1, aligned2, matrix, path
      matrix : (len(seq1)+1) x (len(seq2)+1) list of lists
      path   : list of (i, j) cells visited during the backtrace
    """
    n, m = len(seq1), len(seq2)
    local = (mode == "Local")

    # 1. Initialise the matrix
    H = [[0] * (m + 1) for _ in range(n + 1)]
    if not local:
        for i in range(1, n + 1):
            H[i][0] = i * gap
        for j in range(1, m + 1):
            H[0][j] = j * gap

    # 2. Fill the matrix
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            diag = H[i - 1][j - 1] + s
            up = H[i - 1][j] + gap
            left = H[i][j - 1] + gap
            best = max(diag, up, left)
            if local:
                best = max(best, 0)
            H[i][j] = best

    # 3. Pick the starting cell of the backtrace
    if local:
        i, j, top = 0, 0, 0
        for r in range(n + 1):
            for c in range(m + 1):
                if H[r][c] > top:
                    top, i, j = H[r][c], r, c
    else:
        i, j = n, m
    score = H[i][j]

    # 4. Backtrace
    a1, a2 = [], []
    path = [(i, j)]
    while i > 0 or j > 0:
        if local and H[i][j] == 0:
            break
        if i > 0 and j > 0:
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
        if i > 0 and j > 0 and H[i][j] == H[i - 1][j - 1] + s:
            a1.append(seq1[i - 1])
            a2.append(seq2[j - 1])
            i, j = i - 1, j - 1
        elif i > 0 and H[i][j] == H[i - 1][j] + gap:
            a1.append(seq1[i - 1])
            a2.append("-")
            i -= 1
        else:
            a1.append("-")
            a2.append(seq2[j - 1])
            j -= 1
        path.append((i, j))

    return score, "".join(reversed(a1)), "".join(reversed(a2)), H, path


def format_alignment(a1, a2, width=60):
    # Three-line view (seq1 / match marks / seq2), wrapped every `width` columns
    marks = "".join("|" if x == y and x != "-" else " " for x, y in zip(a1, a2))
    blocks = []
    for k in range(0, len(a1), width):
        blocks.append(f"{a1[k:k + width]}\n{marks[k:k + width]}\n{a2[k:k + width]}")
    return "\n\n".join(blocks)


def matrix_to_html(H, seq1, seq2, path):
    # HTML table of the matrix, with the backtrace path highlighted
    on_path = set(path)
    start = path[0]
    rows = ["-"] + list(seq1)
    cols = ["-"] + list(seq2)

    out = ['<div style="overflow-x:auto"><table style="border-collapse:collapse;'
           'text-align:center;font-family:monospace">']
    out.append("<tr><th></th>" + "".join(
        f'<th style="padding:4px 8px">{html.escape(c)}</th>' for c in cols) + "</tr>")
    for i, r in enumerate(rows):
        out.append(f'<tr><th style="padding:4px 8px">{html.escape(r)}</th>')
        for j in range(len(cols)):
            style = "padding:4px 8px;border:1px solid rgba(128,128,128,0.4);"
            if (i, j) == start:
                style += "background:#ef6c00;color:#fff;font-weight:bold;"
            elif (i, j) in on_path:
                style += "background:#ffd54f;color:#000;font-weight:bold;"
            out.append(f'<td style="{style}">{H[i][j]}</td>')
        out.append("</tr>")
    out.append("</table></div>")
    return "".join(out)


def clean_sequence(text):
    return "".join(text.split()).upper()


def render():
    st.header(PAGE["title"])

    mode = st.radio("Alignment type", ["Global", "Local"], horizontal=True,
                    help="Global = Needleman-Wunsch, Local = Smith-Waterman")

    col_a, col_b = st.columns(2)
    seq1_in = col_a.text_area("Sequence 1", value="GATTACA", height=100)
    seq2_in = col_b.text_area("Sequence 2", value="GCATGCU", height=100)

    if "last_sequence" in st.session_state:
        st.caption("A sequence was retrieved in Lab 1. Paste it above to align it.")

    st.markdown("**Scoring**")
    s1, s2, s3 = st.columns(3)
    match_score = s1.number_input("Match score", value=1, step=1)
    mismatch_score = s2.number_input("Mismatch score", value=-1, step=1)
    gap_score = s3.number_input("Gap score", value=-2, step=1)

    run_align = st.button("Align")

    if run_align:
        seq1 = clean_sequence(seq1_in)
        seq2 = clean_sequence(seq2_in)

        if seq1 == "" or seq2 == "":
            st.warning("Please enter both sequences.")
        elif len(seq1) > 300 or len(seq2) > 300:
            st.warning("Sequences are limited to 300 characters to keep the matrix readable.")
        else:
            score, a1, a2, H, path = align(
                seq1, seq2, mode, match_score, mismatch_score, gap_score)

            st.success(f"{mode} alignment score: {score}")

            st.markdown("**Aligned sequences**")
            if a1 == "":
                st.info("No positive-scoring local alignment was found.")
            else:
                st.code(format_alignment(a1, a2), language=None)
                matches = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
                st.caption(f"Alignment length: {len(a1)} | Matches: {matches} | "
                           f"Identity: {matches / len(a1):.1%}")

            st.markdown("**Alignment matrix and backtrace path**")
            st.markdown(matrix_to_html(H, seq1, seq2, path), unsafe_allow_html=True)
            st.caption("Yellow cells = backtrace path. Orange cell = where the backtrace starts.")
