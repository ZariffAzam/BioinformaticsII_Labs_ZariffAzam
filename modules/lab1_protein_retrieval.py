"""Lab 1 - Protein retrieval and basic analysis."""
import pandas as pd
import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

PAGE = {
    "title": "Lab 1: Protein Retrieval",
    "icon": "🔎",
    "section": "Labs",
    "order": 1,
    "description": "Fetch a protein record and compute length, composition, MW and pI.",
}

Entrez.email = "zariff@graduate.utm.my"


def retrieve_data(id):
    # Retrieve a protein record for the given ID.
    handle = Entrez.efetch(db="protein", id=id, rettype="gb", retmode="text")
    record = SeqIO.read(handle, "genbank")
    handle.close()
    return record


def get_basic_analysis(sequence):
    # Return length, amino acid composition, molecular weight, and pI
    analysis = ProteinAnalysis(str(sequence))
    length = len(sequence)
    composition = analysis.count_amino_acids()
    mol_weight = analysis.molecular_weight()
    pI = analysis.isoelectric_point()
    return length, composition, mol_weight, pI


def render():
    st.header(PAGE["title"])

    protein_id = st.text_input('Enter Uniprot ID')
    retrieve = st.button('Retrieve')
    with st.expander("Example IDs"):
        st.write("***Q6ZWK4*** - RHEX_HUMAN")
        st.write("***Q92692*** - NECT2_HUMAN")
        st.write("***U6BYK3*** - MIMOS_MIMPU")

    if retrieve:
        if protein_id != "":
            try:
                record = retrieve_data(protein_id)
                length, composition, mw, pI = get_basic_analysis(record.seq)

                # keep the sequence so other pages (e.g. Lab 2) can use it
                st.session_state["last_sequence"] = str(record.seq)

                st.success(f"Retrieved: {record.id}")

                info_tab, analysis_tab = st.tabs(["Basic Info", "Analysis"])

                with info_tab:
                    st.write("**Name:**", record.name)
                    st.write("**Description:**", record.description)
                    st.write("**Organism:**", record.annotations.get("organism", "N/A"))
                    with st.expander("Show sequence"):
                        st.code(str(record.seq))

                with analysis_tab:
                    c1, c2, c3 = st.columns(3)
                    c1.metric("Length (aa)", length)
                    c2.metric("Mol. weight (Da)", f"{mw:,.2f}")
                    c3.metric("Isoelectric point", f"{pI:.2f}")

                    st.subheader("Amino acid composition")
                    df = pd.DataFrame(composition.items(), columns=["Amino acid", "Count"])
                    st.bar_chart(df.set_index("Amino acid"))
                    st.dataframe(df)

            except Exception as e:
                st.error(f"Could not retrieve or analyse that ID: {e}")
        else:
            st.warning('Please enter Uniprot ID')
