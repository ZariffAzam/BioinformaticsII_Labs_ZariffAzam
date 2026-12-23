"""Tab 1 helpers: download a genome from NCBI and describe it."""
import requests

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

SAMPLE_GENOMES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}


class GenomeError(Exception):
    """Raised with a message that is safe to show to the user."""


def fetch_genome(accession: str):
    """Download one nucleotide record as FASTA. Returns (description, sequence).

    The first line of the reply (starting with '>') is the description; the remaining
    lines are the sequence, joined into one string.
    """
    accession = accession.strip()
    if not accession:
        raise GenomeError("Please enter an accession.")
    try:
        r = requests.get(EFETCH, params={"db": "nuccore", "id": accession,
                                         "rettype": "fasta", "retmode": "text"}, timeout=30)
    except requests.RequestException as e:
        raise GenomeError(f"Could not reach NCBI: {e.__class__.__name__}. Check your internet connection.")
    text = r.text.strip()
    # NCBI answers an unknown id with an HTTP error or a short 'Error: ...' / empty body
    if r.status_code != 200 or not text.startswith(">"):
        raise GenomeError(f"NCBI has no nucleotide record for accession '{accession}'.")
    lines = text.splitlines()
    description = lines[0][1:].strip()
    sequence = "".join(line.strip() for line in lines[1:]).upper()
    if not sequence:
        raise GenomeError(f"The record for '{accession}' contains no sequence.")
    return description, sequence


def gc_content(seq: str) -> float:
    """Percentage of G and C among all bases."""
    return 100.0 * (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0
