"""
Run the whole pipeline once (needs internet the first time):

    python -m assignment1.run_pipeline RAD51   (from the app folder)

Outputs in data/RAD51/:
    string_partners.json, string_network.json, uniprot/<GENE>.json   (raw responses + date)
    msa/<GENE>.json                                                  (computed alignments)
    selection_log.csv, results.csv, spearman.csv
Later runs read everything from disk: nothing is downloaded or re-aligned twice.
"""
import json
import sys
import time
from pathlib import Path

import pandas as pd

from .alignment import build_msa, conservation_score, sp_score
from .network_analysis import generate_network, get_centralities, spearman_table
from .ppi_data import DATA_DIR, get_dataset


def family_msa(seed: str, gene: str, family: dict, data_dir: Path = DATA_DIR) -> dict:
    """Alignment of one family, cached in data/<seed>/msa/<gene>.json.
    The cache stores the input accessions; if the family changes, the MSA is recomputed."""
    path = Path(data_dir) / seed / "msa" / f"{gene}.json"
    accessions = {sp: e["accession"] for sp, e in family.items()}
    if path.exists():
        cached = json.load(open(path))
        if cached["accessions"] == accessions:
            return cached
    seqs = {sp: e["sequence"] for sp, e in family.items()}
    t = time.time()
    msa, info = build_msa(seqs, return_info=True)
    record = {
        "gene": gene,
        "accessions": accessions,
        "centre": info["centre"],
        "alignment": msa,
        "seconds": round(time.time() - t, 2),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    json.dump(record, open(path, "w"), indent=1)
    return record


def run(seed: str, data_dir: Path = DATA_DIR, verbose: bool = True, log=None):
    """log: optional function that receives each progress line (the app shows them live)."""
    say = log or (print if verbose else (lambda *a, **k: None))
    say(f"== Task 1: data for {seed}")
    ds = get_dataset(seed, data_dir, progress=lambda g, why: say(f"   {g:10s} {why}"))
    proteins = [p["gene"] for p in ds["proteins"]]
    say(f"   {len(proteins)} proteins, {len(ds['network'])} edges")

    say("== Task 2: alignments and conservation")
    rows = []
    msas = {}
    for gene in proteins:
        rec = family_msa(seed, gene, ds["families"][gene], data_dir)
        msas[gene] = rec
        aln = rec["alignment"]
        rows.append({
            "protein": gene,
            "n_sequences": len(aln),
            "species": ", ".join(aln),
            "alignment_length": len(next(iter(aln.values()))),
            "sp_score": sp_score(aln),
            "conservation": conservation_score(aln),
        })
        say(f"   {gene:10s} {len(aln)} seqs  conservation={rows[-1]['conservation']:.3f}")
    cons = pd.DataFrame(rows).set_index("protein")

    say("== Task 3: network and centralities")
    G = generate_network(ds["network"], nodes=proteins)
    cent = get_centralities(G)
    results = cent.join(cons)
    sp = spearman_table(results)
    say(sp.to_string(index=False))

    out = Path(data_dir) / seed
    ds["selection_log"].to_csv(out / "selection_log.csv", index=False)
    results.to_csv(out / "results.csv")
    sp.to_csv(out / "spearman.csv", index=False)
    return {"dataset": ds, "graph": G, "msas": msas, "results": results, "spearman": sp}


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "RAD51")
