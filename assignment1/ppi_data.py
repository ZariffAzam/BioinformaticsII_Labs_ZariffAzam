"""
Task 1 - Get the data (STRING + UniProt), with every response cached on disk.

Flow:
    retrieve_ppi_string(seed)          -> partners of the seed, score >= 0.7
    select_proteins(seed, partners)    -> seed + first 20 partners passing the UniProt rule
    (each protein's UniProt family)    -> reviewed orthologue sequences in the 8 species
    retrieve_network(string_ids)       -> all edges among the 21 proteins, score >= 0.7

Every web response is written to  data/<SEED>/...json  together with the date it was
retrieved. On the next run the file is read instead of the network, so the
Streamlit app works offline once the data has been fetched once.
"""

import json
import time
from datetime import date
from pathlib import Path

import pandas as pd
import requests

STRING_API = "https://string-db.org/api/json"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
CALLER_IDENTITY = "secb3103_ppi_app"
HUMAN = 9606
REQUIRED_SCORE = 700          # STRING wants cut-off x 1000  ->  0.7

# The eight species named in the assignment (NCBI taxonomy IDs)
SPECIES = {
    9606: "Human",
    10090: "Mouse",
    10116: "Rat",
    9913: "Bovine",
    9031: "Chicken",
    8355: "African clawed frog",
    7955: "Zebrafish",
    7227: "Fruit fly",
}
MIN_SPECIES = 3
MAX_HUMAN_LENGTH = 1000
N_PARTNERS = 20

DATA_DIR = Path(__file__).parent / "data"




# Caching helper
def _cached(path: Path, fetch, source: str):
    """Return the cached payload at `path`, or call fetch(), save it with the date, return it."""
    if path.exists():
        with open(path) as f:
            return json.load(f)["data"]
    data = fetch()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump({"retrieved": date.today().isoformat(), "source": source, "data": data}, f, indent=1)
    return data


def retrieval_date(path: Path):
    """Date a cached file was downloaded (shown in the app)."""
    if not path.exists():
        return None
    with open(path) as f:
        return json.load(f).get("retrieved")


def _string_get(endpoint: str, params: dict):
    """One STRING request. The API asks for one second between requests."""
    params = {**params, "species": HUMAN, "required_score": REQUIRED_SCORE,
              "caller_identity": CALLER_IDENTITY}
    r = requests.get(f"{STRING_API}/{endpoint}", params=params, timeout=60)
    r.raise_for_status()
    time.sleep(1)
    return r.json()




# Task 1.1 - interaction partners of the seed
def retrieve_ppi_string(target_protein: str, data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Human interaction partners of `target_protein` in STRING with combined score >= 0.7,
    highest score first (ties keep the order STRING returned)."""
    path = Path(data_dir) / target_protein / "string_partners.json"
    rows = _cached(
        path,
        # limit defaults to 10; ask for many so we have enough candidates to filter down to 20
        lambda: _string_get("interaction_partners", {"identifiers": target_protein, "limit": 500}),
        source=f"{STRING_API}/interaction_partners",
    )
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df = df[df["score"] >= REQUIRED_SCORE / 1000]
    # mergesort is a *stable* sort: proteins with equal scores stay in STRING's order
    return df.sort_values("score", ascending=False, kind="mergesort").reset_index(drop=True)




# Task 1.2 / 1.3 - UniProt families
def _uniprot_query(gene: str):
    organisms = " OR ".join(f"organism_id:{t}" for t in SPECIES)
    query = f'(gene_exact:"{gene}") AND (reviewed:true) AND ({organisms})'
    params = {"query": query, "format": "json", "size": 500,
              "fields": "accession,gene_primary,organism_id,length,sequence"}
    r = requests.get(UNIPROT_SEARCH, params=params, timeout=60)
    r.raise_for_status()
    time.sleep(0.3)
    out = []
    for e in r.json().get("results", []):
        genes = e.get("genes") or [{}]
        primary = genes[0].get("geneName", {}).get("value", "")
        out.append({
            "accession": e["primaryAccession"],
            "gene": primary,
            "taxon": e["organism"]["taxonId"],
            "length": e["sequence"]["length"],
            "sequence": e["sequence"]["value"],
        })
    return out


def retrieve_family(gene: str, seed: str, data_dir: Path = DATA_DIR) -> dict:
    """Reviewed UniProt sequences of `gene` in the 8 species.

    Returns {species_name: {"accession", "sequence", "length"}}, keeping only entries whose
    primary gene name is exactly `gene` (case-insensitive: mouse writes Rad51, fish rad51),
    and one entry per species (the first UniProt returns).
    """
    path = Path(data_dir) / seed / "uniprot" / f"{gene}.json"
    entries = _cached(path, lambda: _uniprot_query(gene), source=UNIPROT_SEARCH)
    family = {}
    for e in entries:
        if e["gene"].upper() != gene.upper():
            continue   # gene_exact also matches synonyms - the rule says *same gene name*
        name = SPECIES.get(e["taxon"])
        if name and name not in family:
            family[name] = {"accession": e["accession"], "sequence": e["sequence"],
                            "length": e["length"]}
    return family


def passes_rule(family: dict) -> bool:
    """Task 1.2 rule: >= 3 of the 8 species, and a human sequence of <= 1000 residues."""
    human = family.get("Human")
    return (len(family) >= MIN_SPECIES and human is not None
            and human["length"] <= MAX_HUMAN_LENGTH)


def select_proteins(seed: str, partners: pd.DataFrame, data_dir: Path = DATA_DIR,
                    n_partners: int = N_PARTNERS, progress=None):
    """Walk down the partner list and keep the first `n_partners` that pass the rule.

    Returns (proteins, families, log):
        proteins : list of dicts {gene, string_id, score} - seed first
        families : {gene: family dict}
        log      : DataFrame of every partner checked and why it was kept/skipped
    """
    seed_family = retrieve_family(seed, seed, data_dir)
    seed_id = partners["stringId_A"].iloc[0] if len(partners) else None
    proteins = [{"gene": seed, "string_id": seed_id, "score": None}]
    families = {seed: seed_family}
    log = []

    for _, row in partners.iterrows():
        if len(proteins) - 1 >= n_partners:
            break
        gene = row["preferredName_B"]
        fam = retrieve_family(gene, seed, data_dir)
        ok = passes_rule(fam)
        if not fam:
            reason = "no reviewed UniProt entry with this gene name"
        elif "Human" not in fam:
            reason = "no human entry"
        elif fam["Human"]["length"] > MAX_HUMAN_LENGTH:
            reason = f"human sequence {fam['Human']['length']} aa > {MAX_HUMAN_LENGTH}"
        elif len(fam) < MIN_SPECIES:
            reason = f"only {len(fam)} species"
        else:
            reason = "kept"
        log.append({"gene": gene, "score": row["score"], "n_species": len(fam),
                    "human_length": fam.get("Human", {}).get("length"), "decision": reason})
        if progress:
            progress(gene, reason)
        if ok:
            proteins.append({"gene": gene, "string_id": row["stringId_B"], "score": row["score"]})
            families[gene] = fam
    return proteins, families, pd.DataFrame(log)




# Task 1.4 - all interactions among the chosen proteins
def retrieve_network(seed: str, string_ids: list, data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """All STRING interactions among `string_ids` with score >= 0.7."""
    path = Path(data_dir) / seed / "string_network.json"
    rows = _cached(
        path,
        # STRING wants the identifiers separated by %0d, i.e. a carriage return "\r"
        lambda: _string_get("network", {"identifiers": "\r".join(string_ids)}),
        source=f"{STRING_API}/network",
    )
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df = df[df["score"] >= REQUIRED_SCORE / 1000].copy()
    # drop A-B / B-A duplicates in case the API returns both directions
    key = df.apply(lambda r: tuple(sorted((r["preferredName_A"], r["preferredName_B"]))), axis=1)
    df = df.loc[~key.duplicated()].sort_values("score", ascending=False, kind="mergesort")
    return df.reset_index(drop=True)




# Convenience: run all of Task 1 and save a summary
def get_dataset(seed: str, data_dir: Path = DATA_DIR, progress=None) -> dict:
    partners = retrieve_ppi_string(seed, data_dir)
    proteins, families, log = select_proteins(seed, partners, data_dir, progress=progress)
    network = retrieve_network(seed, [p["string_id"] for p in proteins], data_dir)
    # STRING may call a protein by a slightly different preferred name in the network reply;
    # map everything back to the names we selected, via the stable STRING id
    id2gene = {p["string_id"]: p["gene"] for p in proteins}
    if not network.empty:
        network["preferredName_A"] = network["stringId_A"].map(id2gene).fillna(network["preferredName_A"])
        network["preferredName_B"] = network["stringId_B"].map(id2gene).fillna(network["preferredName_B"])
    seed_dir = Path(data_dir) / seed
    return {
        "seed": seed,
        "partners": partners,
        "proteins": proteins,
        "families": families,
        "selection_log": log,
        "network": network,
        "retrieved": retrieval_date(seed_dir / "string_partners.json"),
    }
