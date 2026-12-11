"""End-to-end run against fake STRING/UniProt replies (no internet needed).
Checks the selection rule, caching (second run makes zero requests) and the output shapes."""
import random
import sys
import tempfile
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from assignment1 import ppi_data  # noqa: E402
from assignment1 import run_pipeline  # noqa: E402

rng = random.Random(3)
AA = "ACDEFGHIKLMNPQRSTVWY"
GENES = [f"G{i}" for i in range(30)]
SEED = "SEEDX"
TAXA = list(ppi_data.SPECIES)


def _seq(n):
    return "".join(rng.choice(AA) for _ in range(n))


# G3 has a human sequence > 1000 aa, G5 has only 2 species, G7 has no UniProt entry
UNIPROT = {}
for g in [SEED] + GENES:
    if g == "G7":
        UNIPROT[g] = []
        continue
    n_sp = 2 if g == "G5" else rng.randint(3, 8)
    base = _seq(1200 if g == "G3" else rng.randint(60, 150))
    UNIPROT[g] = [{"primaryAccession": f"{g}_{t}", "genes": [{"geneName": {"value": g.lower()}}],
                   "organism": {"taxonId": t}, "sequence": {"length": len(base), "value": base}}
                  for t in TAXA[:n_sp]]
    # a synonym hit that must be ignored
    UNIPROT[g].append({"primaryAccession": "SYN", "genes": [{"geneName": {"value": "OTHER"}}],
                       "organism": {"taxonId": 9606}, "sequence": {"length": 5, "value": "AAAAA"}})

PARTNERS = [{"preferredName_A": SEED, "preferredName_B": g, "stringId_A": "9606.S",
             "stringId_B": f"9606.{g}", "score": round(0.99 - i * 0.01, 3)} for i, g in enumerate(GENES)]
calls = []


def fake_get(url, params=None, timeout=None):
    calls.append(url)
    r = mock.Mock()
    r.raise_for_status = lambda: None
    if url.endswith("interaction_partners"):
        r.json = lambda: PARTNERS
    elif url.endswith("network"):
        ids = params["identifiers"].split("\r")
        edges = [{"preferredName_A": a.split(".")[1], "preferredName_B": b.split(".")[1],
                  "stringId_A": a, "stringId_B": b, "score": 0.8}
                 for i, a in enumerate(ids) for b in ids[i + 1:] if rng.random() < 0.3]
        edges += [{"preferredName_A": "S", "preferredName_B": b.split(".")[1], "stringId_A": "9606.S",
                   "stringId_B": b, "score": 0.9} for b in ids[1:]]
        r.json = lambda: edges
    else:
        gene = params["query"].split('"')[1]
        r.json = lambda: {"results": UNIPROT[gene]}
    return r


def test_end_to_end():
    with tempfile.TemporaryDirectory() as d, \
            mock.patch("assignment1.ppi_data.requests.get", fake_get), mock.patch("assignment1.ppi_data.time.sleep"):
        out = run_pipeline.run(SEED, Path(d), verbose=False)
        prots = [p["gene"] for p in out["dataset"]["proteins"]]
        assert len(prots) == 21 and prots[0] == SEED
        assert not {"G3", "G5", "G7"} & set(prots)
        assert prots[1:] == [g for g in GENES if g not in {"G3", "G5", "G7"}][:20]
        assert out["results"].shape[0] == 21
        assert out["graph"].number_of_nodes() == 21
        assert out["results"].loc[SEED, "degree"] == 1.0     # seed touches everyone
        n_calls = len(calls)
        run_pipeline.run(SEED, Path(d), verbose=False)       # second run: all from disk
        assert len(calls) == n_calls
        print(out["results"].round(3).head())
        print(out["spearman"])


if __name__ == "__main__":
    test_end_to_end()
    print("PASS test_end_to_end")
