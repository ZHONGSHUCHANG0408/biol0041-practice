import csv
import json
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError

BASE = "https://data.rcsb.org/rest/v1/core/chemcomp/"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"

def get_chemcomp(ligand_id):
    with urlopen(BASE + ligand_id, timeout=30) as r:
        return json.load(r)

def search_inchikey(key):
    payload = {
        "query": {
            "type": "terminal",
            "service": "text_chem",
            "parameters": {
                "attribute": "rcsb_chem_comp_descriptor.InChIKey",
                "operator": "exact_match",
                "value": key
            }
        },
        "return_type": "mol_definition",
        "request_options": {
            "paginate": {"start": 0, "rows": 1000}
        }
    }

    request = Request(
        SEARCH,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST"
    )

    with urlopen(request, timeout=60) as r:
        if r.status == 204:
            return []
        body = r.read()
        if not body:
            return []
        data = json.loads(body)

    return [
        item["identifier"]
        for item in data.get("result_set", [])
    ]

with open("pdb_pilot_10_uniprot.csv", newline="") as f:
    rows = list(csv.DictReader(f))

cache = {}
results = []

for row in rows:
    ligand_id = row["Ligand ID"]

    if ligand_id not in cache:
        try:
            data = get_chemcomp(ligand_id)
            desc = data.get("rcsb_chem_comp_descriptor", {})
            key = desc.get("InChIKey", "")
            smiles = desc.get("SMILES", "")

            matches = search_inchikey(key) if key else []

            cache[ligand_id] = (key, smiles, matches, "OK")
        except Exception as e:
            cache[ligand_id] = ("", "", [], f"ERROR: {e}")

    key, smiles, matches, status = cache[ligand_id]

    alternative_ids = [
        x for x in matches if x != ligand_id
    ]

    print(
        row["PDB ID"],
        ligand_id,
        "Matching IDs:", matches,
        status,
        flush=True
    )

    results.append({
        "PDB ID": row["PDB ID"],
        "Ligand ID": ligand_id,
        "SMILES": smiles,
        "InChIKey": key,
        "Matching Chemical Component IDs": ";".join(matches),
        "Alternative IDs": ";".join(alternative_ids),
        "Search Status": status
    })

output = Path("pdb_pilot_10_chemical_identity.csv")

with output.open("w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=results[0].keys()
    )
    writer.writeheader()
    writer.writerows(results)

print("Saved:", output)
