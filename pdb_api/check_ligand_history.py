import csv
import json
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError

API = "https://search.rcsb.org/rcsbsearch/v2/query"
CUTOFF = "2024-01-01"

def search_ligand(ligand_id):
    payload = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
                        "operator": "exact_match",
                        "value": ligand_id
                    }
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_accession_info.initial_release_date",
                        "operator": "less",
                        "value": CUTOFF
                    }
                }
            ]
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": 10}
        }
    }

    request = Request(
        API,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST"
    )

    try:
        with urlopen(request, timeout=60) as response:
            if response.status == 204:
                return 0, [], "NO_OLDER_EXACT_ID"
            body = response.read()
            if not body.strip():
                raise RuntimeError(
                    f"Unexpected empty response: HTTP {response.status}"
                )
            data = json.loads(body)
    except HTTPError as e:
        if e.code == 204:
            return 0, [], "OK"
        raise

    ids = [
        item["identifier"]
        for item in data.get("result_set", [])
    ]

    return data.get("total_count", len(ids)), ids, "OK"


with open("pdb_pilot_10_uniprot.csv", newline="") as f:
    rows = list(csv.DictReader(f))

cache = {}
results = []

for row in rows:
    ligand_id = row["Ligand ID"]

    if ligand_id not in cache:
        try:
            cache[ligand_id] = search_ligand(ligand_id)
        except Exception as e:
            cache[ligand_id] = (None, [], f"ERROR: {e}")

    count, examples, status = cache[ligand_id]

    print(
        row["PDB ID"],
        ligand_id,
        "Older entries:", count,
        status,
        flush=True
    )

    results.append({
        **row,
        "Ligand History Status": status,
        "Older Ligand PDB Count": count,
        "Older Ligand PDB Examples": ";".join(examples),
    })

output = Path("pdb_pilot_10_ligand_history.csv")

with output.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=results[0].keys()
    )
    writer.writeheader()
    writer.writerows(results)

print("Saved:", output)
