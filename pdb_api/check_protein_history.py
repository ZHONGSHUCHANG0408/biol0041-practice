import csv
import json
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError

API = "https://search.rcsb.org/rcsbsearch/v2/query"
CUTOFF = "2024-01-01"

def search_old_pdb(uniprot):
    payload = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": uniprot
            }
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": 1000}
        }
    }

    # First find all PDB entries matching the UniProt ID.
    request = Request(
        API,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST"
    )

    try:
        with urlopen(request, timeout=60) as response:
            data = json.load(response)
    except HTTPError as e:
        if e.code == 204:
            return [], 0
        raise

    ids = [
        item["identifier"].upper()
        for item in data.get("result_set", [])
    ]

    # Fetch release dates for the matched entries.
    old_ids = []
    for pdb_id in ids:
        url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
        with urlopen(url, timeout=30) as response:
            entry = json.load(response)

        release_date = entry.get(
            "rcsb_accession_info", {}
        ).get("initial_release_date", "")[:10]

        if release_date and release_date < CUTOFF:
            old_ids.append(pdb_id)

    return sorted(set(old_ids)), len(ids)


with open("pdb_pilot_10_uniprot.csv", newline="") as f:
    rows = list(csv.DictReader(f))

cache = {}
results = []

for row in rows:
    accessions = [
        x.strip()
        for x in row["UniProt IDs"].split(";")
        if x.strip()
    ]

    old_union = set()
    details = []

    for accession in accessions:
        if accession not in cache:
            try:
                cache[accession] = search_old_pdb(accession)
            except Exception as e:
                cache[accession] = None
                print("ERROR:", accession, e)

        result = cache[accession]

        if result is None:
            details.append(f"{accession}: ERROR")
            continue

        old_ids, total = result
        old_union.update(old_ids)
        details.append(
            f"{accession}: {len(old_ids)} older entries"
        )

    status = (
        "NO_UNIPROT_MAPPING" if not accessions
        else "CHECK_REQUIRED" if any(cache[a] is None for a in accessions)
        else "OLD_PROTEIN_FOUND" if old_union
        else "NO_OLD_PROTEIN_FOUND"
    )

    print(row["PDB ID"], status, "; ".join(details), flush=True)

    results.append({
        **row,
        "Protein History Status": status,
        "Older PDB Count": len(old_union),
        "Older PDB Examples": ";".join(sorted(old_union)[:10]),
        "Query Details": "; ".join(details)
    })

output = Path("pdb_pilot_10_protein_history.csv")
with output.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=results[0].keys())
    writer.writeheader()
    writer.writerows(results)

print("Saved:", output)
