import csv
import json
from pathlib import Path
from urllib.request import urlopen

BASE = "https://data.rcsb.org/rest/v1/core"

def get_json(url):
    with urlopen(url, timeout=30) as response:
        return json.load(response)

input_file = Path("pdb_pilot_10_reviewed.csv")
output_file = Path("pdb_pilot_10_uniprot.csv")

with input_file.open(newline="") as f:
    rows = list(csv.DictReader(f))

results = []

for row in rows:
    pdb_id = row["PDB ID"].upper()
    ligand_id = row["Ligand ID"]

    try:
        entry = get_json(f"{BASE}/entry/{pdb_id}")
        entity_ids = entry.get(
            "rcsb_entry_container_identifiers", {}
        ).get("polymer_entity_ids", [])

        accessions = set()

        for entity_id in entity_ids:
            entity = get_json(
                f"{BASE}/polymer_entity/{pdb_id}/{entity_id}"
            )

            identifiers = entity.get(
                "rcsb_polymer_entity_container_identifiers", {}
            ).get("reference_sequence_identifiers", []) or []

            for identifier in identifiers:
                if identifier.get("database_name") == "UniProt":
                    accession = identifier.get("database_accession")
                    if accession:
                        accessions.add(accession)

        uniprot_ids = ";".join(sorted(accessions))
        status = "OK" if accessions else "NO_UNIPROT_MAPPING"

    except Exception as e:
        uniprot_ids = ""
        status = f"ERROR: {e}"

    print(pdb_id, ligand_id, uniprot_ids, status)

    results.append({
        "PDB ID": pdb_id,
        "Ligand ID": ligand_id,
        "UniProt IDs": uniprot_ids,
        "Status": status
    })

with output_file.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(results[0].keys())
    )
    writer.writeheader()
    writer.writerows(results)

print("Saved:", output_file)
