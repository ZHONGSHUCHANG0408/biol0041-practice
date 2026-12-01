import json
from urllib.request import urlopen

BASE = "https://data.rcsb.org/rest/v1/core"

for pdb_id in ["10AY", "10DW"]:
    print(f"\n===== {pdb_id} =====")

    with urlopen(f"{BASE}/entry/{pdb_id}", timeout=30) as r:
        entry = json.load(r)

    entity_ids = entry.get(
        "rcsb_entry_container_identifiers", {}
    ).get("polymer_entity_ids", [])

    for entity_id in entity_ids:
        with urlopen(
            f"{BASE}/polymer_entity/{pdb_id}/{entity_id}",
            timeout=30
        ) as r:
            entity = json.load(r)

        identifiers = entity.get(
            "rcsb_polymer_entity_container_identifiers", {}
        )

        chains = identifiers.get("auth_asym_ids", [])
        refs = identifiers.get(
            "reference_sequence_identifiers", []
        ) or []

        uniprot = [
            x.get("database_accession")
            for x in refs
            if x.get("database_name") == "UniProt"
        ]

        description = entity.get(
            "rcsb_polymer_entity", {}
        ).get("pdbx_description", "")

        print(
            f"Chains: {chains} | "
            f"UniProt: {uniprot} | "
            f"Protein: {description}"
        )
