import json
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError

SEARCH_API = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_API = "https://data.rcsb.org/rest/v1/core"
CUTOFF = "2024-01-01"

def read_fasta(path):
    sequences = {}
    name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            sequences[name] = ""
        elif name:
            sequences[name] += line.strip()
    return sequences

def search_sequence(sequence):
    query = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "value": sequence,
                "target": "pdb_protein_sequence",
                "evalue_cutoff": 1,
                "identity_cutoff": 0.9
            }
        },
        "return_type": "polymer_entity",
        "request_options": {
            "paginate": {"start": 0, "rows": 1000}
        }
    }

    request = Request(
        SEARCH_API,
        data=json.dumps(query).encode(),
        headers={"Content-Type": "application/json"},
        method="POST"
    )

    try:
        with urlopen(request, timeout=60) as response:
            if response.status == 204:
                return [], 0
            data = json.load(response)
    except HTTPError as e:
        if e.code == 204:
            return [], 0
        raise

    ids = [
        item["identifier"]
        for item in data.get("result_set", [])
    ]
    return ids, data.get("total_count", len(ids))

def get_release_date(pdb_id):
    with urlopen(f"{DATA_API}/entry/{pdb_id}", timeout=30) as r:
        data = json.load(r)
    return data.get(
        "rcsb_accession_info", {}
    ).get("initial_release_date", "")[:10]

sequences = read_fasta("10BT_antibody_sequences.fasta")
results = []
cache = {}

for name, sequence in sequences.items():
    print(f"\nSearching {name} ({len(sequence)} aa)...", flush=True)
    matches, total = search_sequence(sequence)
    print("Total similar polymer entities:", total)

    old_hits = []
    for entity_id in matches:
        pdb_id = entity_id.split("_")[0]
        if pdb_id not in cache:
            cache[pdb_id] = get_release_date(pdb_id)
        if cache[pdb_id] and cache[pdb_id] < CUTOFF:
            old_hits.append(entity_id)

    print("Older matches:", len(old_hits))
    print("Examples:", old_hits[:10])

    results.append({
        "Chain": name,
        "Sequence Length": len(sequence),
        "Identity Threshold": 0.9,
        "Total Matches": total,
        "Older Matches": len(old_hits),
        "Older Examples": ";".join(old_hits[:10]),
        "Complete Search": len(matches) == total
    })

output = Path("10BT_sequence_history.json")
output.write_text(json.dumps(results, indent=2))
print("\nSaved:", output)
