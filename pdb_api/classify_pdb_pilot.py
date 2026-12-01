import csv

def read_csv(filename):
    with open(filename, newline="") as f:
        return list(csv.DictReader(f))

proteins = {
    row["PDB ID"]: row
    for row in read_csv("pdb_pilot_10_protein_history.csv")
}

ligands = {
    row["PDB ID"]: row
    for row in read_csv("pdb_pilot_10_ligand_history.csv")
}

results = []

for pdb_id, protein in proteins.items():
    ligand = ligands[pdb_id]

    p_status = protein["Protein History Status"]
    l_status = ligand["Ligand History Status"]
    l_count = ligand["Older Ligand PDB Count"]

    if p_status == "OLD_PROTEIN_FOUND" and l_status == "NO_OLDER_EXACT_ID" and l_count == "0":
        category = "Provisional Category 2"
        note = "Old protein; no older exact ligand ID found"
    elif p_status == "NO_OLD_PROTEIN_FOUND" and l_status == "NO_OLDER_EXACT_ID" and l_count == "0":
        category = "Provisional Category 4"
        note = "No older protein or exact ligand ID found"
    else:
        category = "Unresolved"
        note = "Requires further protein/ligand validation"

    results.append({
        "PDB ID": pdb_id,
        "Ligand ID": ligand["Ligand ID"],
        "UniProt IDs": protein["UniProt IDs"],
        "Protein History": p_status,
        "Ligand History": l_status,
        "Provisional Category": category,
        "Notes": note
    })

output = "pdb_pilot_10_categories.csv"

with open(output, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=results[0].keys())
    writer.writeheader()
    writer.writerows(results)

for row in results:
    print(row["PDB ID"], row["Provisional Category"])

print("Saved:", output)
