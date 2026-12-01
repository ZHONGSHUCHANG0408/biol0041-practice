from pathlib import Path
import gemmi

targets = {
    "10AY": "A1C4S",
    "10DW": "A1C5C",
}

for pdb_id, ligand_id in targets.items():
    path = Path("recent_structures") / f"{pdb_id}.cif"
    block = gemmi.cif.read_file(str(path)).sole_block()
    structure = gemmi.make_structure_from_block(block)
    model = structure[0]

    print(f"\n===== {pdb_id} / {ligand_id} =====")

    ligand_atoms = []
    for chain in model:
        for residue in chain:
            if residue.name == ligand_id:
                for atom in residue:
                    if atom.element.name not in ("H", "D"):
                        ligand_atoms.append(atom.pos)

    if not ligand_atoms:
        print("Ligand not found")
        continue

    for chain in model:
        minimum = float("inf")
        n_contacts = 0

        for residue in chain:
            if residue.entity_type != gemmi.EntityType.Polymer:
                continue

            for atom in residue:
                if atom.element.name in ("H", "D"):
                    continue

                for pos in ligand_atoms:
                    dist = atom.pos.dist(pos)
                    minimum = min(minimum, dist)
                    if dist < 4.0:
                        n_contacts += 1

        if minimum < float("inf"):
            print(
                f"Chain {chain.name}: "
                f"min distance = {minimum:.2f} Å, "
                f"contacts <4 Å = {n_contacts}"
            )
