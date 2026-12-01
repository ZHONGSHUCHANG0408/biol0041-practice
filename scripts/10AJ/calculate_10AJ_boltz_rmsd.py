import pickle
import numpy as np
import gemmi
from rdkit import Chem

base = "benchmark_inputs/10AJ"
boltz = f"{base}/boltz/results/boltz_results_10AJ"

ref = gemmi.read_structure("recent_structures/10AJ.cif")
pred = gemmi.read_structure(
    f"{boltz}/predictions/10AJ/10AJ_model_0.cif"
)

# Extract protein CA coordinates in sequence order.
def get_ca(structure):
    coords = []
    for chain in structure[0]:
        if chain.name != "A":
            continue
        for residue in chain:
            if residue.entity_type != gemmi.EntityType.Polymer:
                continue

            atoms = [
                a for a in residue
                if a.name == "CA"
            ]
            if not atoms:
                raise ValueError("Missing CA atom")

            # Choose alternate location A where applicable.
            selected = next(
                (a for a in atoms if a.altloc == "A"),
                atoms[0]
            )
            coords.append([
                selected.pos.x,
                selected.pos.y,
                selected.pos.z
            ])
    return np.array(coords)

ref_ca = get_ca(ref)
pred_ca = get_ca(pred)

assert ref_ca.shape == pred_ca.shape == (421, 3)

# Kabsch: align predicted protein onto reference protein.
pred_center = pred_ca.mean(axis=0)
ref_center = ref_ca.mean(axis=0)

P = pred_ca - pred_center
Q = ref_ca - ref_center

U, S, Vt = np.linalg.svd(P.T @ Q)

D = np.eye(3)
D[2, 2] = np.linalg.det(U @ Vt)

R = U @ D @ Vt

def align(coords):
    return (coords - pred_center) @ R + ref_center

aligned_ca = align(pred_ca)

protein_rmsd = np.sqrt(
    np.mean(np.sum((aligned_ca - ref_ca) ** 2, axis=1))
)

# Read Boltz ligand and its RDKit chemical structure.
with open(f"{boltz}/processed/mols/10AJ.pkl", "rb") as f:
    pred_mol = pickle.load(f)["LIG1"]

pred_ligand = next(
    r for c in pred[0] for r in c
    if r.name == "LIG1"
)

pred_atoms = list(pred_ligand)

if len(pred_atoms) != pred_mol.GetNumAtoms():
    raise ValueError("Ligand atom count mismatch")

for atom, cif_atom in zip(pred_mol.GetAtoms(), pred_atoms):
    if atom.GetSymbol().upper() != cif_atom.element.name.upper():
        raise ValueError("Ligand element order mismatch")

pred_xyz = np.array([
    [a.pos.x, a.pos.y, a.pos.z]
    for a in pred_atoms
])

aligned_ligand = align(pred_xyz)

# Experimental reference ligand.
ref_mol = Chem.SDMolSupplier(
    f"{base}/10AJ_reference_ligand.sdf",
    removeHs=True
)[0]

if ref_mol is None:
    raise ValueError("Cannot read reference ligand")

ref_xyz = np.array(
    ref_mol.GetConformer().GetPositions()
)

# Consider symmetry-equivalent mappings.
matches = pred_mol.GetSubstructMatches(
    ref_mol,
    uniquify=False,
    useChirality=True,
    maxMatches=10000
)

if not matches:
    raise ValueError("Ligand atom mapping failed")

ligand_rmsd = min(
    np.sqrt(np.mean(np.sum(
        (aligned_ligand[list(match)] - ref_xyz) ** 2,
        axis=1
    )))
    for match in matches
)

print("===== 10AJ Boltz-2 =====")
print("Protein CA atoms:", len(ref_ca))
print("Protein CA RMSD:", round(protein_rmsd, 3), "Å")
print("Ligand atoms:", len(pred_atoms))
print("Ligand mappings:", len(matches))
print("Ligand RMSD:", round(ligand_rmsd, 3), "Å")
