import csv
import math
import re
from pathlib import Path

import numpy as np
from rdkit import Chem

reference_path = Path(
    "benchmark_inputs/10AJ/10AJ_reference_ligand.sdf"
)

prediction_dir = (
    Path.home()
    / "DiffDock/results/benchmark_10AJ/10AJ"
)

output_path = Path(
    "benchmark_inputs/10AJ/10AJ_diffdock_rmsd.csv"
)

def read_molecule(path):
    mol = Chem.SDMolSupplier(
        str(path),
        removeHs=False
    )[0]

    if mol is None or mol.GetNumConformers() == 0:
        raise ValueError(f"Cannot read molecule: {path}")

    return Chem.RemoveHs(mol)

reference = read_molecule(reference_path)
ref_coords = np.array(
    reference.GetConformer().GetPositions()
)

results = []

files = list(
    prediction_dir.glob("rank*_confidence*.sdf")
)

files.sort(
    key=lambda p: int(
        re.search(r"rank(\d+)", p.name).group(1)
    )
)

if len(files) != 10:
    raise ValueError(
        f"Expected 10 ranked poses, found {len(files)}"
    )

for path in files:
    predicted = read_molecule(path)

    if predicted.GetNumAtoms() != reference.GetNumAtoms():
        raise ValueError(
            f"Different atom counts: {path.name}"
        )

    # Map reference atoms to predicted atoms.
    # Include chemically equivalent atom mappings.
    matches = predicted.GetSubstructMatches(
        reference,
        uniquify=False,
        useChirality=True,
        maxMatches=10000
    )

    if not matches:
        raise ValueError(
            f"No valid atom mapping: {path.name}"
        )

    pred_coords = np.array(
        predicted.GetConformer().GetPositions()
    )

    rmsd_values = []

    for match in matches:
        mapped_coords = pred_coords[list(match)]

        # IMPORTANT:
        # No structural alignment is performed.
        squared_distances = np.sum(
            (mapped_coords - ref_coords) ** 2,
            axis=1
        )

        rmsd = math.sqrt(
            float(np.mean(squared_distances))
        )

        rmsd_values.append(rmsd)

    best_rmsd = min(rmsd_values)

    rank = int(
        re.search(r"rank(\d+)", path.name).group(1)
    )

    results.append({
        "Rank": rank,
        "RMSD_A": round(best_rmsd, 4),
        "Atom_Mappings_Checked": len(matches),
        "Below_2A": best_rmsd < 2.0
    })

with output_path.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(results[0].keys())
    )
    writer.writeheader()
    writer.writerows(results)

print("\n===== 10AJ DiffDock RMSD =====")

for row in results:
    print(
        f"Rank {row['Rank']}: "
        f"RMSD = {row['RMSD_A']:.4f} Å"
    )

print("\nTop-ranked RMSD:", results[0]["RMSD_A"], "Å")
print(
    "Best-of-10 RMSD:",
    min(r["RMSD_A"] for r in results),
    "Å"
)
print(
    "Poses below 2 Å:",
    sum(r["Below_2A"] for r in results),
    "/10"
)
print("Saved:", output_path)
