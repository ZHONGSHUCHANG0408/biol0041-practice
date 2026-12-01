from pathlib import Path
import csv
import numpy as np
from rdkit import Chem

base = Path("benchmark_inputs/10AJ")

ref_path = base / "10AJ_reference_ligand.sdf"
vina_path = base / "vina/10AJ_vina_output.sdf"
out_path = base / "vina/10AJ_vina_rmsd.csv"

ref = Chem.SDMolSupplier(str(ref_path), removeHs=True)[0]
poses = list(Chem.SDMolSupplier(str(vina_path), removeHs=True))

if ref is None or any(m is None for m in poses):
    raise ValueError("Failed to read ligand structures")

if len(poses) != 10:
    raise ValueError(f"Expected 10 poses, found {len(poses)}")

ref_xyz = np.array(ref.GetConformer().GetPositions())
results = []

for rank, pred in enumerate(poses, start=1):
    if pred.GetNumAtoms() != ref.GetNumAtoms():
        raise ValueError(f"Atom count mismatch at rank {rank}")

    mappings = pred.GetSubstructMatches(
        ref,
        uniquify=False,
        useChirality=True,
        maxMatches=10000
    )

    if not mappings:
        raise ValueError(f"No atom mapping for rank {rank}")

    pred_xyz = np.array(pred.GetConformer().GetPositions())

    rmsd = min(
        np.sqrt(np.mean(np.sum(
            (pred_xyz[list(mapping)] - ref_xyz) ** 2,
            axis=1
        )))
        for mapping in mappings
    )

    results.append({
        "Rank": rank,
        "RMSD_A": round(float(rmsd), 4),
        "Below_2A": bool(rmsd < 2.0)
    })

with open(out_path, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=results[0].keys())
    writer.writeheader()
    writer.writerows(results)

print("===== 10AJ Vina RMSD =====")
for row in results:
    print(f"Rank {row['Rank']}: {row['RMSD_A']:.4f} Å")

print("\nVina Rank 1 RMSD:", results[0]["RMSD_A"], "Å")
print("Vina Best-of-10 RMSD:",
      min(r["RMSD_A"] for r in results), "Å")
print("Vina poses below 2 Å:",
      sum(r["Below_2A"] for r in results), "/10")
print("Saved:", out_path)
