import re
import csv
import statistics
from pathlib import Path
import numpy as np
from rdkit import Chem

base = Path("benchmark_inputs/10AJ")
diffdock_dir = Path.home() / "DiffDock/results/benchmark_10AJ/10AJ"

def read_sdf(path):
    mols = [
        Chem.RemoveHs(m)
        for m in Chem.SDMolSupplier(str(path), removeHs=False)
        if m is not None
    ]
    return mols

diffdock_files = sorted(
    diffdock_dir.glob("rank*_confidence*.sdf"),
    key=lambda p: int(re.search(r"rank(\d+)", p.name).group(1))
)

diffdock = [read_sdf(p)[0] for p in diffdock_files]
vina = read_sdf(base / "vina/10AJ_vina_output.sdf")

def calculate(name, poses, output):
    if len(poses) != 10:
        raise ValueError(f"{name}: expected 10 poses, got {len(poses)}")

    ref = poses[0]
    ref_xyz = np.array(ref.GetConformer().GetPositions())
    results = []

    for rank, mol in enumerate(poses, 1):
        xyz = np.array(mol.GetConformer().GetPositions())

        mappings = mol.GetSubstructMatches(
            ref,
            uniquify=False,
            useChirality=True,
            maxMatches=10000
        )

        if not mappings:
            raise ValueError(f"{name} rank {rank}: atom mapping failed")

        # Mean corresponding-atom distance, no alignment.
        # Use the best symmetry-equivalent mapping.
        distance = min(
            float(np.mean(np.linalg.norm(
                xyz[list(mapping)] - ref_xyz, axis=1
            )))
            for mapping in mappings
        )

        results.append({
            "Rank": rank,
            "Mean_distance_to_Rank1_A": round(distance, 4)
        })

    with open(output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)

    values = [r["Mean_distance_to_Rank1_A"] for r in results]

    print(f"\n===== {name} =====")
    print("Poses:", len(poses))
    print("Mean dispersion:", round(statistics.mean(values), 3), "Å")
    print("Standard deviation:", round(statistics.stdev(values), 3), "Å")
    print("Saved:", output)

calculate(
    "DiffDock",
    diffdock,
    base / "10AJ_diffdock_dispersion.csv"
)

calculate(
    "Vina",
    vina,
    base / "vina/10AJ_vina_dispersion.csv"
)
