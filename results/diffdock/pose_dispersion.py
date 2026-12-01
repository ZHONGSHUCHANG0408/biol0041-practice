import argparse
import csv
import re
import statistics
from pathlib import Path

import numpy as np
from rdkit import Chem


def read_pose(path):
    mol = Chem.SDMolSupplier(
        str(path), removeHs=False, sanitize=False
    )[0]
    if mol is None or mol.GetNumConformers() == 0:
        raise ValueError(f"Cannot read pose: {path}")

    atoms = [atom.GetSymbol() for atom in mol.GetAtoms()]
    coords = np.array(mol.GetConformer().GetPositions())

    if not np.isfinite(coords).all():
        raise ValueError(f"Invalid coordinates: {path}")

    return atoms, coords


def calculate_dispersion(directory):
    reference_path = directory / "rank1.sdf"
    ref_atoms, ref_coords = read_pose(reference_path)

    files = sorted(
        directory.glob("rank*_confidence*.sdf"),
        key=lambda p: int(re.search(r"rank(\d+)", p.name).group(1))
    )

    if len(files) < 2:
        raise ValueError("Need at least 2 ranked pose files.")

    results = []

    for path in files:
        atoms, coords = read_pose(path)

        if atoms != ref_atoms:
            raise ValueError(
                f"Atom count/order differs in {path.name}"
            )

        # Same calculation as Aiman's code:
        # mean corresponding-atom distance to rank1.
        distances = np.linalg.norm(coords - ref_coords, axis=1)
        mean_distance = float(np.mean(distances))

        results.append({
            "pose": path.name,
            "mean_distance_A": mean_distance
        })

    values = [r["mean_distance_A"] for r in results]

    output = directory / "pose_dispersion_results.csv"
    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)

    print(f"Number of poses: {len(results)}")
    print(f"Number of ligand atoms: {len(ref_atoms)}")
    print(f"Mean dispersion: {statistics.mean(values):.3f} Å")
    print(f"Standard deviation: {statistics.stdev(values):.3f} Å")
    print(f"Results saved to: {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    calculate_dispersion(args.directory)
