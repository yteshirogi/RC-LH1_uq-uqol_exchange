#!/usr/bin/env python3
"""Pool three umbrella replicas using PyMBAR and extract the MFEP profile.

This compact reconstruction uses the archived production window definitions.
The two-segment sampling convention below has not been checked against the
final production scripts. Check it before interpreting small differences.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RT = 0.00831446261815324 * 303.15  # kJ/mol
EDGES = [np.linspace(lo, hi, 25) for lo, hi in [(4., 6.4), (-2.6, -.2), (-1.8, .6)]]


def segment(directory, stem):
    """Read one 5 ns file. Trust the PLUMED field names, not column order."""
    choices = [p for p in directory.glob(stem + "*") if p.name == stem or
               (p.name.startswith(stem + ".") and p.suffix[1:].isdigit()
                and p.name.rsplit(".", 1)[0] == stem)]
    if len(choices) != 1:
        raise ValueError(f"{directory}: supply exactly one {stem} or {stem}.<number>")
    file = choices[0]
    with file.open() as stream:
        header = next((line.split()[2:] for line in stream if line.startswith("#! FIELDS")), [])
    try:
        cols = [header.index(k) for k in ("time", "p.x", "p.y", "p.z")]
    except ValueError as exc:
        raise ValueError(f"{file}: expected PLUMED fields time p.x p.y p.z") from exc
    a = np.loadtxt(file, usecols=cols, ndmin=2)
    if a.shape != (50001, 4) or not np.isfinite(a).all() or not np.allclose(
            np.diff(a[:, 0]), .1, rtol=0, atol=1.e-5):
        raise ValueError(f"{file}: expected 50001 finite frames at 0.1 ps intervals")
    return a[:, 1:]


def samples(directory, stride, offset):
    # Assumption: each segment includes both endpoints. Skip the second 5 ns
    # boundary frame even when its clock restarts. Count the stride continuously.
    first, second = [segment(directory, stem) for stem in ("COLVAR", "COLVAR2")]
    return np.vstack((first, second[1:]))[offset::stride].copy()


def profile_on_path(path, centers, energy):
    """Average populated voxel energies, giving equal weight to each voxel."""
    origin = np.min(centers, axis=0)
    grid = np.rint((centers - origin) / .1).astype(int)
    nearest = np.rint((path - origin) / .1).astype(int)
    profile = []
    for i, point in enumerate(nearest):
        selected = np.all(np.abs(grid - point) <= 1, axis=1)
        if not selected.any():
            raise ValueError(f"empty 3 x 3 x 3 neighborhood for image {i}")
        profile.append(energy[selected].mean())
    return np.asarray(profile)


def estimate(path, centers, kappa, blocks):
    from pymbar import MBAR
    from scipy.spatial.distance import cdist

    xyz = np.concatenate(blocks)
    # Last state has no bias and no samples. The common physical potential
    # cancels because every window has the same temperature and force field.
    counts = np.array([len(b) for b in blocks] + [0])
    u = np.zeros((len(counts), len(xyz)))
    cdist(centers, xyz, metric="sqeuclidean", out=u[:-1])
    u[:-1] *= kappa[:, None] / (2 * RT)
    mbar = MBAR(u, counts, solver_protocol="robust")
    weights = mbar.W_nk[:, -1]
    if not np.isfinite(weights).all() or not np.isclose(weights.sum(), 1.0):
        raise ArithmeticError("invalid unbiased MBAR weights")
    probability, _ = np.histogramdd(xyz, bins=EDGES, weights=weights)
    occupancy, _ = np.histogramdd(xyz, bins=EDGES)
    nonempty = occupancy > 0
    p = probability[nonempty]
    if p.size == 0 or np.any(p <= 0):
        raise ArithmeticError("empty grid or numerical underflow in populated voxel")
    energy = -(RT / 4.184) * np.log(p / p.max())
    cells = np.argwhere(nonempty)
    voxels = np.column_stack([(.5 * (e[1:] + e[:-1]))[cells[:, j]]
                              for j, e in enumerate(EDGES)])
    means = profile_on_path(path, voxels, energy)
    grid = np.column_stack((voxels, occupancy[nonempty], energy))
    overlap = mbar.compute_overlap()["matrix"][:-1, :-1]
    return means, grid, overlap, len(xyz) - int(occupancy.sum())


def write_profile(file, path, pooled, replicas):
    """The pooled estimate and each replica have their own minimum as zero."""
    relative = pooled - pooled.min()
    reps = replicas - replicas.min(axis=1, keepdims=True)
    sem = reps.std(axis=0, ddof=1) / np.sqrt(len(reps))
    with file.open("x", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["image", "x_nm", "y_nm", "z_nm", "F_kcal_mol", "SEM_kcal_mol",
                    "r1_kcal_mol", "r2_kcal_mol", "r3_kcal_mol"])
        for i, point in enumerate(path):
            w.writerow([i, *point, relative[i], sem[i], *reps[:, i]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", choices=("uq", "uqol"), required=True)
    parser.add_argument("--root", type=Path, required=True, help="contains us_straight_drift_1..3")
    parser.add_argument("--out", type=Path, required=True, help="new results directory")
    parser.add_argument("--stride", type=int, default=10, help="sample interval in frames")
    parser.add_argument("--offset", type=int, help="first frame, zero-based (default: stride - 1)")
    args = parser.parse_args()
    offset = args.stride - 1 if args.offset is None else args.offset
    if not 0 <= offset < args.stride <= 100001:
        parser.error("require 0 <= offset < stride <= 100001")
    if args.out.exists():
        raise FileExistsError(args.out)
    with (ROOT / "plumed/windows.tsv").open() as stream:
        rows = [r for r in csv.DictReader(stream, delimiter="\t")
                if r["species"] == args.species and r["use_for_fes"] == "1"]
    names = [r["window"] for r in rows]
    path = np.loadtxt(ROOT / "string" / f"mfep_{args.species}.dat", ndmin=2)
    centers = np.array([[float(r[f"center_{j}_nm"]) for j in "xyz"] for r in rows])
    kappa = np.array([float(r["kappa_kJ_mol_nm2"]) for r in rows])
    expected = {"uq": (37, 22), "uqol": (35, 30)}[args.species]
    if (len(names), len(path)) != expected or len(set(names)) != len(names):
        raise ValueError("unexpected window or image list")
    replicas = []
    for replica in (1, 2, 3):
        directory = args.root / f"us_straight_drift_{replica}"
        replicas.append([samples(directory / name, args.stride, offset) for name in names])
    pooled = [np.concatenate(group) for group in zip(*replicas)]
    profiles = []
    for label, blocks in zip(("r1", "r2", "r3", "pooled"), [*replicas, pooled]):
        values, grid, overlap, outside = estimate(path, centers, kappa, blocks)
        print(f"{label}: {sum(map(len, blocks))} samples, {outside} outside FES grid")
        if label == "pooled":
            args.out.mkdir(parents=True)
            np.savetxt(args.out / "grid.csv", grid, delimiter=",",
                       header="x_nm,y_nm,z_nm,count,F_kcal_mol", comments="")
            np.savetxt(args.out / "overlap.csv", overlap, delimiter=",",
                       header=",".join(names), comments="")
            write_profile(args.out / "profile.csv", path, values, np.asarray(profiles))
        else:
            profiles.append(values)


if __name__ == "__main__":
    main()
