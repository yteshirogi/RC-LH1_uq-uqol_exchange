#!/usr/bin/env python3
"""Compute bidirectional 1D Smoluchowski MFPTs from an MFEP, FES and D(s)."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np


R_J_MOL_K = 8.31446261815324


def path_coordinates(path: Path) -> np.ndarray:
    values = np.loadtxt(path, ndmin=2)
    if values.shape[1] != 3 or len(values) < 2 or not np.isfinite(values).all():
        raise ValueError("path must contain at least two finite rows and exactly three columns")
    return values.astype(float)


def table(path: Path) -> dict[int, dict[str, str]]:
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows or "image" not in rows[0]:
        raise ValueError(f"{path} must be a CSV table with an image column")
    result = {}
    for row in rows:
        image = int(row["image"])
        if image in result:
            raise ValueError(f"duplicate image {image} in {path}")
        result[image] = row
    return result


def value(row: dict[str, str], candidates: tuple[str, ...], label: str) -> float:
    for name in candidates:
        if name in row and row[name] != "":
            result = float(row[name])
            if np.isfinite(result):
                return result
    raise ValueError(f"{label} is missing from CSV row")


def mfpt_us(path: np.ndarray, free_energy: np.ndarray, diffusion: np.ndarray,
            start: int, target: int, temperature: float, subdivisions: int) -> float:
    order = np.arange(start, target + (1 if target >= start else -1), 1 if target >= start else -1)
    xyz = path[order]
    arc = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(xyz, axis=0), axis=1))]
    if np.any(np.diff(arc) <= 0):
        raise ValueError("path contains coincident points between start and target")
    f = free_energy[order]
    d = diffusion[order]
    if np.any(~np.isfinite(d)) or np.any(d <= 0):
        raise ValueError("all local diffusion coefficients must be finite and positive")
    grid = np.r_[np.linspace(arc[:-1], arc[1:], subdivisions, endpoint=False, axis=1).ravel(), arc[-1]]
    beta = 1000.0 / (R_J_MOL_K * temperature)  # kcal/mol -> (kJ/mol)^-1
    reduced = beta * np.interp(grid, arc, f - np.min(f)) * 4.184
    inv_weight = np.exp(-reduced)
    inner = np.r_[0.0, np.cumsum((inv_weight[:-1] + inv_weight[1:]) * np.diff(grid) / 2.0)]
    integrand = np.exp(reduced) * inner / np.interp(grid, arc, d)
    tau_ns = np.sum((integrand[:-1] + integrand[1:]) * np.diff(grid) / 2.0)
    return float(tau_ns * 1e-3)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", type=Path, required=True, help="three-column MFEP coordinates in nm")
    parser.add_argument("--fes", type=Path, required=True,
                        help="CSV with image and F_kcal_mol (or mean_relative_kcal_per_mol)")
    parser.add_argument("--diffusion", type=Path, required=True,
                        help="CSV with image and D_nm2_ns, such as local_diffusion/profile.csv")
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--end", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True, help="new output CSV")
    parser.add_argument("--temperature", type=float, default=303.15)
    parser.add_argument("--subdivisions", type=int, default=4000)
    args = parser.parse_args()
    path = path_coordinates(args.path)
    if not 0 <= args.start < len(path) or not 0 <= args.end < len(path) or args.start == args.end:
        raise ValueError("start and end must be distinct valid image indices")
    if not np.isfinite(args.temperature) or args.temperature <= 0 or args.subdivisions < 2:
        raise ValueError("temperature must be positive and subdivisions must be at least two")
    if args.out.exists():
        raise FileExistsError(f"refusing to overwrite {args.out}")
    fes = table(args.fes)
    diffusion = table(args.diffusion)
    required = set(range(len(path)))
    if set(fes) != required or set(diffusion) != required:
        raise ValueError("FES and diffusion tables must contain exactly every MFEP image")
    for source, records in ((args.fes, fes), (args.diffusion, diffusion)):
        if any(f"{axis}_nm" in records[0] for axis in "xyz"):
            xyz = [[value(records[i], (f"{axis}_nm",), "coordinate") for axis in "xyz"]
                   for i in range(len(path))]
            if not np.allclose(xyz, path, atol=1e-7, rtol=0):
                raise ValueError(f"coordinates in {source} do not match the MFEP")
    f = np.array([value(fes[i], ("F_kcal_mol", "free_energy_kcal_mol", "mean_relative_kcal_per_mol"), "FES") for i in range(len(path))])
    d = np.array([value(diffusion[i], ("D_nm2_ns",), "diffusion") for i in range(len(path))])
    rows = []
    for start, target in ((args.start, args.end), (args.end, args.start)):
        us = mfpt_us(path, f, d, start, target, args.temperature, args.subdivisions)
        if not np.isfinite(us) or us <= 0:
            raise ArithmeticError("non-finite or non-positive MFPT")
        rows.append({"reflecting_start": start, "absorbing_target": target,
                     "temperature_K": f"{args.temperature:.8g}", "mfpt_us": f"{us:.12g}",
                     "mfpt_ms": f"{us / 1000.0:.12g}"})
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote bidirectional MFPTs to {args.out}")


if __name__ == "__main__":
    main()
