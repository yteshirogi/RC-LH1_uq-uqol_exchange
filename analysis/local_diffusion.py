#!/usr/bin/env python3
"""Estimate MFEP-parallel local diffusion from short, unrestrained trajectories.

The trajectory layout is ``transition_{replica}/i{image}/COM_POSITION``.  Each
COM_POSITION file contains ``time_ps x_nm y_nm z_nm`` rows.  The time origin is
assigned to the nearest MFEP image, the displacement is projected onto the
local MFEP tangent, and the slope of the variance through the origin is fitted
over 0--100 ps.  The three replicas are summarized independently before their
mean and SEM are reported.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np


def read_path(path: Path) -> np.ndarray:
    values = np.loadtxt(path, ndmin=2)
    if values.shape[1] != 3 or len(values) < 2:
        raise ValueError("MFEP path must contain at least two rows and exactly three columns")
    if not np.isfinite(values).all():
        raise ValueError(f"non-finite MFEP coordinate in {path}")
    return values.astype(float)


def tangents(path: np.ndarray) -> np.ndarray:
    edges = np.diff(path, axis=0)
    lengths = np.linalg.norm(edges, axis=1)
    if np.any(lengths == 0):
        raise ValueError("MFEP contains coincident neighboring images")
    unit = edges / lengths[:, None]
    tangent = np.vstack((unit[0], unit[:-1] + unit[1:], unit[-1]))
    norm = np.linalg.norm(tangent, axis=1)
    if np.any(norm == 0):
        raise ValueError("MFEP tangent is undefined at an image")
    return tangent / norm[:, None]


def trajectory_file(root: Path, replica: int, image: int) -> Path:
    primary = root / f"transition_{replica}" / f"i{image}" / "COM_POSITION"
    legacy = root / f"transition_{replica}" / f"COM_POSITION_i{image}"
    if primary.is_file():
        return primary
    if legacy.is_file():
        return legacy
    raise FileNotFoundError(
        f"missing trajectory for replica {replica}, image {image}: {primary}"
    )


def load_trajectory(path: Path, frame_dt_ps: float) -> np.ndarray:
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 4 or len(data) < 2:
        raise ValueError(f"{path} must contain time_ps and three coordinates")
    if not np.isfinite(data).all():
        raise ValueError(f"non-finite trajectory value in {path}")
    expected = np.arange(len(data), dtype=float) * frame_dt_ps
    if not np.allclose(data[:, 0], expected, rtol=0, atol=max(1e-6, frame_dt_ps * 1e-5)):
        raise ValueError(f"{path} does not have regular {frame_dt_ps:g} ps sampling from t=0")
    return data[:, 1:4]


def one_replica(root: Path, replica: int, path: np.ndarray, tangent: np.ndarray,
                frame_dt_ps: float, max_lag_ps: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n_images = len(path)
    lags = np.arange(1, int(round(max_lag_ps / frame_dt_ps)) + 1, dtype=int)
    if len(lags) == 0 or not np.isclose(lags[-1] * frame_dt_ps, max_lag_ps):
        raise ValueError("max-lag-ps must be a positive integer multiple of frame-dt-ps")
    sums = np.zeros((n_images, len(lags)), dtype=float)
    squares = np.zeros_like(sums)
    counts = np.zeros_like(sums, dtype=np.int64)

    for launch in range(n_images):
        positions = load_trajectory(trajectory_file(root, replica, launch), frame_dt_ps)
        nearest = np.linalg.norm(positions[:, None, :] - path[None, :, :], axis=2).argmin(axis=1)
        projected = positions @ tangent.T
        for image in np.unique(nearest):
            origins = np.flatnonzero(nearest == image)
            for col, lag in enumerate(lags):
                valid = origins[origins + lag < len(positions)]
                if len(valid) == 0:
                    continue
                displacement = projected[valid + lag, image] - projected[valid, image]
                sums[image, col] += displacement.sum()
                squares[image, col] += np.dot(displacement, displacement)
                counts[image, col] += len(displacement)

    variance = np.full_like(sums, np.nan)
    valid = counts >= 2
    with np.errstate(divide="ignore", invalid="ignore"):
        variance[valid] = (squares[valid] - sums[valid] ** 2 / counts[valid]) / (counts[valid] - 1)
    tau_ns = lags * frame_dt_ps / 1000.0
    diffusion = np.full(n_images, np.nan)
    for image in range(n_images):
        if np.all(np.isfinite(variance[image])):
            diffusion[image] = np.dot(tau_ns, variance[image]) / (2.0 * np.dot(tau_ns, tau_ns))
    return diffusion, counts[:, -1], variance, counts


def write_new(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite {path}")
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", type=Path, required=True, help="three-column MFEP coordinates in nm")
    parser.add_argument("--trajectories", type=Path, required=True,
                        help="root containing transition_1..transition_3")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--frame-dt-ps", type=float, default=10.0)
    parser.add_argument("--max-lag-ps", type=float, default=100.0)
    args = parser.parse_args()
    if args.frame_dt_ps <= 0 or args.max_lag_ps <= 0:
        raise ValueError("frame and lag intervals must be positive")
    if args.out.exists():
        raise FileExistsError(f"refusing to use existing output directory {args.out}")
    path = read_path(args.path)
    tangent = tangents(path)
    args.out.mkdir(parents=True)
    replica_rows: list[dict[str, object]] = []
    lag_rows: list[dict[str, object]] = []
    estimates = []
    for replica in (1, 2, 3):
        diffusion, origins, variance, lag_counts = one_replica(
            args.trajectories, replica, path, tangent, args.frame_dt_ps, args.max_lag_ps
        )
        if not np.isfinite(diffusion).all() or np.any(diffusion <= 0):
            raise ValueError(f"insufficient positive diffusion estimates in replica {replica}")
        estimates.append(diffusion)
        for image, value in enumerate(diffusion):
            replica_rows.append({"image": image, "replica": replica, "D_nm2_ns": f"{value:.12g}",
                                 f"origins_{args.max_lag_ps:g}ps": int(origins[image])})
        for image in range(len(path)):
            for col, value in enumerate(variance[image], start=1):
                lag_rows.append({"image": image, "replica": replica,
                                 "lag_ps": col * args.frame_dt_ps,
                                 "origins": int(lag_counts[image, col - 1]),
                                 "variance_nm2": f"{value:.12g}"})
    estimates = np.asarray(estimates)
    mean = estimates.mean(axis=0)
    sem = estimates.std(axis=0, ddof=1) / np.sqrt(estimates.shape[0])
    profile_rows = []
    for image, xyz in enumerate(path):
        profile_rows.append({"image": image, "x_nm": f"{xyz[0]:.12g}", "y_nm": f"{xyz[1]:.12g}",
                             "z_nm": f"{xyz[2]:.12g}", "D_nm2_ns": f"{mean[image]:.12g}",
                             "SEM_nm2_ns": f"{sem[image]:.12g}", "n_replicas": 3})
    write_new(args.out / "profile.csv", profile_rows,
              ["image", "x_nm", "y_nm", "z_nm", "D_nm2_ns", "SEM_nm2_ns", "n_replicas"])
    write_new(args.out / "replicas.csv", replica_rows,
              ["image", "replica", "D_nm2_ns", "origins_100ps"])
    write_new(args.out / "lag_variance.csv", lag_rows,
              ["image", "replica", "lag_ps", "origins", "variance_nm2"])
    print(f"Wrote {len(path)} images and three replicas to {args.out}")


if __name__ == "__main__":
    main()
