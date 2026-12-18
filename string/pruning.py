#!/usr/bin/env python3
"""Greedy MFEP pruning with optional swarm-drift filtering.

This is a standalone, data-independent implementation of the pruning used for
the RC--LH1 string calculations.  It keeps the historical greedy rule:

1. Starting at the first raw point, inspect future points in order of their
   direct distance from the current point.
2. A non-neighbour can replace the immediate next point only when it is closer
   than that neighbour and the endpoint-drift test accepts the merge.
3. The immediate next point is always retained as a fallback.

The drift summary is expected to contain the historical columns
``image, mean_start_x, mean_start_y, mean_start_z, mean_drift_x,
mean_drift_y, mean_drift_z, ...``.  Its first column is used as the raw-path
index exactly as in the original analysis (zero-based NumPy indexing).  This
means that endpoint rows can be absent from the summary.

Example
-------
    python pruning.py \\
        --path mfep_raw50.dat \\
        --drift swarm_drift_summary50.dat \\
        --out pruning50

The output directory must not already exist.  This prevents accidental
overwriting of an earlier result.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Sequence

import numpy as np


def load_path(path: Path) -> np.ndarray:
    """Load an endpoint-containing Cartesian path with shape ``(N, 3)``."""
    try:
        points = np.loadtxt(path, comments="#", ndmin=2, dtype=float)
    except (OSError, ValueError) as exc:
        raise ValueError(f"Could not read path '{path}': {exc}") from exc

    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError(
            f"Path must contain exactly three numeric columns; got {points.shape}"
        )
    if len(points) < 2:
        raise ValueError("Path must contain at least two points.")
    if not np.isfinite(points).all():
        raise ValueError("Path contains non-finite coordinates.")
    return points


def load_drift(path: Path, n_points: int) -> np.ndarray:
    """Map a historical drift summary onto raw-path indices.

    The returned array is ``NaN`` where no usable drift is available.  The
    mapping intentionally follows the original checker: summary column 0 is
    converted to an integer and used directly as the raw point index; drift
    components are columns 4--6.
    """
    try:
        observed = np.loadtxt(path, comments="#", ndmin=2, dtype=float)
    except (OSError, ValueError) as exc:
        raise ValueError(f"Could not read drift summary '{path}': {exc}") from exc

    if observed.ndim != 2 or observed.shape[1] < 7:
        raise ValueError(
            "Drift summary must contain at least seven columns: "
            "image, three start coordinates, and three drift components."
        )
    if not np.isfinite(observed[:, :7]).all():
        raise ValueError("Drift summary contains non-finite values in its first 7 columns.")

    raw_indices = observed[:, 0]
    if not np.equal(raw_indices, np.floor(raw_indices)).all():
        raise ValueError("Drift-summary image indices must be integers.")
    indices = raw_indices.astype(int)
    if np.any(indices < 0) or np.any(indices >= n_points):
        raise ValueError(
            f"Drift-summary image index is outside raw path range 0..{n_points - 1}."
        )

    drift = np.full((n_points, 3), np.nan, dtype=float)
    drift[indices] = observed[:, 4:7]
    return drift


def distance_matrix(points: np.ndarray) -> np.ndarray:
    """Return the pairwise Euclidean distance matrix."""
    delta = points[:, None, :] - points[None, :, :]
    return np.linalg.norm(delta, axis=2)


def drift_at(drift: np.ndarray | None, index: int) -> np.ndarray | None:
    """Return a finite drift vector or ``None`` when it is unavailable."""
    if drift is None or index < 0 or index >= len(drift):
        return None
    value = drift[index]
    return value if np.isfinite(value).all() else None


def accept_merge_by_drift(
    points: np.ndarray,
    left_index: int,
    right_index: int,
    drift: np.ndarray | None,
    margin: float = 0.0,
    missing_policy: str = "accept",
    verbose: bool = False,
) -> bool:
    """Apply the historical two-endpoint drift test to a merge candidate."""
    if drift is None or right_index <= left_index + 1:
        return True

    left_drift = drift_at(drift, left_index)
    right_drift = drift_at(drift, right_index)

    left_support = False
    right_support = False
    left_merge = np.nan
    left_next = np.nan
    right_merge = np.nan
    right_previous = np.nan

    if left_drift is not None:
        left_position = points[left_index] + left_drift
        left_merge = np.linalg.norm(left_position - points[right_index])
        left_next = np.linalg.norm(left_position - points[left_index + 1])
        left_support = left_merge < left_next * (1.0 - margin)

    if right_drift is not None:
        right_position = points[right_index] + right_drift
        right_merge = np.linalg.norm(right_position - points[left_index])
        right_previous = np.linalg.norm(right_position - points[right_index - 1])
        right_support = right_merge < right_previous * (1.0 - margin)

    has_drift = left_drift is not None or right_drift is not None
    if not has_drift:
        accepted = missing_policy == "accept"
    else:
        # Both endpoints must support the direct merge when any drift is known.
        accepted = left_support and right_support

    if verbose:
        print(
            f"drift check {left_index}->{right_index}: "
            f"left={left_support}, right={right_support}, accepted={accepted}, "
            f"d_merge=({left_merge:.6g}, {right_merge:.6g}), "
            f"d_neighbour=({left_next:.6g}, {right_previous:.6g})"
        )
    return accepted


def prune_greedy(
    points: np.ndarray,
    distances: np.ndarray,
    tol: float = 0.0,
    max_skip: int | None = None,
    drift: np.ndarray | None = None,
    drift_margin: float = 0.0,
    drift_missing_policy: str = "accept",
    verbose: bool = False,
) -> list[int]:
    """Return retained raw indices using the original future-only greedy rule."""
    n_points = len(points)
    kept = [0]
    current = 0

    while current < n_points - 1:
        immediate = current + 1
        candidate_end = (
            n_points
            if max_skip is None
            else min(n_points, current + max_skip + 1)
        )
        candidates = sorted(
            range(immediate, candidate_end),
            key=lambda index: distances[current, index],
        )

        chosen = immediate
        for candidate in candidates:
            if candidate == immediate:
                continue

            if distances[current, candidate] >= distances[current, immediate] * (1.0 - tol):
                continue

            if accept_merge_by_drift(
                points,
                current,
                candidate,
                drift,
                margin=drift_margin,
                missing_policy=drift_missing_policy,
                verbose=verbose,
            ):
                chosen = candidate
                break

        kept.append(chosen)
        current = chosen

    return kept


def remove_consecutive_duplicates(points: np.ndarray, eps: float = 1.0e-12) -> np.ndarray:
    """Remove only consecutive duplicate points, preserving both endpoints."""
    if len(points) <= 2:
        return points
    kept = [points[0]]
    for point in points[1:]:
        if np.linalg.norm(point - kept[-1]) > eps:
            kept.append(point)
    return np.asarray(kept, dtype=float)


def resample_equal_arc_length(points: np.ndarray, n_points: int) -> np.ndarray:
    """Linearly resample a polyline at equal arc-length intervals."""
    points = remove_consecutive_duplicates(np.asarray(points, dtype=float))
    if len(points) < 2:
        raise ValueError("At least two non-duplicate points are required.")
    if n_points < 2:
        raise ValueError("n_points must be at least two.")

    segment_lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
    total_length = float(np.sum(segment_lengths))
    if total_length <= 0.0:
        raise ValueError("Total path length is zero.")

    cumulative = np.zeros(len(points), dtype=float)
    cumulative[1:] = np.cumsum(segment_lengths)
    targets = np.linspace(0.0, total_length, n_points)
    result = np.zeros((n_points, 3), dtype=float)
    segment = 0

    for output_index, target in enumerate(targets):
        while segment < len(segment_lengths) - 1 and cumulative[segment + 1] < target:
            segment += 1
        start = cumulative[segment]
        end = cumulative[segment + 1]
        fraction = 0.0 if end == start else (target - start) / (end - start)
        result[output_index] = (
            (1.0 - fraction) * points[segment] + fraction * points[segment + 1]
        )

    result[0] = points[0]
    result[-1] = points[-1]
    return result


def write_results(
    output: Path,
    kept: Sequence[int],
    pruned: np.ndarray,
    resampled: np.ndarray,
    metadata: dict,
) -> None:
    """Write all results into a newly created output directory."""
    output.mkdir(parents=True, exist_ok=False)
    kept_array = np.asarray(kept, dtype=int)
    np.savetxt(
        output / "kept_indices.tsv",
        np.column_stack((kept_array, kept_array + 1)),
        fmt="%d",
        delimiter="\t",
        header="kept_index_0based\tkept_index_1based",
        comments="# ",
    )
    np.savetxt(output / "pruned_path.dat", pruned, fmt="%.10f")
    np.savetxt(output / "resampled_path.dat", resampled, fmt="%.10f")
    (output / "summary.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Greedy MFEP pruning with optional swarm-drift filtering."
    )
    parser.add_argument(
        "--path",
        required=True,
        type=Path,
        help="Raw MFEP path: a whitespace-delimited N x 3 coordinate file.",
    )
    parser.add_argument(
        "--drift",
        type=Path,
        default=None,
        help="Optional swarm drift summary; columns 0 and 4:7 are used.",
    )
    parser.add_argument(
        "--out",
        required=True,
        type=Path,
        help="New result directory; it must not already exist.",
    )
    parser.add_argument(
        "--tol",
        type=float,
        default=0.0,
        help="Relative distance tolerance for a candidate merge (default: 0).",
    )
    parser.add_argument(
        "--max-skip",
        type=int,
        default=None,
        help="Maximum number of raw points to skip (default: unlimited).",
    )
    parser.add_argument(
        "--drift-margin",
        type=float,
        default=0.0,
        help="Relative margin required by each drift endpoint (default: 0).",
    )
    parser.add_argument(
        "--drift-missing-policy",
        choices=("accept", "reject"),
        default="accept",
        help="Action when neither merge endpoint has drift (default: accept).",
    )
    parser.add_argument(
        "--resample-count",
        choices=("pruned", "original"),
        default="pruned",
        help="Number of equal-arc-length output points (default: pruned count).",
    )
    parser.add_argument(
        "--verbose-drift",
        action="store_true",
        help="Print the endpoint-drift decision for each candidate merge.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    if args.max_skip is not None and args.max_skip < 0:
        raise SystemExit("--max-skip must be non-negative.")

    points = load_path(args.path)
    drift = load_drift(args.drift, len(points)) if args.drift is not None else None
    distances = distance_matrix(points)
    kept = prune_greedy(
        points,
        distances,
        tol=args.tol,
        max_skip=args.max_skip,
        drift=drift,
        drift_margin=args.drift_margin,
        drift_missing_policy=args.drift_missing_policy,
        verbose=args.verbose_drift,
    )
    pruned = points[kept]
    resampled_count = len(pruned) if args.resample_count == "pruned" else len(points)
    resampled = resample_equal_arc_length(pruned, resampled_count)

    metadata = {
        "path": str(args.path),
        "drift": None if args.drift is None else str(args.drift),
        "mode": "greedy",
        "tol": args.tol,
        "max_skip": args.max_skip,
        "drift_margin": args.drift_margin,
        "drift_missing_policy": args.drift_missing_policy,
        "resample_count_mode": args.resample_count,
        "raw_count": len(points),
        "pruned_count": len(pruned),
        "resampled_count": len(resampled),
    }
    write_results(args.out, kept, pruned, resampled, metadata)

    print(
        f"Wrote {len(kept)} retained points, {len(pruned)} pruned points, "
        f"and {len(resampled)} resampled points to {args.out}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
