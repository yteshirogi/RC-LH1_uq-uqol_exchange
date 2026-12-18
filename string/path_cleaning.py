"""Numerical path-cleaning routines shared by the two original string calculations.

Extracted without directory-management, scheduler or plotting code.
Optional module. Requires NumPy and Python 3.10+.
"""
import numpy as np


def consecutive_distances(points: np.ndarray) -> np.ndarray:
    if len(points) < 2:
        return np.array([])
    return np.linalg.norm(np.diff(points, axis=0), axis=1)


def calc_distance_matrix(points: np.ndarray) -> np.ndarray:
    diff = points[:, None, :] - points[None, :, :]
    return np.linalg.norm(diff, axis=2)


def remove_consecutive_duplicates(points: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    """
    Consecutive duplicate points can cause zero-length segments.
    Keep endpoints and remove only consecutive duplicates.
    """
    if len(points) <= 2:
        return points

    kept = [points[0]]
    for p in points[1:]:
        if np.linalg.norm(p - kept[-1]) > eps:
            kept.append(p)

    return np.asarray(kept, dtype=float)


def get_drift_at_point_index(
    mean_drift_by_point_index: np.ndarray,
    idx: int,
):
    """
    Get mean drift vector at a given MFEP point index.

    raw_points indices:
        0              : start endpoint
        1 ... n_images : internal images
        n_images + 1   : end endpoint

    Endpoints usually have NaN drift.
    """
    if mean_drift_by_point_index is None:
        return None

    if idx < 0 or idx >= len(mean_drift_by_point_index):
        return None

    drift = mean_drift_by_point_index[idx]

    if not np.isfinite(drift).all():
        return None

    return drift


def accept_merge_by_drift(
    points: np.ndarray,
    left_idx: int,
    right_idx: int,
    mean_drift_by_point_index: np.ndarray | None,
    margin: float = 0.0,
    missing_policy: str = "accept",
    verbose: bool = False,
):
    """
    Accept/reject a merge candidate using endpoint drift.

    Candidate:
        Connect left_idx -> right_idx directly and remove intermediate images.

    Example:
        left_idx = i-2
        right_idx = i+1

        This merge cuts i-1 and i.

    Acceptance rule:
        Accept if either of the following is true.

        1. Left-end drift supports the merge:
            points[left_idx] + drift[left_idx]
            is closer to points[right_idx] than to points[left_idx + 1].

        2. Right-end drift supports the merge:
            points[right_idx] + drift[right_idx]
            is closer to points[left_idx] than to points[right_idx - 1].

    margin:
        Distance margin for conservative acceptance.

        Left condition:
            d(left_drifted, right) < d(left_drifted, left+1) * (1 - margin)

        Right condition:
            d(right_drifted, left) < d(right_drifted, right-1) * (1 - margin)

        Use margin = 0.0 for simple nearest-distance comparison.
        Use margin = 0.05 to require 5% stronger support.

    missing_policy:
        "accept":
            If no drift is available for either endpoint, accept the
            distance-based merge candidate.

        "reject":
            If no drift is available for either endpoint, reject the
            distance-based merge candidate.

    Returns
    -------
    accept : bool
    info : dict
    """
    if mean_drift_by_point_index is None:
        return True, {
            "reason": "no_drift_filter",
            "left_support": False,
            "right_support": False,
            "left_d_merge": np.nan,
            "left_d_next": np.nan,
            "right_d_merge": np.nan,
            "right_d_prev": np.nan,
        }

    if right_idx <= left_idx + 1:
        # Adjacent images are not a merge candidate.
        return True, {
            "reason": "adjacent_no_merge",
            "left_support": False,
            "right_support": False,
            "left_d_merge": np.nan,
            "left_d_next": np.nan,
            "right_d_merge": np.nan,
            "right_d_prev": np.nan,
        }

    left_drift = get_drift_at_point_index(
        mean_drift_by_point_index,
        left_idx,
    )

    right_drift = get_drift_at_point_index(
        mean_drift_by_point_index,
        right_idx,
    )

    left_support = False
    right_support = False

    left_d_merge = np.nan
    left_d_next = np.nan
    right_d_merge = np.nan
    right_d_prev = np.nan

    # ------------------------------------------------------------
    # Left endpoint test:
    # Does drift from left_idx point closer to right_idx
    # than to the next original image left_idx + 1?
    # ------------------------------------------------------------
    if left_drift is not None:
        left_drifted_pos = points[left_idx] + left_drift

        left_d_merge = np.linalg.norm(left_drifted_pos - points[right_idx])

        left_d_next = np.linalg.norm(left_drifted_pos - points[left_idx + 1])

        left_support = left_d_merge < left_d_next * (1.0 - margin)

    # ------------------------------------------------------------
    # Right endpoint test:
    # Does drift from right_idx point closer to left_idx
    # than to the previous original image right_idx - 1?
    # ------------------------------------------------------------
    if right_drift is not None:
        right_drifted_pos = points[right_idx] + right_drift

        right_d_merge = np.linalg.norm(right_drifted_pos - points[left_idx])

        right_d_prev = np.linalg.norm(right_drifted_pos - points[right_idx - 1])

        right_support = right_d_merge < right_d_prev * (1.0 - margin)

    has_any_drift = (left_drift is not None) or (right_drift is not None)

    if not has_any_drift:
        accept = missing_policy == "accept"
        reason = "missing_endpoint_drift"
    else:
        accept = left_support and right_support
        reason = "endpoint_drift_checked"

    if verbose:
        print(
            f"Drift merge check: {left_idx} -> {right_idx} | "
            f"left_support={left_support}, "
            f"right_support={right_support}, "
            f"accept={accept}, "
            f"left_d_merge={left_d_merge:.6f}, "
            f"left_d_next={left_d_next:.6f}, "
            f"right_d_merge={right_d_merge:.6f}, "
            f"right_d_prev={right_d_prev:.6f}, "
            f"margin={margin:.4f}"
        )

    return accept, {
        "reason": reason,
        "left_support": left_support,
        "right_support": right_support,
        "left_d_merge": left_d_merge,
        "left_d_next": left_d_next,
        "right_d_merge": right_d_merge,
        "right_d_prev": right_d_prev,
    }


def prune_local(
    points: np.ndarray,
    tol: float = 0.0,
    max_iter: int = 10000,
    mean_drift_by_point_index: np.ndarray | None = None,
    drift_margin: float = 0.0,
    drift_missing_policy: str = "accept",
    drift_verbose: bool = False,
):
    """
    Local 3-point pruning with optional mean-drift filter.

    Distance-based candidate:
        For consecutive images i-1, i, i+1, remove i if:

            d(i-1, i+1) < d(i-1, i) * (1 - tol)

    Drift-based acceptance:
        The distance-based merge candidate is accepted only if the mean drift
        vector is closer to the post-merge direct path i-1 -> i+1 than to
        the pre-merge local path i-1 -> i -> i+1.
    """
    keep = list(range(len(points)))

    changed = True
    iteration = 0

    while changed and iteration < max_iter:
        changed = False
        iteration += 1

        j = 1
        while j < len(keep) - 1:
            left = keep[j - 1]
            mid = keep[j]
            right = keep[j + 1]

            d_left_mid = np.linalg.norm(points[left] - points[mid])
            d_left_right = np.linalg.norm(points[left] - points[right])

            distance_candidate = d_left_right < d_left_mid * (1.0 - tol)

            if distance_candidate:
                accept, info = accept_merge_by_drift(
                    points=points,
                    left_idx=left,
                    right_idx=right,
                    mean_drift_by_point_index=mean_drift_by_point_index,
                    margin=drift_margin,
                    missing_policy=drift_missing_policy,
                    verbose=drift_verbose,
                )

                if accept:
                    del keep[j]
                    changed = True
                    j = max(1, j - 1)
                else:
                    j += 1
            else:
                j += 1

    if iteration >= max_iter:
        print(f"Warning: prune_local reached max_iter={max_iter}.")

    return keep


def prune_greedy_future(
    points: np.ndarray,
    dist_matrix: np.ndarray,
    tol: float = 0.0,
    max_skip: int | None = None,
    mean_drift_by_point_index: np.ndarray | None = None,
    drift_margin: float = 0.0,
    drift_missing_policy: str = "accept",
    drift_verbose: bool = False,
):
    """
    Future-only greedy pruning with optional mean-drift filter.

    First, distance-based non-neighbor candidates are sorted by distance.
    Then, each candidate is accepted only if mean drift supports the
    post-merge direct path more than the pre-merge path.
    """
    n = len(points)
    keep = [0]
    cur = 0

    while cur < n - 1:
        immediate_next = cur + 1

        if max_skip is None:
            candidate_end = n
        else:
            candidate_end = min(n, cur + max_skip + 1)

        candidates = np.arange(immediate_next, candidate_end)

        # Sort future candidates by distance from cur.
        candidates = sorted(candidates, key=lambda idx: dist_matrix[cur, idx])

        chosen = immediate_next

        for cand in candidates:
            cand = int(cand)

            # Immediate next is always the fallback.
            if cand == immediate_next:
                continue

            # Distance-based condition.
            if dist_matrix[cur, cand] >= dist_matrix[cur, immediate_next] * (1.0 - tol):
                continue

            # Drift-based condition.
            accept, info = accept_merge_by_drift(
                points=points,
                left_idx=cur,
                right_idx=cand,
                mean_drift_by_point_index=mean_drift_by_point_index,
                margin=drift_margin,
                missing_policy=drift_missing_policy,
                verbose=drift_verbose,
            )

            if accept:
                chosen = cand
                break

        keep.append(chosen)
        cur = chosen

    return keep


def resample_equal_arc_length(points: np.ndarray, n_points: int) -> np.ndarray:
    """
    Resample a polyline with equal arc-length spacing.

    points:
        path points including start and end.

    n_points:
        number of output points including start and end.
    """
    points = np.asarray(points, dtype=float)
    points = remove_consecutive_duplicates(points)

    if len(points) < 2:
        raise ValueError("At least two points are required for resampling.")

    if n_points < 2:
        raise ValueError("n_points must be at least 2.")

    seg_lengths = consecutive_distances(points)
    total_length = float(np.sum(seg_lengths))

    if total_length <= 0.0:
        raise ValueError("Total path length is zero.")

    cumulative = np.zeros(len(points), dtype=float)
    cumulative[1:] = np.cumsum(seg_lengths)

    target_lengths = np.linspace(0.0, total_length, n_points)
    resampled = np.zeros((n_points, 3), dtype=float)

    seg_idx = 0

    for k, s in enumerate(target_lengths):
        while seg_idx < len(seg_lengths) - 1 and cumulative[seg_idx + 1] < s:
            seg_idx += 1

        s0 = cumulative[seg_idx]
        s1 = cumulative[seg_idx + 1]

        if s1 == s0:
            t = 0.0
        else:
            t = (s - s0) / (s1 - s0)

        resampled[k] = (1.0 - t) * points[seg_idx] + t * points[seg_idx + 1]

    resampled[0] = points[0]
    resampled[-1] = points[-1]

    return resampled


def clean_and_resample_points(
    raw_points: np.ndarray,
    mode: str = "local",
    tol: float = 0.0,
    max_skip: int | None = None,
    resample_count_mode: str = "pruned",
    mean_drift_by_point_index: np.ndarray | None = None,
    drift_margin: float = 0.0,
    drift_missing_policy: str = "accept",
    drift_verbose: bool = False,
):
    """
    Prune and resample an endpoint-containing MFEP.

    Optional drift filtering:
        Distance-based merge candidates are accepted only if the average drift
        vector supports the post-merge path.
    """
    raw_points = np.asarray(raw_points, dtype=float)

    if raw_points.ndim != 2 or raw_points.shape[1] != 3:
        raise ValueError(f"raw_points must have shape (N, 3), got {raw_points.shape}")

    if len(raw_points) < 2:
        raise ValueError("raw_points must contain at least two points.")

    dist_matrix = calc_distance_matrix(raw_points)

    if mode == "none":
        keep_indices = list(range(len(raw_points)))
    elif mode == "local":
        keep_indices = prune_local(
            raw_points,
            tol=tol,
            mean_drift_by_point_index=mean_drift_by_point_index,
            drift_margin=drift_margin,
            drift_missing_policy=drift_missing_policy,
            drift_verbose=drift_verbose,
        )
    elif mode == "greedy":
        keep_indices = prune_greedy_future(
            raw_points,
            dist_matrix=dist_matrix,
            tol=tol,
            max_skip=max_skip,
            mean_drift_by_point_index=mean_drift_by_point_index,
            drift_margin=drift_margin,
            drift_missing_policy=drift_missing_policy,
            drift_verbose=drift_verbose,
        )
    else:
        raise ValueError(f"Unknown pruning mode: {mode}")

    pruned_points = raw_points[keep_indices]

    if resample_count_mode == "pruned":
        n_resampled_points = len(pruned_points)
    elif resample_count_mode == "original":
        n_resampled_points = len(raw_points)
    else:
        raise ValueError("resample_count_mode must be either 'pruned' or 'original'.")

    resampled_points = resample_equal_arc_length(
        pruned_points,
        n_points=n_resampled_points,
    )

    return raw_points, pruned_points, resampled_points, keep_indices, dist_matrix

