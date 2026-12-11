"""Combined insertion/deletion discrete Frechet edit distance (Section 5.3)."""

from __future__ import annotations

import math
import numpy as np

from .preprocessing import SlidingMinimum, compute_mu
from .results import EditResult, build_result
from .validation import validate_problem


def insertions_and_deletions(
    pi, sigma, delta: float, *, return_witness: bool = False, return_table: bool = False
) -> EditResult:
    """Find the fewest insertions and deletions needed to match within delta.

    Only sigma is edited; inserted points may be anywhere in 2D.
    """
    reference, editable, threshold = validate_problem(pi, sigma, delta)
    # mu[i] is the earliest one-based reference index that one inserted point
    # can cover together with all reference points through i.
    mu = compute_mu(reference, threshold).mu
    return _solve(
        reference, editable, threshold, mu,
        return_witness=return_witness, return_table=return_table,
    )


def _solve(reference, editable, threshold, mu, *,
           return_witness=False, return_table=False, scan=False):
    """Fill the prefix table; scan=True is the slower benchmark variant."""
    m, n = len(reference), len(editable)
    # table[i, j] is the best cost for i reference and j editable points.
    # The other tables record decisions for reconstructing the edited path.
    table = np.full((m + 1, n + 1), math.inf, dtype=float)
    choices = np.full(table.shape, None, dtype=object)
    keep_choices = np.full(table.shape, None, dtype=object)
    insert_from = np.full(table.shape, -1, dtype=np.int64)
    # With an empty reference, every editable point must be deleted.
    table[0, :] = np.arange(n + 1)
    choices[0, 1:] = "delete"

    for j in range(n + 1):
        # Column zero allows insertions before any original editable point.
        # Only a match ending on the current original point can reuse it.
        keep = math.inf
        window = None if scan else SlidingMinimum()
        for i in range(1, m + 1):
            # Find the cheapest prefix before a reference suffix that one
            # inserted point can cover. mu uses one-based reference indices.
            first = mu[i] - 1
            if window is None:
                # Reverse iteration breaks ties the same way as the queue.
                predecessor = min(
                    range(i - 1, first - 1, -1), key=lambda row: table[row, j]
                )
                minimum = table[predecessor, j]
            else:
                window.add(i - 1, float(table[i - 1, j]))
                window.discard_before(first)
                predecessor, minimum = window.minimum
            # Insertion is always an option; deletion needs an original point.
            candidates = [(1.0 + minimum, "insert")]
            if j > 0:
                candidates.append((1.0 + table[i, j - 1], "delete"))

            # Keeping an original point requires it to be within the leash.
            if j > 0 and np.linalg.norm(reference[i - 1] - editable[j - 1]) <= threshold:
                keep, keep_action = min(
                    (table[i - 1, j - 1], "keep-diagonal"),
                    (table[i, j - 1], "keep-horizontal"),
                    (keep, "keep-vertical"),
                    key=lambda item: item[0],
                )
                keep_choices[i, j] = keep_action
                candidates.append((keep, "keep"))
            else:
                keep = math.inf
            # Save the least costly option and its insertion start if needed.
            value, action = min(candidates, key=lambda item: item[0])
            table[i, j] = value
            choices[i, j] = action
            if action == "insert":
                insert_from[i, j] = predecessor
    return build_result(
        method="insertions-and-deletions",
        pi=reference,
        sigma=editable,
        delta=threshold,
        table=table,
        choices=choices,
        keep_choices=keep_choices,
        insert_from=insert_from,
        mu=mu,
        return_witness=return_witness,
        return_table=return_table,
    )


def insertions_and_deletions_reference(pi, sigma, delta: float) -> EditResult:
    """Slow O(m^2 n) range-minimum reference DP for testing."""

    reference, editable, threshold = validate_problem(pi, sigma, delta)
    m, n = len(reference), len(editable)
    mu = compute_mu(reference, threshold).mu
    table = np.full((m + 1, n + 1), math.inf, dtype=float)
    table[0, :] = np.arange(n + 1, dtype=float)
    for j in range(n + 1):
        keep = math.inf
        for i in range(1, m + 1):
            insertion = 1 + min(table[mu[i] - 1 : i, j])
            if j and np.linalg.norm(reference[i - 1] - editable[j - 1]) <= threshold:
                keep = min(table[i, j - 1], table[i - 1, j - 1], keep)
            else:
                keep = math.inf
            table[i, j] = min(insertion, keep, 1 + table[i, j - 1] if j else math.inf)
    value = int(table[m, n])
    return EditResult(value, True, "insertions-and-deletions-reference")

