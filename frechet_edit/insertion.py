"""Insertion-only discrete Frechet edit distance (paper Section 5.2)."""

from __future__ import annotations

import math
import numpy as np

from .preprocessing import SlidingMinimum, compute_mu
from .results import EditResult, build_result
from .validation import validate_problem


def insertions_only(
    pi, sigma, delta: float, *, return_witness: bool = False, return_table: bool = False
) -> EditResult:
    """Find the fewest points to insert into sigma to match pi within delta.

    The reference path stays fixed. Inserted points may be anywhere in 2D.
    """
    reference, editable, threshold = validate_problem(pi, sigma, delta)
    # mu[i] is the earliest reference point that one insertion can cover
    # together with all reference points through i (using one-based indices).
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
    table[0, 0] = 0.0

    for j in range(n + 1):
        # j=0 is needed: insertions can match a nonempty reference prefix
        # even before any original editable points have been considered.
        # Only a match ending on the current original point can reuse it.
        keep = math.inf
        window = None if scan else SlidingMinimum()
        for i in range(1, m + 1):
            # A single inserted point can cover reference[first:i]. Find
            # the cheapest table predecessor for any feasible suffix ending
            # at i; mu is one-based and table rows count prefix lengths.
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

            # Inserting one point adds one edit to that predecessor's cost.
            candidates = [(1.0 + minimum, "insert")]

            # When j=0 there is no original point to keep. Otherwise, a
            # compatible pair can also extend a previous match at no cost.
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

            # Store the cheapest choice and the insertion start if needed.
            value, action = min(candidates, key=lambda item: item[0])
            table[i, j] = value
            choices[i, j] = action
            if action == "insert":
                insert_from[i, j] = predecessor
    return build_result(
        method="insertions-only",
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


def insertions_only_reference(pi, sigma, delta: float) -> EditResult:
    """Slow O(m^2 n) range-minimum reference DP for testing."""

    reference, editable, threshold = validate_problem(pi, sigma, delta)
    m, n = len(reference), len(editable)
    mu = compute_mu(reference, threshold).mu
    table = np.full((m + 1, n + 1), math.inf, dtype=float)
    table[0, 0] = 0.0
    for j in range(n + 1):
        keep = math.inf
        for i in range(1, m + 1):
            insertion = 1 + min(table[mu[i] - 1 : i, j])
            if j and np.linalg.norm(reference[i - 1] - editable[j - 1]) <= threshold:
                keep = min(table[i, j - 1], table[i - 1, j - 1], keep)
            else:
                keep = math.inf
            table[i, j] = min(insertion, keep)
    value = float(table[m, n])
    return EditResult(math.inf if math.isinf(value) else int(value), not math.isinf(value), "insertions-only-reference")

