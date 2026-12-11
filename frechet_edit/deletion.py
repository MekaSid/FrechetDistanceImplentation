"""Deletion-only discrete Frechet edit distance (paper Section 5.1)."""

from __future__ import annotations

import math
import numpy as np

from .results import EditResult, build_result
from .validation import validate_problem


def deletions_only(
    pi, sigma, delta: float, *, return_witness: bool = False, return_table: bool = False
) -> EditResult:
    """Find the fewest deletions from sigma needed to match pi within delta.

    table[i, j] stores the best cost for the first i reference points and
    first j editable points. Infinity means that the prefixes cannot match.
    """
    reference, editable, threshold = validate_problem(pi, sigma, delta)
    m, n = len(reference), len(editable)
    table = np.full((m + 1, n + 1), math.inf, dtype=float)
    # These tables record decisions for reconstructing the edited path.
    choices = np.full(table.shape, None, dtype=object)
    keep_choices = np.full(table.shape, None, dtype=object)

    # Matching an empty reference requires deleting the editable prefix.
    table[0, :] = np.arange(n + 1)
    choices[0, 1:] = "delete"

    for j in range(1, n + 1):
        # Only a match ending on this editable point can reuse it vertically.
        keep = math.inf
        for i in range(1, m + 1):
            # Deleting the current editable point adds one to the prior cost.
            candidates = [(1.0 + table[i, j - 1], "delete")]

            # Keeping it is possible only when the current points are close.
            distance = np.linalg.norm(reference[i - 1] - editable[j - 1])
            if distance <= threshold:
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

            # Record the cheapest way to match these prefixes.
            value, action = min(candidates, key=lambda item: item[0])
            table[i, j] = value
            choices[i, j] = action
    return build_result(
        method="deletions-only",
        pi=reference,
        sigma=editable,
        delta=threshold,
        table=table,
        choices=choices,
        keep_choices=keep_choices,
        return_witness=return_witness,
        return_table=return_table,
    )

