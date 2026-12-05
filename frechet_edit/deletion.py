"""Deletion-only discrete Frechet edit distance (paper Section 5.1)."""

from __future__ import annotations

import math
import numpy as np

from .results import EditResult, build_result
from .validation import validate_problem


def deletions_only(
    pi, sigma, delta: float, *, return_witness: bool = False, return_table: bool = False
) -> EditResult:
    reference, editable, threshold = validate_problem(pi, sigma, delta)
    m, n = len(reference), len(editable)
    table = np.full((m + 1, n + 1), math.inf, dtype=float)
    choices = np.full(table.shape, None, dtype=object)
    keep_choices = np.full(table.shape, None, dtype=object)
    table[0, 0] = 0.0
    table[0, :] = np.arange(n + 1)
    choices[0, 1:] = "delete"

    for j in range(1, n + 1):
        # Vertical reuse is legal only if the preceding alignment actually
        # ended on the original vertex sigma[j - 1].
        keep = math.inf
        for i in range(1, m + 1):
            candidates = []
            if j:
                candidates.append((1.0 + table[i, j - 1], "delete"))
            if j and np.linalg.norm(reference[i - 1] - editable[j - 1]) <= threshold:
                keep, action = min(
                    (table[i - 1, j - 1], "keep-diagonal"),
                    (table[i, j - 1], "keep-horizontal"),
                    (keep, "keep-vertical"),
                    key=lambda item: item[0],
                )
                keep_choices[i, j] = action
                candidates.append((keep, "keep"))
            else:
                keep = math.inf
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

