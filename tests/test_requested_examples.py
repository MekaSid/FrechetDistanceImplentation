"""Concrete path-repair examples and regression from the project brief."""
from itertools import combinations
import math

import pytest
from frechet_edit import deletions_only, insertions_only, insertions_and_deletions, ordinary_discrete_frechet

REFERENCE = [(0, 0), (4, 0), (6, 0), (10, 0)]
METHODS = (deletions_only, insertions_only, insertions_and_deletions)

@pytest.mark.parametrize('editable,expected', [
    (REFERENCE, (0, 0, 0)),
    ([(0, 0), (4, 0), (5, 4), (6, 0), (10, 0)], (1, math.inf, 1)),
    ([(0, 0), (10, 0)], (math.inf, 1, 1)),
    ([(0, 0), (5, 4), (10, 0)], (math.inf, math.inf, 2)),
])
def test_requested_repairs(editable, expected):
    for method, count in zip(METHODS, expected):
        result = method(REFERENCE, editable, 1, return_witness=True)
        assert result.min_edits == count
        if result.feasible:
            assert len(result.operations) == count
            assert ordinary_discrete_frechet(REFERENCE, result.edited_sigma) <= 1 + 1e-9
    # Independently enumerate retained subsequences for the deletion optimum.
    candidates = (len(editable) - k for k in range(1, len(editable) + 1)
                  for subset in combinations(editable, k)
                  if ordinary_discrete_frechet(REFERENCE, subset) <= 1)
    assert min(candidates, default=math.inf) == expected[0]


def test_insertion_regression_with_return_to_start():
    reference = [(0, 0), (5, 0), (10, 0), (0, 0)]
    result = insertions_only(reference, [(0, 0)], 1, return_witness=True)
    assert result.min_edits == 3
    assert len(result.operations) == 3
    assert ordinary_discrete_frechet(reference, result.edited_sigma) <= 1 + 1e-9
