import math
import pytest
from visualizer.server import calculate


def test_custom_paths_run_actual_solver_and_trace():
    reference = [[0, 0], [4, 0], [6, 0], [10, 0]]
    editable = [[0, 0], [10, 0]]
    result = calculate('simple', 'insertion', 1, reference, editable)
    assert result['min_edits'] == 1
    assert result['distance'] <= 1
    assert result['reference'] == reference
    assert result['editable'] == editable
    assert result['events'][-1]['value'] == result['min_edits']


def test_custom_path_validation():
    for invalid in ([], [[0]], [[math.inf, 1]], [[0, 0]] * 31):
        with pytest.raises(ValueError):
            calculate('simple', 'combined', 1, invalid, [[0, 0]])
