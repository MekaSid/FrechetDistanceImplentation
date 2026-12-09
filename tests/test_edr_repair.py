import numpy as np
import pytest

from frechet_edit import insertions_only, ordinary_discrete_frechet
from frechet_edit.experiments.edr_repair import propose_edr_repair


@pytest.mark.parametrize(
    "mode, observed, expected_kinds",
    [
        ("Deletion only", [(0, 0), (1, 0), (2, 5), (3, 0)], ["delete"]),
        ("Insertion only", [(0, 0), (3, 0)], ["insert"]),
        ("Combined", [(0, 0), (1, 5), (3, 0)], ["delete", "insert"]),
    ],
)
def test_proposal_obeys_mode_and_reconstructs_curve(mode, observed, expected_kinds):
    reference = [(0, 0), (1, 0), (3, 0)]
    proposal = propose_edr_repair(reference, observed, 0, mode)
    assert [operation.kind for operation in proposal.operations] == expected_kinds

    repaired = list(observed)
    for operation in reversed(proposal.operations):
        if operation.kind == "delete":
            del repaired[operation.original_index]
    for operation in proposal.operations:
        if operation.kind == "insert":
            repaired.insert(operation.position, operation.point)
    np.testing.assert_array_equal(proposal.curve, repaired)
    assert ordinary_discrete_frechet(reference, proposal.curve) == 0


def test_reference_copy_can_use_more_edits_than_geometric_insertion():
    reference = [(0, 0), (2, 0), (4, 0), (6, 0)]
    observed = [(0, 0), (6, 0)]
    proposal = propose_edr_repair(reference, observed, 1, "Insertion only")
    assert len(proposal.operations) == 2
    assert ordinary_discrete_frechet(reference, proposal.curve) <= 1
    assert insertions_only(reference, observed, 1).min_edits == 1


def test_deletion_can_propose_empty_curve_without_implying_an_exact_result():
    proposal = propose_edr_repair([(0, 0)], [(3, 0)], 1, "Deletion only")
    assert proposal.curve.shape == (0, 2)
    assert len(proposal.operations) == 1
