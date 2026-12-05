"""Independent tiny oracle at positive thresholds.

An inserted vertex matches a contiguous reference block. Replacing it by the
block's minimum enclosing circle center preserves feasibility, so enumerating
the support centers for every block suffices for these tiny instances.
"""

from itertools import combinations, combinations_with_replacement, product
from math import inf

import numpy as np

from frechet_edit import deletions_only, insertions_only, insertions_and_deletions
from frechet_edit.geometry import minimum_enclosing_ball


def support_centers(pi):
    candidates = {tuple(p) for p in pi}
    candidates.update(tuple((a + b) / 2) for a, b in combinations(pi, 2))
    for a, b, c in combinations(pi, 3):
        system = 2 * np.array([b - a, c - a])
        if abs(np.linalg.det(system)) > 1e-10:
            candidates.add(tuple(np.linalg.solve(system, [b @ b - a @ a, c @ c - a @ a])))
    return np.asarray(sorted(candidates))


def test_enclosing_circle_matches_exhaustive_support_search():
    rng = np.random.default_rng(83)
    for seed in range(100):
        points = rng.normal(size=(rng.integers(5, 25), 2))
        centers = support_centers(points)
        exact = np.linalg.norm(centers[:, None] - points, axis=2).max(axis=1).min()
        ball = minimum_enclosing_ball(points, seed=seed)
        assert np.linalg.norm(points - ball.center, axis=1).max() <= ball.radius + 1e-10
        assert abs(ball.radius - exact) <= 1e-10


def geometric_oracle(pi, sigma, delta, allow_insert, allow_delete):

    def mask(point):
        return sum(1 << i for i, p in enumerate(pi) if np.linalg.norm(point - p) <= delta + 1e-10)

    originals = [mask(point) for point in sigma]
    insert_masks = {mask(point) for point in support_centers(pi)} - {0}

    def matches(sequence):
        # Reachability in the ordinary discrete Fréchet grid, one column at a time.
        previous = 0
        for j, allowed in enumerate(sequence):
            current = 0
            for i in range(len(pi)):
                bit = 1 << i
                if allowed & bit and ((i == j == 0) or previous & (bit | (bit >> 1))
                                      or current & (bit >> 1)):
                    current |= bit
            previous = current
        return bool(previous & (1 << (len(pi) - 1)))

    best = inf
    lengths = range(len(sigma) + 1) if allow_delete else (len(sigma),)
    for count in lengths:
        for retained in combinations(originals, count):
            for k in range(len(pi) + 1 if allow_insert else 1):
                cost = len(sigma) - count + k
                if cost >= best:
                    break
                for gaps in combinations_with_replacement(range(count + 1), k):
                    for inserted in product(insert_masks, repeat=k):
                        sequence = list(retained)
                        for gap, value in reversed(list(zip(gaps, inserted))):
                            sequence.insert(gap, value)
                        if matches(sequence):
                            best = cost
                            break
                    if best == cost:
                        break
    return best


def test_positive_threshold_against_geometric_oracle():
    rng = np.random.default_rng(604)
    for i in range(120):
        pi = rng.integers(-2, 3, size=(1 + i % 4, 2)).astype(float)
        sigma = rng.integers(-2, 3, size=(1 + i % 3, 2)).astype(float)
        delta = (0.5, 0.75, 1.1, 1.5, 2.0)[i % 5]
        for algorithm, insert, delete in (
            (deletions_only, False, True),
            (insertions_only, True, False),
            (insertions_and_deletions, True, True),
        ):
            actual = algorithm(pi, sigma, delta, return_witness=True)
            assert actual.min_edits == geometric_oracle(pi, sigma, delta, insert, delete)
            if actual.feasible:
                assert len(actual.operations) == actual.min_edits
                deleted = {op.original_index for op in actual.operations if op.kind == "delete"}
                inserted = [op for op in actual.operations if op.kind == "insert"]
                assert delete or not deleted
                assert insert or not inserted
                replay = [tuple(point) for index, point in enumerate(sigma) if index not in deleted]
                for op in inserted:
                    replay.insert(op.position, op.point)
                np.testing.assert_array_equal(actual.edited_sigma, replay)
