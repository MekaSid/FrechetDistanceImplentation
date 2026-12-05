"""Euclidean geometry used by the insertion algorithms."""

from __future__ import annotations

from dataclasses import dataclass
import random

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class Ball:
    center: NDArray[np.float64]
    radius: float


def euclidean_distance(a: NDArray[np.float64], b: NDArray[np.float64]) -> float:
    return float(np.linalg.norm(a - b))


def _tolerance(radius: float, point: NDArray[np.float64]) -> float:
    scale = max(1.0, abs(radius), float(np.max(np.abs(point))))
    return 1e-12 * scale


def contains(ball: Ball, point: NDArray[np.float64]) -> bool:
    return euclidean_distance(ball.center, point) <= ball.radius + _tolerance(ball.radius, point)


def _diameter_ball(a: NDArray[np.float64], b: NDArray[np.float64]) -> Ball:
    center = (a + b) / 2.0
    return Ball(center, euclidean_distance(center, a))


def _three_point_ball(
    a: NDArray[np.float64], b: NDArray[np.float64], c: NDArray[np.float64]
) -> Ball | None:
    """Circumcircle with all three vertices constrained to its boundary."""

    bx, by = b - a
    cx, cy = c - a
    determinant = 2 * (bx * cy - by * cx)
    if determinant == 0:
        return None
    b2, c2 = bx * bx + by * by, cx * cx + cy * cy
    center = a + np.array([(cy * b2 - by * c2) / determinant,
                           (bx * c2 - cx * b2) / determinant])
    return Ball(center, max(euclidean_distance(center, point) for point in (a, b, c)))


def _two_boundary_ball(points, a, b):
    diameter = _diameter_ball(a, b)
    dx, dy = b - a

    def side(point):
        x, y = point - a
        return dx * y - dy * x

    # Circle centers lie on the perpendicular bisector of a–b. Points
    # outside the diameter circle constrain the center from either side.
    left, right = None, None
    lower, upper = -float("inf"), float("inf")
    for point in points:
        if contains(diameter, point):
            continue
        circle = _three_point_ball(a, b, point)
        if circle is None:
            continue
        bound = side(circle.center)
        if side(point) > 0 and bound > lower:
            left, lower = circle, bound
        elif side(point) < 0 and bound < upper:
            right, upper = circle, bound
    candidates = [ball for ball in (left, right) if ball is not None]
    return min(candidates, key=lambda ball: ball.radius) if candidates else diameter


def minimum_enclosing_ball(
    points: NDArray[np.float64], *, seed: int = 0
) -> Ball:
    """Compute the exact 2D minimum enclosing ball up to floating-point precision.

    This is the randomized incremental algorithm. Its expected running time is
    linear for a fixed dimension; ``seed`` makes experiments reproducible.
    """

    pts = np.asarray(points, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 2 or pts.shape[0] == 0:
        raise ValueError("points must be a nonempty array of 2D points")
    order = list(range(len(pts)))
    random.Random(seed).shuffle(order)
    shuffled = pts[order]
    ball: Ball | None = None
    for i, p in enumerate(shuffled):
        if ball is not None and contains(ball, p):
            continue
        ball = Ball(p.copy(), 0.0)
        for j in range(i):
            q = shuffled[j]
            if contains(ball, q):
                continue
            ball = _two_boundary_ball(shuffled[:j], p, q) if ball.radius else _diameter_ball(p, q)
    assert ball is not None
    return ball


def fits_in_delta(ball: Ball, delta: float) -> bool:
    return ball.radius <= delta + 1e-12 * max(1.0, ball.radius, delta)

