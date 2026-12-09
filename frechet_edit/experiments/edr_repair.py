"""EDR-guided repair proposals and a comparison with saved exact repairs."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
from statistics import median
from time import perf_counter_ns
from typing import Literal

import numpy as np

from ..frechet import ordinary_discrete_frechet
from ..results import EditOperation
from ..validation import Curve, validate_problem
from .evaluation import corrupt

Mode = Literal["Deletion only", "Insertion only", "Combined"]


@dataclass(frozen=True)
class RepairProposal:
    curve: Curve
    operations: tuple[EditOperation, ...]


def propose_edr_repair(pi, sigma, delta: float, mode: Mode) -> RepairProposal:
    """Backtrack an EDR-style alignment and apply only the permitted edits.

    Alignment gaps cost one, even when the corresponding edit is prohibited.
    Such gaps retain unmatched observations or skip unmatched reference points.
    Substitutions are available in combined mode and cost two to reflect their
    realization as a deletion and insertion. Diagonal steps win ties.
    """
    reference, observed, threshold = validate_problem(pi, sigma, delta)
    if mode not in ("Deletion only", "Insertion only", "Combined"):
        raise ValueError(f"unknown edit mode: {mode}")
    allow_delete = mode != "Insertion only"
    allow_insert = mode != "Deletion only"
    allow_replace = allow_delete and allow_insert
    i, j = len(reference), len(observed)
    close = np.linalg.norm(reference[:, None] - observed[None, :], axis=2) <= threshold
    costs = np.empty((i + 1, j + 1), dtype=np.int64)
    costs[:, 0] = np.arange(i + 1)
    costs[0, :] = np.arange(j + 1)
    steps = np.zeros(costs.shape, dtype=np.uint8)
    diagonal, reference_gap, observed_gap = 0, 1, 2
    steps[1:, 0] = reference_gap
    steps[0, 1:] = observed_gap
    for row in range(1, i + 1):
        for col in range(1, j + 1):
            previous = min(
                (costs[row - 1, col] + 1, reference_gap),
                (costs[row, col - 1] + 1, observed_gap),
            )
            if close[row - 1, col - 1] or allow_replace:
                penalty = 0 if close[row - 1, col - 1] else 2
                previous = min(previous, (costs[row - 1, col - 1] + penalty, diagonal))
            costs[row, col], steps[row, col] = previous

    # Keep the provenance so insert positions reflect the final edited curve.
    reversed_points = []
    deleted = []
    while i or j:
        step = steps[i, j]
        if step == diagonal:
            if close[i - 1, j - 1]:
                reversed_points.append((observed[j - 1], None))
            else:
                deleted.append(j - 1)
                reversed_points.append((reference[i - 1], i - 1))
            i -= 1
            j -= 1
        elif step == reference_gap:
            if allow_insert:
                reversed_points.append((reference[i - 1], i - 1))
            i -= 1
        else:
            if allow_delete:
                deleted.append(j - 1)
            else:
                reversed_points.append((observed[j - 1], None))
            j -= 1

    operations = [EditOperation("delete", original_index=index) for index in reversed(deleted)]
    points = []
    for position, (point, source) in enumerate(reversed(reversed_points)):
        points.append(point)
        if source is not None:
            operations.append(EditOperation("insert", position=position, point=tuple(map(float, point)),
                                            reference_range=(source, source + 1)))
    return RepairProposal(np.asarray(points, dtype=float).reshape(-1, 2), tuple(operations))


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(saved_results: Path, output: Path) -> None:
    """Compare all curve-pair-and-threshold observations in the saved study."""
    rows = []
    curves = {}
    with saved_results.open(newline="") as saved:
        for exact in csv.DictReader(saved):
            shape, corruption = exact["shape"], exact["corruption"]
            delta, seed = float(exact["delta"]), int(exact["seed"])
            case = shape, corruption, seed
            if case not in curves:
                curves[case] = corrupt(*case)[:2]
            pi, sigma = curves[case]
            start = perf_counter_ns()
            proposal = propose_edr_repair(pi, sigma, delta, exact["method"])
            proposed_at = perf_counter_ns()
            distance = ordinary_discrete_frechet(pi, proposal.curve) if len(proposal.curve) else None
            checked_at = perf_counter_ns()
            passed = distance is not None and distance <= delta
            exact_feasible = exact["feasible"] == "True"
            edits = len(proposal.operations)
            optimum = int(float(exact["edits"])) if exact_feasible else None
            if passed and (optimum is None or edits < optimum):
                raise RuntimeError(f"Repair contradicts the saved optimum for {case}, {delta}, {exact['method']}")
            rows.append({
                "shape": shape, "corruption": corruption, "delta": delta, "seed": seed,
                "method": exact["method"], "exact_feasible": exact_feasible, "exact_edits": optimum,
                "proposal_passed": passed, "proposal_edits": edits, "proposal_distance": distance,
                "excess_edits": edits - optimum if passed else None,
                "proposal_ms": (proposed_at - start) / 1e6,
                "validation_ms": (checked_at - proposed_at) / 1e6,
            })
    if not rows:
        raise ValueError("the saved results contain no observations")
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "cases.csv", rows)
    groups = {}
    for row in rows:
        groups.setdefault((row["corruption"], row["method"]), []).append(row)
    summary = []
    for (corruption, mode), group in sorted(groups.items()):
        passed = [row for row in group if row["proposal_passed"]]
        summary.append({
            "corruption": corruption, "method": mode, "cases": len(group),
            "exact_feasible": sum(row["exact_feasible"] for row in group),
            "proposals_passed": len(passed),
            "proposals_optimal": sum(row["excess_edits"] == 0 for row in passed),
            "median_excess_edits_among_passes": median(row["excess_edits"] for row in passed) if passed else None,
            "median_proposal_ms": round(median(row["proposal_ms"] for row in group), 3),
            "median_proposal_and_validation_ms": round(median(
                row["proposal_ms"] + row["validation_ms"] for row in group), 3),
        })
    write_csv(output / "summary.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saved-results", type=Path, default=Path("experiments/evaluation/situations.csv"))
    parser.add_argument("--output", type=Path, default=Path("experiments/edr-repair"))
    arguments = parser.parse_args()
    run(arguments.saved_results, arguments.output)
