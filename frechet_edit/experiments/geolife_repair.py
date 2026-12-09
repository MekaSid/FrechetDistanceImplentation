"""Compare exact and EDR-guided repairs on recorded GeoLife trajectories."""

from __future__ import annotations

import argparse
import csv
import io
from collections import defaultdict
from pathlib import Path
from statistics import median
from time import perf_counter_ns
from zipfile import ZipFile

import numpy as np

from ..frechet import ordinary_discrete_frechet
from .edr_repair import propose_edr_repair, write_csv
from .focused import METHODS

SEED = 20261208


def read_route(archive: ZipFile, name: str, vertices: int = 80):
    with archive.open(name) as binary, io.TextIOWrapper(binary) as stream:
        for _ in range(6):
            next(stream)
        fixes = np.array([(float(row[0]), float(row[1]), float(row[4]))
                          for row in csv.reader(stream)])
    if len(fixes) < vertices:
        return None
    lat, lon, times = fixes.T
    midpoint = (lat.min() + lat.max()) / 2
    # Equirectangular projection around the recording, in meters.
    degrees = np.deg2rad(np.column_stack(((lon - lon[0]) * np.cos(np.deg2rad(midpoint)),
                                         lat - lat[0])))
    route = 6_371_000 * degrees
    steps = np.linalg.norm(np.diff(route, axis=0), axis=1)
    gaps = np.diff(times) * 86_400
    length = steps.sum()
    if not (800 <= length <= 6000 and steps.max() <= 150 and gaps.max() <= 120
            and gaps.min() > 0):
        return None
    distance = np.r_[0.0, steps.cumsum()]
    # Select recorded vertices spread along the route without interpolating.
    indices = np.searchsorted(distance, np.linspace(0, distance[-1], vertices))
    if len(np.unique(indices)) != vertices:
        if vertices < 400:
            return None
        # Dense scaling still uses recorded fixes when distance targets
        # land on the same fix. Use uniform recording indices in that case.
        indices = np.rint(np.linspace(0, len(route) - 1, vertices)).astype(int)
    return route[indices]


def sample_routes(archive: ZipFile, count: int | None, all_eligible: bool = False,
                  vertices: int = 80):
    groups = defaultdict(list)
    for name in sorted(archive.namelist()):
        parts = name.split("/")
        if len(parts) == 5 and parts[-2] == "Trajectory" and name.endswith(".plt"):
            groups[parts[-3]].append(name)
    rng = np.random.default_rng(SEED)
    routes = []
    for participant in rng.permutation(sorted(groups)):
        for name in rng.permutation(groups[participant]):
            route = read_route(archive, name, vertices)
            if route is not None:
                routes.append(route)
                if not all_eligible:
                    break
        if len(routes) == count:
            return routes
    if count is not None or not routes:
        raise ValueError(f"only {len(routes)} participants had an eligible trajectory")
    return routes


def corrupt(route, seed):
    rng = np.random.default_rng(seed)
    # Include a contiguous recording gap as well as scattered missing fixes.
    start = rng.integers(1, len(route) - 5)
    block = np.arange(start, start + 5)
    others = np.setdiff1d(np.arange(1, len(route) - 1), block)
    missing = np.r_[block, rng.choice(others, 5, replace=False)]
    retained = np.ones(len(route), dtype=bool)
    retained[missing] = False
    lower, upper = route.min(axis=0), route.max(axis=0)
    center = (lower + upper) / 2
    radius = np.linalg.norm(upper - lower) / 2 + 150
    gaps = rng.choice(np.arange(1, len(route) - 1), 5, replace=False)
    angles = rng.uniform(0, 2 * np.pi, len(gaps))
    outliers = dict(zip(gaps, center + radius * np.column_stack((np.cos(angles), np.sin(angles)))))
    for label in ("outliers", "missing", "mixed"):
        points = []
        for index, point in enumerate(route):
            if label != "missing" and index in outliers:
                points.append(outliers[index])
            if label == "outliers" or retained[index]:
                points.append(point)
        yield label, np.asarray(points)


def benchmark(routes):
    for route_id, reference in enumerate(routes):
        for corruption, observed in corrupt(reference, SEED + route_id):
            for delta in (15.0, 35.0):
                optimum_by_mode = {}
                for mode, exact in METHODS.items():
                    start = perf_counter_ns()
                    result = exact(reference, observed, delta, return_witness=True)
                    exact_ms = (perf_counter_ns() - start) / 1e6
                    optimum = int(result.min_edits) if result.feasible else None
                    optimum_by_mode[mode] = result.min_edits

                    start = perf_counter_ns()
                    proposal = propose_edr_repair(reference, observed, delta, mode)
                    proposed_at = perf_counter_ns()
                    distance = ordinary_discrete_frechet(reference, proposal.curve) if len(proposal.curve) else None
                    finished = perf_counter_ns()
                    passed = distance is not None and distance <= delta
                    edits = len(proposal.operations)
                    if passed and (optimum is None or edits < optimum):
                        raise RuntimeError(f"proposal contradicts exact result on {route_id}, {corruption}, {delta}, {mode}")
                    yield {
                        "route_id": route_id, "corruption": corruption, "delta_m": delta,
                        "mode": mode, "observed_vertices": len(observed),
                        "exact_edits": optimum, "edr_proposal_edits": edits,
                        "edr_distance_m": distance, "edr_passed": passed,
                        "edr_extra_edits": edits - optimum if passed else None,
                        "exact_verified_ms": round(exact_ms, 4),
                        "edr_proposal_ms": round((proposed_at - start) / 1e6, 4),
                        "edr_verified_ms": round((finished - start) / 1e6, 4),
                    }
                if optimum_by_mode["Combined"] > min(optimum_by_mode["Deletion only"],
                                                     optimum_by_mode["Insertion only"]):
                    raise RuntimeError("combined optimum exceeds a restricted optimum")


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["corruption"], row["mode"]].append(row)
    for (corruption, mode), group in sorted(groups.items()):
        extra = [row["edr_extra_edits"] for row in group if row["edr_passed"]]
        yield {
            "corruption": corruption, "mode": mode, "cases": len(group),
            "exact_feasible": sum(row["exact_edits"] is not None for row in group),
            "edr_passed": len(extra), "edr_optimal": extra.count(0),
            "median_extra_edits": median(extra) if extra else None,
            "median_exact_verified_ms": round(median(row["exact_verified_ms"] for row in group), 3),
            "median_edr_verified_ms": round(median(row["edr_verified_ms"] for row in group), 3),
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--routes", type=int, help="limit the number of participants")
    parser.add_argument("--output", type=Path, default=Path("experiments/geolife-repair"))
    parser.add_argument("--all-eligible", action="store_true",
                        help="include every eligible track from each participant")
    args = parser.parse_args()
    if args.all_eligible and args.routes is not None:
        parser.error("--all-eligible and --routes cannot be used together")
    if args.routes is not None and args.routes < 1:
        parser.error("--routes must be positive")
    with ZipFile(args.archive) as archive:
        routes = sample_routes(archive, args.routes, args.all_eligible)
    print(f"Selected {len(routes)} recorded trajectories.", flush=True)
    results = []
    for row in benchmark(routes):
        results.append(row)
        if len(results) % (250 * 18) == 0:
            print(f"Finished {len(results) // 18}/{len(routes)} trajectories.", flush=True)
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "cases.csv", results)
    write_csv(args.output / "summary.csv", list(summarize(results)))


if __name__ == "__main__":
    main()
