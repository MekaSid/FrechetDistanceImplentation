"""Compare six trajectory scores on paired synthetic retrieval tasks."""

import argparse
from functools import partial
import json
from pathlib import Path
import platform
from time import perf_counter_ns

import numpy as np

from .evaluation import METHODS, record
from .retrieval import auc


REGIMES = tuple((kind, strength) for kind in ("outlier", "missing", "mixed")
                for strength in ("mild", "strong"))
TOLERANCES = (.02, .045, .085, .15)
ROUTES = 4


def route_group(seed):
    """Four similar routes in a common coordinate system."""
    rng = np.random.default_rng(seed)
    x = np.linspace(0, 1, 28)
    shared = .13 * np.sin(2 * np.pi * x + rng.uniform(0, 2*np.pi))
    center = rng.uniform(.28, .72)
    width = rng.uniform(.08, .18)
    local = np.exp(-.5 * ((x - center) / width) ** 2)
    global_shape = np.sin(np.pi * x) * np.sin(4 * np.pi * x + rng.uniform(0, 2*np.pi))
    routes = []
    for _ in range(ROUTES):
        a, b = rng.uniform(-.18, .18, 2)
        routes.append(np.column_stack((x, shared + a * local + b * global_shape)))
    return routes


def candidate(route, seed, kind, strength):
    rng = np.random.default_rng(seed)
    count = len(route)
    noise = rng.normal(0, .009, route.shape)
    removal_order = rng.permutation(np.arange(1, count - 1))
    insertion_order = rng.permutation(np.arange(1, count))
    angles = rng.uniform(0, 2 * np.pi, count)
    remove = (3 if strength == "mild" else 9) if kind != "outlier" else 0
    add = (2 if strength == "mild" else 6) if kind != "missing" else 0
    magnitude = .12 if strength == "mild" else .32
    deleted = set(removal_order[:remove])
    inserted = set(insertion_order[:add])
    points, flags = [], []
    for i, point in enumerate(route + noise):
        if i in inserted:
            displacement = magnitude * np.array([np.cos(angles[i]), np.sin(angles[i])])
            points.append(point + displacement)
            flags.append(True)
        if i not in deleted:
            points.append(point)
            flags.append(False)
    return np.array(points), np.array(flags)


def metric_functions(library):
    ordinary = lambda a, b, _: library.discret_frechet(a, b, "euclidean").distance
    return {
        **{name: (lambda a, b, d, f=f: f(a, b, d).min_edits / max(len(a), len(b)))
           for name, f in METHODS.items()},
        "Discrete Fréchet": ordinary,
        "EDR": lambda a, b, d: library.edr(a, b, "euclidean", d).distance,
        "LCSS": lambda a, b, d: library.lcss(a, b, "euclidean", d).distance,
    }


def group_metrics(scores):
    """Group ROC-AUC and expected top-1 accuracy under uniform tie-breaking."""
    labels = np.eye(ROUTES, dtype=bool)
    minima = scores == np.min(scores, axis=1, keepdims=True)
    return auc(labels.ravel(), scores.ravel()), float(np.mean(minima.diagonal() / minima.sum(axis=1)))


def score_group(function, routes, candidates, delta):
    return np.array([[function(route, edited, delta) for edited, _ in candidates] for route in routes])


def details(scores, kind, strength, group, method, delta):
    return [{"corruption": kind, "strength": strength, "group": group, "method": method,
             "tolerance": delta, "query": i, "candidate": j, "distance": float(scores[i, j]),
             "positive": i == j}
            for i in range(ROUTES) for j in range(ROUTES)]


def disagreement(scores, routes, candidates, group, kind, strength):
    methods = ("Combined", "EDR", "LCSS")
    for i in range(ROUTES):
        outcomes = {}
        for method in methods:
            row = scores[method][i]
            winning = np.flatnonzero(row == row.min())
            outcomes[method] = {"winners": winning.tolist(), "correct": i in winning,
                                "scores": [float(x) if np.isfinite(x) else None for x in row]}
        if len({tuple(x["winners"]) for x in outcomes.values()}) == 1:
            continue
        statuses = [outcomes[m]["correct"] for m in methods]
        if all(statuses) or not any(statuses):
            continue
        # A distinct row for each direction of disagreement.
        key = "/".join(m for m, correct in zip(methods, statuses) if correct)
        yield key, dict(group=group, corruption=kind, strength=strength, query=i,
                        route=routes[i].tolist(),
                        candidates=[p.tolist() for p, _ in candidates],
                        outliers=[flags.tolist() for _, flags in candidates], outcomes=outcomes)


def summarize(output, results, held_groups):
    # Common draw indices preserve cross-method and cross-regime pairing.
    draws = np.random.default_rng(914).integers(0, held_groups, (3000, held_groups))
    rows, paired = [], []
    for (kind, strength), methods in results.items():
        for name, entries in methods.items():
            data = np.asarray(entries)
            boot = data[draws].mean(axis=1)
            row = {"corruption": kind, "strength": strength, "method": name, "groups": held_groups}
            for index, metric in enumerate(("auc", "top1")):
                row[metric] = float(data[:, index].mean())
                row[metric + "_lo"], row[metric + "_hi"] = np.quantile(boot[:, index], [.025, .975])
            rows.append(row)
        for other in ("EDR", "LCSS"):
            diff = np.asarray(methods["Combined"]) - np.asarray(methods[other])
            for index, metric in enumerate(("auc", "top1")):
                lo, hi = np.quantile(diff[draws, index].mean(axis=1), [.025, .975])
                paired.append({"corruption": kind, "strength": strength, "comparison": f"Combined - {other}",
                               "metric": metric, "mean_difference": diff[:, index].mean(), "lo": lo, "hi": hi})
    record(output / "metrics.csv", rows)
    record(output / "paired-differences.csv", paired)


def run(output, library):
    functions = metric_functions(library)
    held_groups = 40
    results, examples = {}, {}
    for kind, strength in REGIMES:
        print(f"{kind} / {strength}: calibration", flush=True)
        calibration = {method: {} for method in functions}
        for group in range(16):
            routes = route_group(20_000 + group)
            edited = [candidate(route, 30_000 + group * ROUTES + i, kind, strength)
                      for i, route in enumerate(routes)]
            for method, function in functions.items():
                for delta in ((None,) if method == "Discrete Fréchet" else TOLERANCES):
                    score = score_group(function, routes, edited, delta)
                    entry = group_metrics(score)
                    calibration[method].setdefault(delta, []).append(entry)
        selected = {name: max(grid, key=lambda d: tuple(np.mean(grid[d], axis=0)))
                    for name, grid in calibration.items()}
        record(output / "calibration.csv", [
            {"corruption": kind, "strength": strength, "method": method, "tolerance": delta,
             "group": i, "auc": a, "top1": t, "selected": selected[method] == delta}
            for method, grid in calibration.items() for delta, cases in grid.items()
            for i, (a, t) in enumerate(cases)
        ])
        print(f"{kind} / {strength}: {held_groups} held-out groups", flush=True)
        current = results[kind, strength] = {name: [] for name in functions}
        for group in range(held_groups):
            routes = route_group(40_000 + group)
            edited = [candidate(route, 50_000 + group * ROUTES + i, kind, strength)
                      for i, route in enumerate(routes)]
            rng = np.random.default_rng(60_000 + group)
            scores = {}
            timings = []
            for method in rng.permutation(list(functions)):
                function, delta = functions[method], selected[method]
                score = scores[method] = score_group(function, routes, edited, delta)
                current[method].append(group_metrics(score))
                record(output / "held-out-scores.csv", details(score, kind, strength, group, method, delta))
                pairs = [(routes[i], edited[j][0]) for i, j in ((0, 0), (0, 1), (2, 2), (2, 3))]
                # Reuse prebuilt arrays. Batch four distinct calls to reduce clock noise.
                for repeat in range(3):
                    start = perf_counter_ns()
                    for a, b in pairs:
                        function(a, b, delta)
                    timings.append({"corruption": kind, "strength": strength, "group": group,
                                    "method": method, "repeat": repeat, "pairs": len(pairs),
                                    "mean_ms": (perf_counter_ns() - start) / (1e6 * len(pairs))})
            record(output / "timing.csv", timings)
            for key, example in disagreement(scores, routes, edited, group, kind, strength):
                example["tolerances"] = {name: selected[name] for name in ("Combined", "EDR", "LCSS")}
                examples.setdefault(key, example)
    summarize(output, results, held_groups)
    (output / "disagreements.json").write_text(json.dumps(examples, indent=2) + "\n", encoding="utf-8")
    (output / "environment.json").write_text(json.dumps(
        {"python": platform.python_version(), "platform": platform.platform(),
         "numpy": np.__version__, "traj_dist_rs": library.__version__}, indent=2) + "\n", encoding="utf-8")


def main():
    import traj_dist_rs

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("experiments/related-work"))
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        parser.error("Choose an empty output directory.")
    run(output, traj_dist_rs)


if __name__ == "__main__":
    main()
