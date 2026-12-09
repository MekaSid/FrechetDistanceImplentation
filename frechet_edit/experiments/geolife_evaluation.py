"""Recorded-route scalability, queue ablation, threshold sensitivity, and retrieval."""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import median
from time import perf_counter_ns
from zipfile import ZipFile

import numpy as np

from ..preprocessing import compute_mu
from .edr_repair import write_csv
from .evaluation import KERNELS, METHODS
from .geolife_repair import SEED, corrupt, sample_routes
from .related_work import metric_functions


def timed(call):
    start = perf_counter_ns()
    result = call()
    return result, (perf_counter_ns() - start) / 1e6


def scaling(routes, sizes=(25, 50, 100, 200), repeats=1, deltas=(35, 150)):
    for route_id, route in enumerate(routes):
        for size in sizes:
            reference = route[np.rint(np.linspace(0, len(route) - 1, size)).astype(int)]
            observed = dict(corrupt(reference, SEED + route_id))["mixed"]
            for delta in deltas:
                prepared, prep_ms = timed(lambda: compute_mu(reference, delta))
                window = np.mean([i + 1 - prepared.mu[i] for i in range(1, size + 1)])
                for method, solver in METHODS.items():
                    kernel = KERNELS.get(method)
                    if kernel is None:
                        measurements = [timed(lambda: solver(reference, observed, delta)) for _ in range(repeats)]
                        result = measurements[-1][0]
                        dp_ms = median(ms for _, ms in measurements)
                        scan_ms = None
                    else:
                        order = (False, True) if route_id % 2 == 0 else (True, False)
                        times = {False: [], True: []}
                        for repeat in range(repeats):
                            measurements = {}
                            for scan in order if repeat % 2 == 0 else reversed(order):
                                measurements[scan], elapsed = timed(
                                    lambda: kernel(reference, observed, delta, prepared.mu, scan=scan))
                                times[scan].append(elapsed)
                            result = measurements[False]
                            if result.min_edits != measurements[True].min_edits:
                                raise RuntimeError("queue and scan disagree")
                        dp_ms, scan_ms = median(times[False]), median(times[True])
                    yield {
                        "route": route_id, "size": size, "delta_m": delta, "mode": method,
                        "observed_vertices": len(observed), "mean_window": round(window, 3),
                        "dp_ms": dp_ms, "preprocess_ms": prep_ms if kernel else 0.0,
                        "total_ms": dp_ms + (prep_ms if kernel else 0.0),
                        "scan_dp_ms": scan_ms, "edits": result.min_edits,
                    }


def thresholds(routes):
    for route_id, route in enumerate(routes):
        observed = dict(corrupt(route, SEED + route_id))["mixed"]
        for mode, solver in METHODS.items():
            previous = float("inf")
            for delta in (5, 10, 15, 25, 35, 50, 100):
                result = solver(route, observed, delta)
                if result.min_edits > previous:
                    raise RuntimeError("edit optimum increased as the leash length grew")
                previous = result.min_edits
                yield {"route": route_id, "delta_m": delta, "mode": mode,
                       "edits": result.min_edits if result.feasible else None}


def retrieval(routes):
    import traj_dist_rs

    methods = metric_functions(traj_dist_rs)
    endpoints = np.array([route[-1] for route in routes])
    for route_id, route in enumerate(routes):
        # Match candidates with similar relative endpoints so that endpoint
        # separation alone gives less information about the full route shape.
        differences = np.linalg.norm(endpoints - endpoints[route_id], axis=1)
        distractors = [i for i in np.argsort(differences, kind="stable") if i != route_id][:5]
        candidates = [route_id, *distractors]
        for corruption, observed in corrupt(route, SEED + route_id):
            for name, function in methods.items():
                scores, elapsed = timed(lambda: np.asarray([
                    function(routes[candidate], observed, 35.0) for candidate in candidates
                ]))
                if np.isnan(scores).any():
                    raise RuntimeError(f"invalid retrieval score from {name}")
                first = scores == scores.min()
                auc = np.mean((scores[0] < scores[1:]) + 0.5 * (scores[0] == scores[1:]))
                yield {"route": route_id, "corruption": corruption, "method": name,
                       "auc": float(auc), "top1": float(first[0] / first.sum()),
                       "ms_per_candidate": elapsed / len(candidates)}


def grouped(rows, *columns):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[key] for key in columns)].append(row)
    return sorted(groups.items())


def scaling_summary(rows):
    for (size, delta, mode), group in grouped(rows, "size", "delta_m", "mode"):
        ratios = [row["scan_dp_ms"] / row["dp_ms"] for row in group if row["scan_dp_ms"] is not None]
        yield {"size": size, "delta_m": delta, "mode": mode, "routes": len(group),
               "median_total_ms": round(median(row["total_ms"] for row in group), 3),
               "median_window": median(row["mean_window"] for row in group),
               "median_queue_speedup": round(median(ratios), 3) if ratios else None}


def threshold_summary(rows):
    for (delta, mode), group in grouped(rows, "delta_m", "mode"):
        edits = [row["edits"] for row in group if row["edits"] is not None]
        yield {"delta_m": delta, "mode": mode, "routes": len(group),
               "feasible": len(edits), "median_edits_if_feasible": median(edits) if edits else None}


def retrieval_summary(rows):
    rng = np.random.default_rng(SEED)
    for (corruption, method), group in grouped(rows, "corruption", "method"):
        scores = np.array([[row["auc"], row["top1"]] for row in group])
        indices = rng.integers(0, len(group), (2000, len(group)))
        low, high = np.quantile(scores[indices].mean(axis=1), [0.025, 0.975], axis=0)
        auc, top1 = scores.mean(axis=0)
        yield {"corruption": corruption, "method": method, "queries": len(group),
               "auc": round(auc, 4), "auc_low": round(low[0], 4), "auc_high": round(high[0], 4),
               "top1": round(top1, 4), "top1_low": round(low[1], 4), "top1_high": round(high[1], 4),
               "median_ms_per_candidate": round(median(row["ms_per_candidate"] for row in group), 4)}


def plots(output, scale, sweep):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.8), layout="constrained")
    for mode in METHODS:
        points = [row for row in scale if row["mode"] == mode and row["delta_m"] == 35]
        left.plot([row["size"] for row in points], [row["median_total_ms"] for row in points],
                  marker="o", label=mode)
        points = [row for row in sweep if row["mode"] == mode]
        right.plot([row["delta_m"] for row in points], [row["feasible"] / row["routes"] for row in points],
                   marker="o", label=mode)
    left.set(xlabel="Reference vertices", ylabel="Median runtime (ms)", xscale="log", yscale="log",
             title="Scaling on recorded routes")
    left.set_xticks([25, 50, 100, 200], labels=["25", "50", "100", "200"])
    right.set(xlabel="Leash length (m)", ylabel="Fraction of feasible repairs",
              title="Mixed corruption")
    left.legend(frameon=False)
    for axis in (left, right):
        axis.grid(alpha=0.25)
    fig.savefig(output / "scaling-and-threshold.pdf")
    fig.savefig(output / "scaling-and-threshold.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("experiments/geolife-evaluation"))
    parser.add_argument("--scaling-confirmation", action="store_true",
                        help="run repeated scaling timings through 400 vertices")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.scaling_confirmation:
        with ZipFile(args.archive) as archive:
            routes = sample_routes(archive, 8, vertices=400)
        rows = list(scaling(routes, sizes=(50, 100, 200, 400), repeats=3, deltas=(35,)))
        write_csv(args.output / "scaling-confirmation-cases.csv", rows)
        write_csv(args.output / "scaling-confirmation-summary.csv", list(scaling_summary(rows)))
        print(f"Finished repeated scaling at up to 400 vertices ({len(rows)} observations).", flush=True)
        return
    with ZipFile(args.archive) as archive:
        dense_routes = sample_routes(archive, 8, vertices=200)
        routes = sample_routes(archive, None)
    print(f"Loaded {len(dense_routes)} dense tracks and {len(routes)} participant-level tracks.", flush=True)
    for name, experiment, summarize, inputs in (
        ("scaling", scaling, scaling_summary, dense_routes),
        ("threshold", thresholds, threshold_summary, routes),
        ("retrieval", retrieval, retrieval_summary, routes),
    ):
        rows = list(experiment(inputs))
        summary = list(summarize(rows))
        write_csv(args.output / f"{name}-cases.csv", rows)
        write_csv(args.output / f"{name}-summary.csv", summary)
        print(f"Finished {name} ({len(rows)} observations).", flush=True)
        if name == "scaling":
            scale = summary
        elif name == "threshold":
            plots(args.output, scale, summary)


if __name__ == "__main__":
    main()
