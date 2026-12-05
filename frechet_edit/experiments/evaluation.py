"""Run staged scalability, paired DP, and corruption experiments."""

import argparse
import csv
import json
import math
import platform
from pathlib import Path
import subprocess
from time import perf_counter_ns

import numpy as np

from frechet_edit import ordinary_discrete_frechet
from frechet_edit.combined import _solve as combined_dp
from frechet_edit.insertion import _solve as insertion_dp
from frechet_edit.preprocessing import compute_mu
from .focused import METHODS, peak_kib
from .generators import generate_curves


KERNELS = {"Insertion only": insertion_dp, "Combined": combined_dp}
SIZES = (25, 50, 100, 200, 400, 800)
SHAPES = ("smooth", "turn", "zigzag", "loop", "random_walk")


def record(path, rows):
    with path.open("a", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        if stream.tell() == 0:
            writer.writeheader()
        writer.writerows(rows)


def samples(call, repeat):
    call()
    values = []
    for _ in range(repeat):
        start = perf_counter_ns()
        result = call()
        values.append((perf_counter_ns() - start) / 1e6)
    return result, values


def scalability(output):
    for size in SIZES:
        for ratio, m, n in (("1:4", max(1, round(size / 4)), size),
                            ("1:1", size, size), ("4:1", size, max(1, round(size / 4)))):
            seeds = 10 if size <= 200 else 5 if size == 400 else 3
            print(f"Scalability size={size}, ratio={ratio}, seeds={seeds}", flush=True)
            for index in range(seeds):
                seed = 1000 + index
                pair = generate_curves("random_walk", m, n, seed=seed)
                pi, sigma, delta = pair.pi, pair.sigma, 0.15
                mu_result, preprocess = samples(lambda: compute_mu(pi, delta), 3)
                mu = mu_result.mu
                rows = []
                for name, algorithm in METHODS.items():
                    solve = KERNELS.get(name)
                    call = (lambda: solve(pi, sigma, delta, mu)) if solve else (
                        lambda: algorithm(pi, sigma, delta))
                    result, dp_times = samples(call, 3)
                    # Trace one paired seed per size/ratio, separately from runtime.
                    peak = peak_kib(lambda: algorithm(pi, sigma, delta)) if index == 0 else None
                    stages = preprocess if solve else [0.0] * 3
                    rows.extend({
                        "size": size, "ratio": ratio, "m": m, "n": n, "seed": seed,
                        "delta": delta, "method": name, "repeat": repeat,
                        "preprocess_ms": pre, "dp_ms": dp, "total_ms": pre + dp,
                        "peak_traced_kib": peak if repeat == 0 else None,
                        "edits": result.min_edits,
                        "mean_window": np.mean([i + 1 - mu[i] for i in range(1, m + 1)]),
                    } for repeat, (pre, dp) in enumerate(zip(stages, dp_times)))
                record(output / "scalability.csv", rows)


def ablation(output):
    for size in (25, 50, 100, 200, 400):
        for delta in (0.04, 0.8):
            print(f"DP comparison size={size}, delta={delta}", flush=True)
            for index in range(5 if size <= 200 else 2):
                seed = 2000 + index
                pair = generate_curves("smooth", size, size, seed=seed)
                pi, sigma = pair.pi, pair.sigma
                result, prep = samples(lambda: compute_mu(pi, delta), 3)
                mu = result.mu
                width = np.mean([i + 1 - mu[i] for i in range(1, size + 1)])
                for name, solve in KERNELS.items():
                    queue, scan = [], []
                    for repeat in range(3):
                        # Alternate order to mitigate systematic warm-cache advantage.
                        order = (False, True) if (index + repeat) % 2 == 0 else (True, False)
                        times = {}
                        solutions = {}
                        for scanning in order:
                            if repeat == 0:
                                solve(pi, sigma, delta, mu, scan=scanning)
                            start = perf_counter_ns()
                            solutions[scanning] = solve(pi, sigma, delta, mu, scan=scanning)
                            times[scanning] = (perf_counter_ns() - start) / 1e6
                        if solutions[False].min_edits != solutions[True].min_edits:
                            raise RuntimeError(f"Queue and scan disagree for {size}, {seed}, {delta}, {name}")
                        queue.append(times[False])
                        scan.append(times[True])
                    record(output / "ablation.csv", [{
                        "size": size, "seed": seed, "delta": delta, "method": name,
                        "repeat": repeat, "mean_window": width, "preprocess_ms": pre,
                        "queue_dp_ms": q, "scan_dp_ms": s,
                        "queue_total_ms": pre + q, "scan_total_ms": pre + s,
                        "edits": solutions[False].min_edits,
                    } for repeat, (pre, q, s) in enumerate(zip(prep, queue, scan))])


def corrupt(shape, kind, seed):
    rng = np.random.default_rng(seed)
    t = np.linspace(0, 1, 80)
    if shape in ("smooth", "random_walk"):
        pi = generate_curves(shape, 80, 80, seed=seed).pi.copy()
    elif shape == "turn":
        pi = np.column_stack((np.minimum(t, 0.5), np.maximum(t - 0.5, 0)))
    elif shape == "zigzag":
        pi = np.column_stack((t, np.interp(t, np.linspace(0, 1, 9), [0, .4] * 4 + [0])))
    else:
        pi = np.column_stack((np.cos(2 * np.pi * t), np.sin(2 * np.pi * t)))
    pi += rng.normal(0, 0.004, pi.shape)
    pi = (pi - pi.min(axis=0)) / np.ptp(pi, axis=0).max()
    sigma = pi.copy()
    if kind in ("missing", "mixed"):
        sigma = np.delete(sigma, rng.choice(np.arange(1, len(sigma) - 1), 10, replace=False), axis=0)
    outliers = []
    if kind in ("outliers", "mixed"):
        center = (pi.min(axis=0) + pi.max(axis=0)) / 2
        for gap, angle in sorted(zip(rng.choice(np.arange(1, len(sigma)), 5, replace=False),
                                     rng.uniform(0, 2 * np.pi, 5)), reverse=True):
            outlier = center + 1.5 * np.array([np.cos(angle), np.sin(angle)])
            outliers.append(outlier.tolist())
            sigma = np.insert(sigma, gap, outlier, axis=0)
    return pi, sigma, outliers


def situations(output):
    conditions = [(shape, kind, delta) for shape in SHAPES
                  for kind in ("outliers", "missing", "mixed") for delta in (0.02, 0.08)]
    conditions += [("zigzag", "mixed", delta) for delta in (0.04, 0.16, 1.4)]
    exhibits = {}
    for shape, kind, delta in conditions:
        print(f"Corruption {shape}, {kind}, delta={delta}", flush=True)
        for index in range(20):
            seed = 3000 + index
            pi, sigma, outliers = corrupt(shape, kind, seed)
            outcomes = {}
            rows = []
            for name, algorithm in METHODS.items():
                start = perf_counter_ns()
                initial = algorithm(pi, sigma, delta)
                elapsed = (perf_counter_ns() - start) / 1e6
                result = algorithm(pi, sigma, delta, return_witness=True)
                if result.min_edits != initial.min_edits:
                    raise RuntimeError("Witness and count calls disagree")
                distance = ordinary_discrete_frechet(pi, result.edited_sigma) if result.feasible else None
                if result.feasible and (distance > delta + 1e-9 or len(result.operations) != result.min_edits):
                    raise RuntimeError("Invalid witness")
                outcomes[name] = result
                rows.append({
                    "shape": shape, "corruption": kind, "delta": delta, "seed": seed,
                    "m": len(pi), "n": len(sigma), "method": name, "feasible": result.feasible,
                    "edits": result.min_edits, "insertions": sum(op.kind == "insert" for op in result.operations)
                    if result.feasible else None, "deletions": sum(op.kind == "delete" for op in result.operations)
                    if result.feasible else None, "runtime_ms": elapsed, "repaired_distance": distance,
                    "peak_traced_kib": peak_kib(lambda: algorithm(pi, sigma, delta)) if index == 0 else None,
                })
            both = outcomes["Combined"]
            restricted = min(outcomes[name].min_edits for name in ("Deletion only", "Insertion only"))
            if both.min_edits > restricted:
                raise RuntimeError("Combined exceeds a restricted result")
            for row in rows:
                row["strict_vs_best_restricted"] = both.min_edits < restricted
                row["combined_only_feasible"] = math.isinf(restricted) and both.feasible
            record(output / "situations.csv", rows)
            exhibit = {"shape": shape, "corruption": kind, "delta": delta, "seed": seed,
                       "reference": pi.tolist(), "editable": sigma.tolist(), "outliers": outliers,
                       "result": both.as_dict()}
            if kind == "mixed" and delta <= .08 and math.isinf(restricted):
                exhibits.setdefault("combined_only", exhibit)
            if math.isfinite(restricted) and both.min_edits < restricted:
                exhibits.setdefault("strict_finite_gain", exhibit)
            if kind == "missing" and delta == .08 and both.min_edits == 0:
                exhibits.setdefault("missing_no_edits", exhibit)
    (output / "exhibits.json").write_text(json.dumps(exhibits, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("scalability", "ablation", "situations", "all"))
    parser.add_argument("--output", type=Path, default=Path("experiments/evaluation"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if not (args.output / "environment.json").exists():
        (args.output / "environment.json").write_text(json.dumps({
            "python": platform.python_version(), "numpy": np.__version__, "platform": platform.platform(),
            "base_commit": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                                          text=True, check=False).stdout.strip(),
            "working_tree_dirty": bool(subprocess.run(["git", "status", "--porcelain"],
                                                     capture_output=True, text=True, check=False).stdout),
            "clock": "perf_counter_ns",
        }, indent=2) + "\n", encoding="utf-8")
    phases = {"scalability": scalability, "ablation": ablation, "situations": situations}
    selected = phases if args.phase == "all" else {args.phase: phases[args.phase]}
    for name, run in selected.items():
        path = args.output / f"{name}.csv"
        if path.exists():
            parser.error(f"{path} already exists. Use a fresh output directory for this phase.")
        run(args.output)


if __name__ == "__main__":
    main()
