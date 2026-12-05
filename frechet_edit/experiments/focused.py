"""Run the three presentation experiments and export their data and figures."""

import argparse
import csv
import json
import math
import platform
from pathlib import Path
from time import perf_counter_ns
import tracemalloc

import numpy as np

from frechet_edit import (
    deletions_only, insertions_only, insertions_and_deletions, ordinary_discrete_frechet,
)
from frechet_edit.preprocessing import compute_mu
from .generators import generate_curves
from .plotting import _matplotlib, _save


METHODS = {
    "Deletion only": deletions_only,
    "Insertion only": insertions_only,
    "Combined": insertions_and_deletions,
}
STYLES = dict(zip(METHODS, (("#136b91", "o"), ("#a84c12", "s"), ("#6e4098", "^"))))
DELTAS = (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0)
SIZES = (25, 50, 100)
SEEDS = (42, 43, 44, 45, 46)
RUNTIME_DELTA = 0.15


def teaching_curves():
    reference = np.array([(0, 0), (1, 0), (2, 2), (3, 2), (4, 0), (5, 0)], dtype=float)
    missing = np.delete(reference, (2, 3), axis=0)
    outlier = np.array([[2.5, -2]])
    return reference, {
        "Outliers": np.vstack((reference[:3], outlier, reference[3:])),
        "Missing corners": missing,
        "Mixed": np.vstack((missing[:2], outlier, missing[2:])),
    }


def timed(call, repetitions=5):
    call()  # Warmup before taking the median.
    samples = []
    for _ in range(repetitions):
        start = perf_counter_ns()
        call()
        samples.append((perf_counter_ns() - start) / 1e6)
    return float(np.median(samples))


def peak_kib(call):
    tracemalloc.start()
    try:
        call()
        return tracemalloc.get_traced_memory()[1] / 1024
    finally:
        tracemalloc.stop()


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def situational(plt, output, reference, cases):
    figure, axes = plt.subplots(3, 2, figsize=(8, 7), constrained_layout=True)
    rows, witnesses = [], {}
    for axes_row, (scenario, editable), selected in zip(axes, cases.items(), METHODS):
        witnesses[scenario] = {}
        for name, algorithm in METHODS.items():
            result = algorithm(reference, editable, DELTAS[0], return_witness=True)
            distance = (ordinary_discrete_frechet(reference, result.edited_sigma)
                        if result.feasible else None)
            rows.append({
                "scenario": scenario, "method": name, "delta": DELTAS[0],
                "feasible": result.feasible, "edits": result.min_edits,
                "runtime_ms": timed(lambda: algorithm(reference, editable, DELTAS[0]), 15),
                "repaired_distance": distance,
            })
            witnesses[scenario][name] = result.as_dict()
            if name == selected:
                repaired = result.edited_sigma
        for axis, curve, title in zip(
            axes_row, (editable, repaired), (f"{scenario} · before", f"{selected} · after")
        ):
            axis.plot(*reference.T, "--o", color="#777777", alpha=0.7, label="Reference")
            axis.plot(*curve.T, "-s", color="#136b91", label="Editable curve", markersize=3)
            axis.set(title=title, xlim=(-0.4, 5.4), ylim=(-2.4, 2.4), aspect="equal")
        result = witnesses[scenario][selected]
        removed = [editable[op["original_index"]] for op in result["operations"] if op["kind"] == "delete"]
        inserted = [op["point"] for op in result["operations"] if op["kind"] == "insert"]
        if removed:
            axes_row[0].scatter(*np.array(removed).T, color="#a84c12", marker="x", s=75, label="Deleted", zorder=4)
        if inserted:
            axes_row[1].scatter(*np.array(inserted).T, facecolors="none", edgecolors="#6e4098",
                                s=95, label="Inserted", zorder=4)
        for axis in axes_row:
            axis.legend(loc="lower left", frameon=False)
    write_csv(output / "situations.csv", rows)
    (output / "curves.json").write_text(json.dumps({
        "reference": reference.tolist(), "delta": DELTAS[0],
        "editable": {key: value.tolist() for key, value in cases.items()}, "witnesses": witnesses,
    }, indent=2) + "\n", encoding="utf-8")
    _save(plt, figure, output, "curve-repairs")
    return rows


def threshold_sweep(plt, output, reference, cases):
    figure, axes = plt.subplots(1, 3, sharey=True, figsize=(10, 3.6))
    rows = []
    maximum = 0
    for axis, (scenario, editable) in zip(axes, cases.items()):
        for name, algorithm in METHODS.items():
            counts = [algorithm(reference, editable, delta).min_edits for delta in DELTAS]
            maximum = max(maximum, *(count for count in counts if math.isfinite(count)), 0)
            rows.extend({"scenario": scenario, "method": name, "delta": delta,
                         "edits": count, "feasible": math.isfinite(count)}
                        for delta, count in zip(DELTAS, counts))
            color, marker = STYLES[name]
            axis.plot(DELTAS, [count if math.isfinite(count) else np.nan for count in counts],
                      label=name, color=color, marker=marker)
            # Dedicated band below the numeric axis. Separate methods vertically.
            offset = -0.28 - 0.22 * list(METHODS).index(name)
            missing = [delta for delta, count in zip(DELTAS, counts) if not math.isfinite(count)]
            axis.scatter(missing, [offset] * len(missing), color=color, marker=marker, s=22)
        axis.axhspan(-0.9, -0.12, color="#efefef", zorder=0)
        axis.set(title=scenario, xlabel="Threshold δ")
    axes[0].set(ylim=(-0.9, maximum + 0.3), yticks=[-0.5, *range(maximum + 1)],
                yticklabels=["Infeasible", *map(str, range(maximum + 1))])
    axes[0].set_ylabel("Minimum edits")
    figure.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False)
    figure.subplots_adjust(bottom=0.24, left=0.12)
    write_csv(output / "threshold.csv", rows)
    _save(plt, figure, output, "threshold-sensitivity")
    return rows


def scalability(plt, output):
    rows = []
    for size in SIZES:
        for seed in SEEDS:
            curves = generate_curves("random_walk", size, size, seed=seed)
            mu_ms = timed(lambda: compute_mu(curves.pi, RUNTIME_DELTA))
            for name, algorithm in METHODS.items():
                def call():
                    return algorithm(curves.pi, curves.sigma, RUNTIME_DELTA)

                total_ms = timed(call)
                rows.append({"size": size, "seed": seed, "method": name, "delta": RUNTIME_DELTA,
                             "total_ms": total_ms, "peak_traced_kib": peak_kib(call),
                             "standalone_mu_ms": mu_ms if name != "Deletion only" else None})
    figure, axis = plt.subplots(figsize=(6.3, 4), constrained_layout=True)
    for name, (color, marker) in STYLES.items():
        times = [[row["total_ms"] for row in rows if row["method"] == name and row["size"] == size]
                 for size in SIZES]
        lower, median, upper = np.quantile(times, [0.25, 0.5, 0.75], axis=1)
        axis.errorbar(SIZES, median, yerr=[median - lower, upper - median], color=color,
                      marker=marker, label=name, capsize=4)
    axis.set(xscale="log", yscale="log", xlabel="Vertices per curve (m = n)",
             ylabel="Total runtime (ms)", title="Runtime across five paired seeds")
    axis.set_xticks(SIZES, [str(size) for size in SIZES])
    axis.tick_params(axis="x", which="minor", labelbottom=False)
    axis.legend(frameon=False)
    write_csv(output / "runtime.csv", rows)
    _save(plt, figure, output, "runtime-by-size")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("experiments/focused"))
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    plt = _matplotlib()
    reference, cases = teaching_curves()
    situations = situational(plt, output, reference, cases)
    threshold = threshold_sweep(plt, output, reference, cases)
    runtime = scalability(plt, output)
    from .focused_summary import write_summary

    environment = f"{platform.platform()}, Python {platform.python_version()}, NumPy {np.__version__}"
    write_summary(output, situations, threshold, runtime, environment, DELTAS, SIZES, SEEDS)
    print(output / "RESULTS.md")


if __name__ == "__main__":
    main()
