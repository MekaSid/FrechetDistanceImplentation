"""Summarize runtime and render the related-work retrieval and disagreement figures."""

import argparse
import csv
import json
from pathlib import Path
from statistics import median

import numpy as np

from .evaluation import record
from .evaluation_report import groups
from .plotting import _matplotlib, _save
from .related_work import REGIMES, ROUTES, candidate, route_group


COLORS = ("#1b7396", "#b85916", "#754399", "#595959", "#187858", "#b53860")
MARKERS = ("o", "s", "^", "D", "P", "X")


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def plot_accuracy(plt, output, metrics):
    by_condition = groups(metrics, "corruption", "strength", "method")
    methods = tuple(dict.fromkeys(row["method"] for row in metrics))
    figure, axes = plt.subplots(2, 1, figsize=(8.1, 6.1), sharex=True)
    for axis, key, label in zip(axes, ("auc", "top1"), ("Group ROC-AUC", "Top-1 accuracy")):
        for index, (method, color, marker) in enumerate(zip(methods, COLORS, MARKERS)):
            rows = [by_condition[(*regime, method)][0] for regime in REGIMES]
            values = np.array([float(row[key]) for row in rows])
            lo = np.array([float(row[key + "_lo"]) for row in rows])
            hi = np.array([float(row[key + "_hi"]) for row in rows])
            axis.errorbar(np.arange(len(rows)) + (index - 2.5) * .12, values,
                          yerr=[np.maximum(0, values - lo), np.maximum(0, hi - values)],
                          marker=marker, color=color, capsize=2, linestyle="none", label=method)
        axis.axhline(.5 if key == "auc" else .25, linestyle="--", linewidth=.8, color="0.5")
        axis.set(ylim=(0.17, 1.035), ylabel=label)
    axes[-1].set_xticks(range(len(REGIMES)), [f"{k.title()}\n{s}" for k, s in REGIMES])
    figure.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False)
    figure.subplots_adjust(bottom=.20, hspace=.13)
    _save(plt, figure, output, "retrieval-accuracy")


def plot_examples(plt, output):
    cases = json.loads((output / "disagreements.json").read_text(encoding="utf-8"))
    # Put wins unique to each family first when present.
    preferred = ("Combined", "EDR", "LCSS", "EDR/LCSS", "Combined/EDR", "Combined/LCSS")
    selected = [(key, cases[key]) for key in preferred if key in cases][:3]
    # Also expose tie disagreements from the saved scores. Coordinates are
    # reconstructed from the held-out seeds rather than rescored.
    used_regimes = {(case["corruption"], case["strength"]) for _, case in selected}
    score_rows = read(output / "held-out-scores.csv")
    for (kind, strength, group, query), rows in groups(
        score_rows, "corruption", "strength", "group", "query"
    ).items():
        if len(selected) == 3:
            break
        if (kind, strength) in used_regimes:
            continue
        group, query = int(group), int(query)
        outcomes, tolerances = {}, {}
        for method in ("Combined", "EDR", "LCSS"):
            samples = sorted((row for row in rows if row["method"] == method),
                             key=lambda row: int(row["candidate"]))
            scores = np.array([float(row["distance"]) for row in samples])
            winners = np.flatnonzero(scores == scores.min()).tolist()
            outcomes[method] = {"winners": winners, "correct": query in winners,
                                "scores": [float(x) if np.isfinite(x) else None for x in scores]}
            tolerances[method] = float(samples[0]["tolerance"])
        if len({tuple(row["winners"]) for row in outcomes.values()}) <= 1:
            continue
        routes = route_group(40_000 + group)
        edited = [candidate(route, 50_000 + group * ROUTES + i, kind, strength)
                  for i, route in enumerate(routes)]
        selected.append(("/".join(m for m in outcomes if outcomes[m]["correct"]), {
            "corruption": kind, "strength": strength, "group": group, "query": query,
            "route": routes[query].tolist(), "candidates": [curve.tolist() for curve, _ in edited],
            "outliers": [flags.tolist() for _, flags in edited], "outcomes": outcomes,
            "tolerances": tolerances,
        }))
        used_regimes.add((kind, strength))
    if not selected:
        return
    figure, axes = plt.subplots(len(selected), 2, figsize=(8.3, 2.15 * len(selected)),
                               squeeze=False, constrained_layout=True)
    metadata = []
    for (key, case), pair in zip(selected, axes):
        query = case["query"]
        # Show the wrong candidate chosen by the most methods, breaking ties by index.
        wins = {i: sum(i in result["winners"] for result in case["outcomes"].values())
                for i in range(4) if i != query}
        wrong = max(wins, key=wins.get)
        route = np.asarray(case["route"])
        for axis, index, label in zip(pair, (query, wrong), ("True route", "Competing route")):
            edited = np.asarray(case["candidates"][index])
            flagged = edited[np.asarray(case["outliers"][index], dtype=bool)]
            axis.plot(*route.T, "--", color="#5e6064", label="Query")
            axis.plot(*edited.T, "-o", color="#177c9c", markersize=2, label="Candidate")
            if flagged.size:
                axis.scatter(*flagged.T, color="#b85916", marker="x", s=30, label="Outliers")
            axis.set_title(f"{len(metadata) + 1}. {case['corruption'].title()} / {case['strength']} · {label} {index + 1}")
        for axis in pair:
            axis.set_xlim(-.16, 1.16)
            joint = np.concatenate([route, case["candidates"][query], case["candidates"][wrong]])
            axis.set_ylim(joint[:, 1].min() - .025, joint[:, 1].max() + .025)
        pair[0].legend(frameon=False, loc="best")
        metadata.append({**case, "case": len(metadata) + 1, "shown_competitor": wrong,
                         "methods_including_true": key})
    (output / "plotted-disagreements.json").write_text(json.dumps(metadata, indent=2) + "\n")
    _save(plt, figure, output, "disagreements")


def runtime_summary(output):
    timings = read(output / "timing.csv")
    rows = []
    for (kind, strength, name), values in groups(timings, "corruption", "strength", "method").items():
        means = [median(float(row["mean_ms"]) for row in group)
                 for group in groups(values, "group").values()]
        lo, mid, hi = np.quantile(means, [.25, .5, .75])
        rows.append({"corruption": kind, "strength": strength, "method": name,
                     "median_ms": mid, "q1_ms": lo, "q3_ms": hi})
    destination = output / "timing-summary.csv"
    with destination.open("w", encoding="utf-8"):
        pass
    record(destination, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("experiments/related-work"))
    output = parser.parse_args().output
    metrics = read(output / "metrics.csv")
    if len(metrics) != 36 or len(read(output / "held-out-scores.csv")) != 23_040:
        raise ValueError("The full six-regime run is required.")
    plt = _matplotlib()
    plot_accuracy(plt, output, metrics)
    plot_examples(plt, output)
    runtime_summary(output)


if __name__ == "__main__":
    main()
