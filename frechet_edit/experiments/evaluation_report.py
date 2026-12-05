"""Summarize completed evaluation CSVs and generate report figures."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
from statistics import median

import numpy as np

from .evaluation import METHODS, SIZES, record
from .focused import STYLES
from .plotting import _matplotlib, _save


def read(path, count):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != count:
        raise ValueError(f"{path} has {len(rows)} rows, expected {count}. Finish the run first.")
    return rows


def groups(rows, *fields):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[key] for key in fields)].append(row)
    return result


def values(rows, key):
    return [float(row[key]) for row in rows if row[key] != ""]


def table(headers, rows):
    return "\n".join("| " + " | ".join(map(str, line)) + " |"
                     for line in (headers, ["---"] * len(headers), *rows))


def seed_medians(rows, field):
    return [median(values(point, field)) for point in groups(rows, "seed").values()]


def scale_figures(plt, output, data):
    part = groups(data, "ratio", "method", "size")
    summary = []
    for metric, title, filename in (
        ("total_ms", "Median staged runtime (ms)", "runtime"),
        ("peak_traced_kib", "Peak traced allocation (KiB)", "memory"),
    ):
        fig, axes = plt.subplots(1, 3, figsize=(11, 3.75), sharey=True)
        for ax, ratio in zip(axes, ("1:4", "1:1", "4:1")):
            for name, (color, marker) in STYLES.items():
                medians, lower, upper = [], [], []
                for size in SIZES:
                    rows = part[ratio, name, str(size)]
                    observations = seed_medians(rows, metric) if metric == "total_ms" else values(rows, metric)
                    lo, mid, hi = np.quantile(observations, [0.25, 0.5, 0.75])
                    medians.append(mid)
                    lower.append(mid - lo)
                    upper.append(hi - mid)
                    if metric == "total_ms":
                        summary.append({
                            "ratio": ratio, "method": name, "size": size, "m": rows[0]["m"],
                            "n": rows[0]["n"], "seeds": len(observations), "median_ms": mid,
                            "q1_ms": lo, "q3_ms": hi, "median_dp_ms": median(seed_medians(rows, "dp_ms")),
                            "median_preprocess_ms": median(seed_medians(rows, "preprocess_ms")),
                            "peak_traced_kib_seed_1000": values(rows, "peak_traced_kib")[0],
                        })
                ax.errorbar(SIZES, medians, yerr=[lower, upper] if metric == "total_ms" else None,
                            color=color, marker=marker, label=name, capsize=2)
            ax.set(xscale="log", yscale="log", title=f"m:n ≈ {ratio}", xlabel="Larger input length")
            ax.set_xticks(SIZES, [str(s) for s in SIZES], fontsize=8)
            ax.tick_params(axis="x", which="minor", labelbottom=False)
        axes[0].set_ylabel(title)
        fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False)
        fig.subplots_adjust(bottom=.25, wspace=.12)
        _save(plt, fig, output, filename)
    return summary


def ablation_figure(plt, output, data):
    summary = []
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
    conditions = groups(data, "delta", "method", "size")
    for ax, delta in zip(axes, ("0.04", "0.8")):
        for name in ("Insertion only", "Combined"):
            x, y = [], []
            for size in (25, 50, 100, 200, 400):
                rows = conditions[delta, name, str(size)]
                for row in rows:
                    for stage in ("dp", "total"):
                        row[f"{stage}_speedup"] = float(row[f"scan_{stage}_ms"]) / float(row[f"queue_{stage}_ms"])
                dp = seed_medians(rows, "dp_speedup")
                total = seed_medians(rows, "total_speedup")
                summary.append({
                    "delta": delta, "method": name, "size": size, "seeds": len(dp),
                    "mean_window": float(rows[0]["mean_window"]),
                    "preprocess_ms": median(seed_medians(rows, "preprocess_ms")),
                    "queue_dp_ms": median(seed_medians(rows, "queue_dp_ms")),
                    "scan_dp_ms": median(seed_medians(rows, "scan_dp_ms")),
                    "dp_speedup": median(dp), "dp_speedup_q1": np.quantile(dp, .25),
                    "dp_speedup_q3": np.quantile(dp, .75), "total_speedup": median(total),
                })
                x.append(size)
                y.append(median(dp))
            color, marker = STYLES[name]
            ax.plot(x, y, color=color, marker=marker, label=name)
        ax.axhline(1, color="0.4", linestyle="--")
        ax.set(xscale="log", yscale="log", title=f"Threshold δ = {delta}", xlabel="Vertices per curve")
        ax.set_xticks(x, [str(size) for size in x])
        ax.tick_params(axis="x", which="minor", labelbottom=False)
    axes[0].set_ylabel("Direct scan / queue DP time")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    _save(plt, fig, output, "queue-speedup")
    return summary


def situational_figures(plt, output, rows, exhibits):
    summary = []
    for (shape, corruption, delta, method), case in groups(rows, "shape", "corruption", "delta", "method").items():
        feasible = [row for row in case if row["feasible"] == "True"]
        summary.append({
            "shape": shape, "corruption": corruption, "delta": delta, "method": method,
            "cases": len(case), "feasible": len(feasible), "feasibility_rate": len(feasible) / len(case),
            "median_finite_edits": median(values(feasible, "edits")) if feasible else None,
            "median_insertions": median(values(feasible, "insertions")) if feasible else None,
            "median_deletions": median(values(feasible, "deletions")) if feasible else None,
            "median_runtime_ms": median(values(case, "runtime_ms")),
            "peak_traced_kib_seed_3000": values(case, "peak_traced_kib")[0],
            "strict_count": sum(row["strict_vs_best_restricted"] == "True" for row in case),
            "combined_only_count": sum(row["combined_only_feasible"] == "True" for row in case),
        })
    mixed = [r for r in summary if r["shape"] == "zigzag" and r["corruption"] == "mixed"]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.7), constrained_layout=True)
    for method, (color, marker) in STYLES.items():
        ordered = sorted((r for r in mixed if r["method"] == method), key=lambda row: float(row["delta"]))
        x = [float(r["delta"]) for r in ordered]
        axes[0].plot(x, [r["feasibility_rate"] for r in ordered], color=color, marker=marker, label=method)
        axes[1].plot(x, [r["median_finite_edits"] for r in ordered], color=color, marker=marker)
    axes[0].set_ylabel("Feasible fraction")
    axes[1].set_ylabel("Median edits among feasible cases")
    for ax in axes:
        ax.set(xscale="log", xlabel="Threshold δ")
        ax.set_xticks(x, [f"{v:g}" for v in x])
        ax.tick_params(axis="x", which="minor", labelbottom=False)
    axes[0].legend(frameon=False)
    fig.suptitle("Mixed corruption on zigzags, 20 paired inputs")
    _save(plt, fig, output, "corruption-threshold")
    fig, axes = plt.subplots(len(exhibits), 2, figsize=(8, 2.8 * len(exhibits)), squeeze=False,
                             constrained_layout=True)
    for pair, (kind, example) in zip(axes, exhibits.items()):
        pi = np.asarray(example["reference"])
        sigma = np.asarray(example["editable"])
        result = example["result"]
        edited = np.asarray(result["edited_sigma"])
        for ax, points, label in zip(pair, (sigma, edited), ("Before", "After")):
            ax.plot(*pi.T, "--", color="#777777", label="Reference")
            ax.plot(*points.T, "-o", markersize=2, label="Editable curve")
            ax.set(aspect="equal", title=f"{label} · {example['shape']} · δ={example['delta']:g}")
        deleted = [sigma[op["original_index"]] for op in result["operations"] if op["kind"] == "delete"]
        inserted = [op["point"] for op in result["operations"] if op["kind"] == "insert"]
        for ax, points, marker, label in ((pair[0], deleted, "x", "Deleted"),
                                          (pair[1], inserted, "D", "Inserted")):
            if points:
                ax.scatter(*np.asarray(points).T, marker=marker, s=22, color="#a84c12", label=label)
            ax.legend(frameon=False)
        bounds = np.concatenate((pi, sigma, edited))
        for ax in pair:
            ax.set(xlim=(bounds[:, 0].min() - .1, bounds[:, 0].max() + .1),
                   ylim=(bounds[:, 1].min() - .1, bounds[:, 1].max() + .1))
        pair[0].set_ylabel(kind.replace("_", " ").capitalize())
    _save(plt, fig, output, "verified-repairs")
    return summary


def markdown(output, scale, queue, situ, environment, exhibits, raw_situ):
    scaling_rows = []
    last_rows = []
    for (ratio, method), rows in groups(scale, "ratio", "method").items():
        last = rows[-1]
        # Fit larger sizes to reduce fixed per-call overhead.
        large = [r for r in rows if r["size"] >= 100]
        work = [int(r["m"]) * int(r["n"]) + (int(r["m"]) ** 2 if method != "Deletion only" else 0) for r in large]
        slope = np.polyfit(np.log(work), np.log([r["median_ms"] for r in large]), 1)[0]
        scaling_rows.append((ratio, method, f"{slope:.2f}"))
        last_rows.append((ratio, method, f'{last["median_ms"]:.1f}', f'{last["median_preprocess_ms"]:.1f}',
                          f'{last["peak_traced_kib_seed_1000"]:.0f}'))
    ablation_rows = []
    for (delta, method), rows in groups(queue, "delta", "method").items():
        last = rows[-1]
        first_win = next((r["size"] for r in rows if r["dp_speedup_q1"] > 1), "—")
        ablation_rows.append((delta, method, first_win, f'{last["mean_window"]:.1f}',
                              f'{last["dp_speedup"]:.2f}×', f'{last["total_speedup"]:.2f}×'))
    wide = [r for r in queue if r["size"] == 400 and r["delta"] == "0.8"]
    narrow = [r for r in queue if r["size"] == 25 and r["delta"] == "0.04"]
    outcomes = []
    for (kind, delta), rows in groups(situ, "corruption", "delta").items():
        total = sum(r["cases"] for r in rows if r["method"] == "Combined")
        counts = [sum(r["feasible"] for r in rows if r["method"] == method) for method in METHODS]
        combined = [r for r in rows if r["method"] == "Combined"]
        strict = sum(r["strict_count"] for r in combined)
        exclusive = sum(r["combined_only_count"] for r in combined)
        outcomes.append((kind, delta, total, *counts, exclusive, strict - exclusive))
    geometry = []
    for shape in ("smooth", "turn", "zigzag", "loop", "random_walk"):
        row = next(r for r in situ if r["shape"] == shape and r["corruption"] == "missing"
                   and r["delta"] == "0.02" and r["method"] == "Deletion only")
        other = [r for r in situ if r["shape"] == shape and r["corruption"] == "missing"
                 and r["delta"] == "0.02" and r["method"] == "Insertion only"][0]
        geometry.append((shape, f'{row["feasible"]}/20', other["median_finite_edits"]))
    slope_values = [float(row[2]) for row in scaling_rows]
    largest = {(r["ratio"], r["method"]): r for r in scale if r["size"] == 800}
    balanced_insertion = largest["1:1", "Insertion only"]
    balanced_combined = largest["1:1", "Combined"]
    deletion = largest["1:1", "Deletion only"]
    prep_ratio = (largest["4:1", "Insertion only"]["median_preprocess_ms"]
                  / largest["1:4", "Insertion only"]["median_preprocess_ms"])
    mixed_rows = [row for row in outcomes if row[0] == "mixed" and row[1] in {"0.02", "0.08"}]
    strict_total = sum(row[-1] for row in outcomes)
    exclusive_total = sum(row[-2] for row in outcomes)
    sample_total = sum(row[2] for row in outcomes)
    examples = []
    for name, example in exhibits.items():
        matches = [row for row in raw_situ if
                   (row["shape"], row["corruption"], float(row["delta"]), int(row["seed"]))
                   == (example["shape"], example["corruption"], example["delta"], example["seed"])]
        examples.append((name.replace("_", " "), example["shape"], example["delta"], *[
            row["edits"] if row["feasible"] == "True" else "Infeasible" for row in matches
        ]))
    retrieval = output / "retrieval-summary.csv"
    retrieval_section = "Ordinary discrete Fréchet serves as the independent matching verifier. EDR, LCSS, and traj-dist-rs provide related-work context."
    if retrieval.exists():
        ranking = read(retrieval, 6)
        retrieval_section = f"""## 4. Secondary trajectory-ranking comparison

**Question and hypothesis.** Do the edit models distinguish related routes despite mixed corruption? The combined score should be less sensitive to outliers than ordinary discrete Fréchet and less prone to infeasible ties than the restricted edit models.

**Design.** Each partition independently generates 12 groups of three normalized random-walk routes. Within each group, match three queries to three noisy, mixed-corruption candidates after downsampling. The matching underlying route gives 36 positives and 72 negatives per partition. For each thresholded method, select the tolerance that maximizes calibration ROC-AUC from 0.025, 0.05, 0.10, and 0.20. Evaluate that choice on separate held-out trajectories. Edit scores are divided by the larger curve length and infeasible scores tie at infinity. Ranking compares ordering within each method. AUC awards half credit for a tie. EDR, LCSS, and ordinary discrete Fréchet use [traj-dist-rs](https://github.com/Davidham3/traj-dist-rs), version {ranking[0]["library_version"]}.

{table(("Method", "Selected tolerance", "Calibration AUC", "Held-out AUC"), [
    (r["method"], r["selected_delta"] or "—", f'{float(r["calibration_auc"]):.3f}', f'{float(r["held_out_auc"]):.3f}')
    for r in ranking
])}

The scores describe this small synthetic task with one corruption regime and shared queries. The test pairs within a group are correlated, so the AUC differences do not establish significance or general performance on real trajectories.

[Ranking scores](retrieval.csv) · [Ranking summary](retrieval-summary.csv)
"""
    opening = (
        f"Combined editing was the only feasible repair in {exclusive_total} of {sample_total} "
        f"pair-threshold observations and improved a finite restricted optimum in {strict_total}. "
        f"At 800 × 800, its median time was {balanced_combined['median_ms'] / balanced_insertion['median_ms']:.2f}× "
        "insertion-only time. The expanded study measures scalability, isolates the effect of the "
        "monotonic queue, and tests how geometry and threshold influence repairs."
    )
    (output / "REPORT.md").write_text(f"""# Fréchet edit distance experimental evaluation

{opening}

The primary comparison uses deletion-only, insertion-only, and combined editing on paired planar inputs. Each method minimizes the number of permitted edits at a fixed strong discrete Fréchet threshold. This run uses the corrected prefix DP and enclosing-circle algorithm. The earlier 6,000-trial benchmark and the interrupted expansion are excluded. Earlier focused figures document teaching examples, and their timings predate the enclosing-circle correction.

## Correctness and guarantees

The DP uses a separate state for an alignment ending on the current original vertex. Only that state permits a vertical reuse of the vertex. Insertions use a minimum enclosing ball to test whether one arbitrary planar point can span a contiguous reference interval. Deletion and insertion are restrictions of the combined feasible set, so combined editing cannot cost more than either restricted method. Increasing δ can only expand feasibility, so minimum edit counts cannot increase. Combined editing always admits deleting all editable vertices and inserting the reference vertices.

Let F(i,j) denote the best cost for prefixes of lengths i and j. Let K(i,j) denote the best cost if the final match uses original vertex j. When the last pair is within δ, K is the minimum of F(i−1,j−1), F(i,j−1), and K(i−1,j). These are a diagonal match, a horizontal match, and vertical reuse, respectively. Otherwise K is infinite. F takes the minimum of K and the allowed edit transitions. Deletion adds one to F(i,j−1). Insertion adds one to the minimum of F(k,j) over admissible suffixes π[k+1…i]. The earliest admissible start moves monotonically, so each queue entry is added and removed at most once per column.

The original enclosing-circle routine could replace a constrained boundary circle with an unconstrained three-point circle that excluded earlier points. The revised algorithm retains both boundary points and finds the tightest center constraint on their perpendicular bisector. A separate test compares its radius and containment against exhaustive support-center enumeration for 100 point sets. Floating-point tolerances still apply near equality.

The test suite includes exhaustive checks at δ = 0, deletion-subsequence enumeration, and a positive-δ geometric oracle on 120 tiny randomized pairs. The oracle independently enumerates single-point centers, pair midpoints, and triple circumcenters. A minimum enclosing circle has at most three supporting points, so these candidates include a valid representative for every feasible inserted block on these small inputs. It enumerates edit sequences and checks monotone reachability independently of the edit recurrence. This is a geometric reduction, not a coordinate-grid search. Every feasible repair in the corruption study was reconstructed and checked with ordinary discrete Fréchet distance, including edit-count verification. All timed queue/scan pairs returned equal counts.

## 1. How does runtime scale?

**Hypothesis.** Deletion time follows O(mn). The insertion-based methods have expected O(m² + mn) time in this implementation, with μ preprocessing contributing the m² term. DP storage grows with mn.

**Design.** Normalized noisy random-walk pairs, δ = 0.15, ratios near 1:4, 1:1 and 4:1. Sizes 25–800 refer to the larger length. Ten seeds through 200, five at 400, three at 800. Three wall-clock repetitions following a warmup per seed and stage. Total runtime adds separately timed preprocessing and DP (for deletion, the full call is the DP proxy). Input generation, memory tracing, and plotting are outside timing. Runtime whiskers show seed-median IQR. Memory is a separate traced call on seed 1000 per configuration. We capped the repeated sweep at 800 because tracing the largest insertion-based configurations dominated elapsed experiment time. Extending both dimensions to 1600 would quadruple the DP grid and could substantially increase preprocessing time.

{table(("m:n", "Method", "Total ms at 800", "μ ms at 800", "Traced KiB"), last_rows)}

{table(("m:n", "Method", "Slope vs theoretical work"), scaling_rows)}

Slopes fit log median time versus log predicted work over sizes 100, 200, 400, and 800. A slope near 1 is consistent with proportional work. In particular, four points on fixed-ratio paths cannot independently identify m² and mn. Random-walk geometry and μ-window lengths also change with size. This is a scaling check on the measured range, not an asymptotic proof. Peak traced allocation excludes untraced process memory and reflects one input per configuration.

The fitted slopes range from {min(slope_values):.2f} to {max(slope_values):.2f}. At 800 × 800, combined editing took {balanced_combined["median_ms"]/balanced_insertion["median_ms"]:.2f}× insertion-only time and {balanced_combined["median_ms"]/deletion["median_ms"]:.2f}× deletion-only time. Exchanging the long reference for the short reference at the same grid area reduced median μ time by a factor of {prep_ratio:.1f}. That swap directly probes the asymmetry between reference-only preprocessing and grid work.

[Runtime](runtime.pdf) · [Memory](memory.pdf) · [Per-size summaries](scalability-summary.csv)

## 2. When does a monotonic queue pay off?

**Hypothesis.** The queue should win as admissible insertion windows widen. Its bookkeeping can be comparable to scanning when windows are short.

**Design.** Balanced smooth pairs with sizes 25–400. δ = 0.04 and 0.8 create different window widths. Both variants share the same preprocessing output, DP, and allocations. Only range-minimum selection changes. Direct scanning explicitly visits each predecessor. Each seed has three measurements after warmup, with alternating execution order. Five seeds through 200 and two at 400.

{table(("δ", "Method", "First size with Q1 > 1", "Mean window at 400", "DP speedup at 400", "Total speedup at 400"), ablation_rows)}

Speedup is scan divided by queue time. The first win column gives the earliest *sampled* size whose lower quartile of seed-level ratios exceeds 1. It is a descriptive crossover criterion, especially with two seeds at 400. Shared preprocessing can dilute the DP speedup in total time. The comparison measures these Python implementations and does not predict a crossover for a compiled direct minimum.

At 25 vertices with narrow windows, the DP speedups were {min(r["dp_speedup"] for r in narrow):.2f}–{max(r["dp_speedup"] for r in narrow):.2f}×. At 400 vertices with wide windows, the queue was {min(r["dp_speedup"] for r in wide):.2f}–{max(r["dp_speedup"] for r in wide):.2f}× faster in the DP phase and {min(r["total_speedup"] for r in wide):.2f}–{max(r["total_speedup"] for r in wide):.2f}× faster including preprocessing.

[Speedup plot](queue-speedup.pdf) · [Paired summary](ablation-summary.csv)

## 3. Which corruptions and geometries need each edit model?

**Hypothesis.** Distant outliers should force deletion. Missing samples should require insertion when retained vertices cannot cover a reference interval. Large thresholds can absorb sampling gaps and eventually outliers.

**Design.** Five shape families, each with 80 reference vertices, independently perturbed and normalized by the larger bounding-box span. Remove ten random interior vertices for missing cases. For outlier cases, insert five vertices at random gaps at radius 1.5 from the reference bounding-box center. Mixed cases combine both. Test δ = 0.02 and 0.08 across all shapes and corruptions, plus three additional thresholds on mixed zigzags. Twenty seeds per condition, reused across thresholds for paired comparisons. Timing is one count-only call per instance. Memory is one separate trace per condition and method. Insertion and deletion counts refer to the selected optimum witness and can depend on tie-breaking.

{table(("Corruption", "δ", "Pairs", "Deletion feasible", "Insertion feasible", "Combined feasible", "Combined alone feasible", "Finite strict gain"), outcomes)}

A finite strict gain means combined editing requires fewer edits than the best feasible restricted result. The combined-alone column counts feasibility gains. Keeping these quantities separate avoids conflating an infeasible baseline with a finite cost reduction.

Combined editing was the only feasible method in {exclusive_total}/{sample_total} scored pair-threshold observations, and beat a finite restricted result in {strict_total}/{sample_total}. On the mixed cases across the two common thresholds, it was the only feasible method in {sum(row[-2] for row in mixed_rows)}/{sum(row[2] for row in mixed_rows)} observations. These fractions describe the selected conditions and count a pair again when evaluated at another threshold.

{table(("Shape, missing-only at δ=0.02", "Deletion feasible", "Median insertion-only edits"), geometry)}

The missing-only comparison holds the number of removed vertices fixed and varies the generator. The resulting feasibility differences reflect geometry and sampling together. We use the same pair across thresholds, and the report script checks that each method's count is nonincreasing. Median edits computed only among feasible pairs can mix different subsets at different thresholds.

{table(("Verified example", "Shape", "δ", "Delete", "Insert", "Combined"), examples)}

In the finite-gain example, the combined optimum deletes the five outliers and inserts a vertex to bridge a gap. The deletion-only optimum needs two further removals to obtain an admissible alignment. A different example needs zero edits after ten removals because the retained samples still cover the reference within δ. The literal number of corruptions is therefore a poor proxy for minimum repair cost.

[Threshold and feasibility](corruption-threshold.pdf) · [Verified exhibits](verified-repairs.pdf) · [Per-condition summary](situations-summary.csv)

## Conclusions and scope

1. The scaling fits and stage measurements describe growth over the measured range. Equal-ratio sweeps cannot establish the asymptotic bound or isolate the two insertion terms.
2. The paired ablation measures the effect of the queue separately from preprocessing. Window width, rather than curve length alone, determines the direct scan's work; the table gives the observed crossover and DP versus total impact.
3. Deletion is sufficient when a retained subsequence covers the full ordered reference, as demonstrated by the outlier-only cases. It cannot restore coverage if no retained vertex can match a required reference vertex.
4. Insertion is advantageous for missing-sample cases where every original point can still participate in a feasible alignment. It cannot remove a distant outlier.
5. Combined editing is most useful in mixed cases at tight thresholds. The feasibility and finite-gain columns quantify the benefit separately. The scalability table quantifies its cost relative to insertion alone.
6. The data are synthetic and two-dimensional. The corruption magnitudes, number of seeds at large sizes, and discrete threshold grid limit generalization. Memory tracing is sampled, and the benchmark compares implementations on one machine. Future work could hold one length fixed, benchmark real paired trajectories, and examine finite gains on a distribution of outlier distances.
7. The contribution beyond implementation is the equal-kernel queue ablation and the paired geometry study with independently verified witnesses. The study distinguishes a repair that only becomes feasible from a repair whose finite edit cost improves.

{retrieval_section}

## Reproduction

```sh
python -m pip install -e '.[all]'
python -m pytest -q
python -m frechet_edit.experiments.evaluation all --output experiments/reproduction
python -m frechet_edit.experiments.evaluation_report --output experiments/reproduction
```

Run from the repository root and use a fresh output directory. For the secondary comparison, install `traj-dist-rs==1.0.0rc6` and run `python -m frechet_edit.experiments.retrieval --output experiments/reproduction` before running the report generator. Raw measurements are in scalability.csv, ablation.csv, and situations.csv, with seed, threshold, input size, and method identifiers. exhibits.json records exact plotted coordinates and operations. Environment: {environment["platform"]}, Python {environment["python"]}, NumPy {environment["numpy"]}. The current focused website remains a separate teaching artifact.

Reference: [Fox et al., Fréchet Edit Distance, §5](https://arxiv.org/html/2403.12878#S5).
""", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("experiments/evaluation"))
    output = parser.parse_args().output
    scale = read(output / "scalability.csv", (4 * 10 + 5 + 3) * 3 * 3 * 3)
    queue = read(output / "ablation.csv", (4 * 5 + 2) * 2 * 2 * 3)
    situ = read(output / "situations.csv", 33 * 20 * 3)
    for key, rows in groups(situ, "shape", "corruption", "seed", "method").items():
        costs = [float(row["edits"]) for row in sorted(rows, key=lambda row: float(row["delta"]))]
        if any(b > a for a, b in zip(costs, costs[1:])):
            raise ValueError(f"Nonmonotone threshold results for {key}")
    exhibits = json.loads((output / "exhibits.json").read_text(encoding="utf-8"))
    environment = json.loads((output / "environment.json").read_text(encoding="utf-8"))
    plt = _matplotlib()
    results = (
        scale_figures(plt, output, scale),
        ablation_figure(plt, output, queue),
        situational_figures(plt, output, situ, exhibits),
    )
    for name, rows in zip(("scalability", "ablation", "situations"), results):
        destination = output / f"{name}-summary.csv"
        with destination.open("w", encoding="utf-8"):
            pass
        record(destination, rows)
    markdown(output, *results, environment, exhibits, situ)


if __name__ == "__main__":
    main()
