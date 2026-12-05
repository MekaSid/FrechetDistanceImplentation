"""Write the findings and measurement notes for the focused run."""

from statistics import median


def write_summary(output, situations, threshold, runtime, environment, deltas, sizes, seeds):
    lines = [
        "# Focused Fréchet edit-distance experiments",
        "",
        "## 1. Which edit operations are needed?",
        "",
        f"Three corruptions of the same six-vertex reference curve, at δ = {deltas[0]:g}.",
        "Cells show minimum edits and median runtime in milliseconds.",
        "",
        "| Corruption | Deletion only | Insertion only | Combined |",
        "| --- | --- | --- | --- |",
    ]
    for scenario in dict.fromkeys(row["scenario"] for row in situations):
        cases = [row for row in situations if row["scenario"] == scenario]
        cells = [f'{row["edits"] if row["feasible"] else "Infeasible"} ({row["runtime_ms"]:.3f} ms)'
                 for row in cases]
        lines.append(f"| {scenario} | " + " | ".join(cells) + " |")
    lines.extend([
        "",
        "Deleting the outlier suffices in the first case. Inserting the missing corners suffices "
        "in the second. The mixed case needs both operations at this threshold. Each illustrated "
        "repair was independently checked with ordinary discrete Fréchet distance. [Before and after](curve-repairs.pdf)",
        "",
        "## 2. What changes as δ increases?",
        "",
        "The following values are the first feasible thresholds **in the sampled grid**. "
        "An em dash means the method stayed infeasible at all seven sampled thresholds.",
        "",
        "| Corruption | Deletion only | Insertion only | Combined |",
        "| --- | --- | --- | --- |",
    ])
    for scenario in dict.fromkeys(row["scenario"] for row in threshold):
        cells = []
        for method in dict.fromkeys(row["method"] for row in threshold):
            matching = [row["delta"] for row in threshold if row["scenario"] == scenario
                        and row["method"] == method and row["feasible"]]
            cells.append(f"{min(matching):g}" if matching else "—")
        lines.append(f"| {scenario} | " + " | ".join(cells) + " |")
    lines.extend([
        "",
        "The combined method's cost for missing corners drops from two insertions to one at "
        "δ = 0.5, where a new vertex can cover both corners. The sweep samples changes in edit "
        "count at seven thresholds. [Threshold plot](threshold-sensitivity.pdf)",
        "",
        "## 3. How does runtime grow?",
        "",
        "| Method | Median time at endpoints (ms) | Growth | Peak traced KiB at largest size |",
        "| --- | --- | --- | --- |",
    ])
    for method in dict.fromkeys(row["method"] for row in runtime):
        small, large = ([row for row in runtime if row["method"] == method and row["size"] == size]
                        for size in (sizes[0], sizes[-1]))
        first, last = (median(row["total_ms"] for row in subset) for subset in (small, large))
        memory = median(row["peak_traced_kib"] for row in large)
        lines.append(f"| {method} | {first:.2f} → {last:.2f} | {last/first:.1f}× | {memory:.1f} |")
    lines.extend([
        "",
        "With m = n, both theoretical expressions grow quadratically. These three sizes "
        "compare practical costs at equal lengths. A separate measurement of μ preprocessing "
        "is in the runtime CSV. It estimates that component's cost independently of the full "
        "call. [Runtime plot](runtime-by-size.pdf)",
        "",
        "## Reproduction and limits",
        "",
        f"- Machine environment: {environment}.",
        f"- Timing sizes {sizes} and paired random-walk seeds {seeds}. The timing sweep uses δ = 0.15.",
        "- Timing excludes input generation, witness reconstruction, and memory tracing. "
        "Each value is the median of five calls per seed after a warmup, or 15 calls for a teaching case. "
        "Runtime plot whiskers span the interquartile range across seeds.",
        "- Peak memory measures traced allocations in a separate call. The synthetic teaching cases "
        "illustrate specific failure modes. Timing covers only small, equal-length synthetic curves.",
        "- The code tracks whether the current alignment ends at the original editable vertex "
        "before permitting vertical reuse. This refinement preserves the work bounds and "
        "allows backtracking to produce verified repairs.",
        "",
        "## Related work",
        "",
        "Ordinary discrete Fréchet distance minimizes the largest matched distance along a monotone "
        "alignment of two fixed curves. Fox et al. fix the distance threshold and minimize the "
        "number of vertex edits to one curve. [Fox et al. (2024), §5](https://arxiv.org/html/2403.12878#S5)",
        "",
        "EDR counts trajectory sequence edits under a point-matching tolerance. LCSS emphasizes "
        "the longest approximately matching subsequence and can skip unmatched observations. "
        "[EDR paper](https://digitalcommons.njit.edu/fac_pubs/19908/) · "
        "[LCSS paper](https://alumni.cs.ucr.edu/~mvlachos/pubs/icde02/)",
        "",
        "The Rust library traj-dist-rs offers EDR, LCSS, and ordinary discrete Fréchet "
        "among its trajectory comparison routines. [Library documentation](https://docs.rs/traj-dist-rs/latest/traj_dist_rs/)",
    ])
    (output / "RESULTS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
