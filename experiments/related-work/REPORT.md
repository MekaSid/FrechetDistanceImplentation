# Fréchet edit distance under trajectory corruption

## 1. Introduction

An ordered trajectory can differ from a reference because samples are missing, because the sensor recorded outliers, or because the underlying route is genuinely different. A retrieval score must separate those explanations. An edit algorithm additionally has to produce a feasible repair. We study both tasks using the three discrete Fréchet edit models of Fox, Nayyeri, Perry, and Raichel [1].

The primary engineering contribution is an implementation that returns an optimal edit count and, when feasible, a verifiable edited curve. The experimental contribution is a paired comparison that separates the choice of edit operations, the effect of the monotonic queue, and the ability of the resulting scores to rank similar routes.

**Abstract.** The preserved core evaluation compares deletion-only, insertion-only, and combined editing on paired planar curves. We add an independent held-out ranking study with 40 route groups per condition, testing outlier-only, missing-only, and mixed corruption at two strengths. Ordinary discrete Fréchet, EDR, and LCSS provide three external baselines. We report group-mean ROC-AUC, tie-aware top-1 accuracy, uncertainty obtained by resampling route groups, and matched timing for all six implementations. The comparison distinguishes the value of producing a geometrically feasible repair from ranking accuracy and execution cost.

**Main result.** Combined editing, EDR, and LCSS all achieved group AUC of at least 0.996 across the six tested conditions. Combined editing reached 1.000 top-1 throughout, and the paired intervals do not show a clear ranking advantage over EDR or LCSS. Both library baselines ran substantially faster. Ordinary discrete Fréchet was useful with missing samples but degraded sharply under strong outliers.

**Research questions.** Which corruptions actually require both edits? How much of insertion-based runtime is attributable to preprocessing or the range-minimum transition? Do the high AUCs of the original random-walk pilot persist when the candidate routes are geometrically similar and the corruption regime changes?

**Evidence.** The results on pages 3–4 use the previously collected, corrected core measurements. The related-work results on pages 5–9 come from a new, separately stored dataset. The earlier ranking pilot used 12 held-out groups from a single mixed regime. Its near-perfect EDR, LCSS, and combined AUCs motivated the present study.

{{page}}
## 2. Algorithms and related work

Let π be a fixed reference of length m and σ an editable curve of length n. Strong discrete Fréchet distance minimizes the maximum point-pair distance along a monotone path through their vertex grid. Fréchet edit distance instead fixes a threshold δ and minimizes unit-cost edits to σ that make such a path feasible [1].

The prefix DP maintains a general state F and a keep state K ending on the current original vertex. A close pair can enter K by a diagonal or horizontal match from F, or reuse that same vertex vertically from K. Deletion advances the editable prefix at unit cost. Insertion covers a contiguous reference block at unit cost when its minimum enclosing circle has radius at most δ. The earliest admissible suffix start is monotone. A monotonic queue therefore maintains insertion minima in amortized constant time per grid cell after preprocessing.

| Edit model | Permitted operations | Time in this implementation |
| --- | --- | --- |
| Deletion only | Delete vertices | O(mn) |
| Insertion only | Insert arbitrary planar points | Expected O(m² + mn) |
| Combined | Insert and delete vertices | Expected O(m² + mn) |

**EDR** charges unit cost for gaps and substitutions outside a spatial matching tolerance. A mismatched point can be paid for without forcing a global bottleneck. The implementation normalizes by the longer curve length [2, 4].

**LCSS** maximizes the number of approximately matching points in an ordered subsequence. Its distance is one minus the matched count divided by the shorter length. Shared subsequences can earn the same score even when the unmatched portions differ [3, 4].

**Ordinary discrete Fréchet** preserves full ordered coverage and charges the worst matched separation. This helps when the largest route deviation is discriminative. It can be dominated by a single distant sample. Our external calls use the Euclidean implementations in traj-dist-rs [4].

**Correctness evidence.** The corrected keep-state rule prevents reusing an original vertex consumed by an edit. The enclosing-circle routine retains its boundary constraints. The preserved suite checks 120 positive-threshold tiny pairs against an independent geometric support-center oracle, checks 100 point sets against exhaustive circle support enumeration, and verifies reconstructed repairs with ordinary discrete Fréchet distance. Combined editing cannot exceed either restricted optimum, and increasing δ cannot increase any optimum.

{{page}}
## 3. Preserved core results on scalability

The original corrected sweep used normalized, noisy random-walk pairs. The larger length ranged from 25 to 800 and m:n was approximately 1:4, 1:1, or 4:1. We timed three repetitions after warmup for each seed and stage, with ten seeds through size 200, five at 400, and three at 800. Allocation tracing ran separately on one seed per configuration.

| Method | Median total (ms) | Median μ (ms) | Traced KiB |
| --- | --- | --- | --- |
| Deletion only | 1116.6 | 0.0 | 15044 |
| Insertion only | 2905.2 | 1565.5 | 20061 |
| Combined | 3100.8 | 1565.5 | 20065 |

[Runtime](../evaluation/runtime.pdf)
[Memory](../evaluation/memory.pdf)

The log–log slopes versus predicted work ranged from 0.89 to 1.02. This is consistent with the stated growth over the measured range. Fixed-ratio sweeps cannot independently estimate the m² and mn terms. At the same grid area, increasing the reference from 200 to 800 shifted median μ preprocessing by 10.8×. At 800 × 800, combined editing cost about 7% more than insertion only and used nearly the same traced allocation.

{{page}}
## 4. Preserved queue and repair experiments

Both DP variants use the same preprocessing, state transitions, and allocations. Only minimum selection differs. Queue and direct scan returned identical counts on every measured pair. Wide windows at 400 vertices made queue selection 8.53–9.37× faster in the DP and 2.24–2.26× faster including preprocessing. At 25 vertices with narrow windows, DP speedup was 0.99–1.05×.

| δ | Method | DP speedup | Total speedup |
| --- | --- | --- | --- |
| 0.04 | Insertion only | 1.73× | 1.46× |
| 0.04 | Combined | 1.71× | 1.46× |
| 0.8 | Insertion only | 9.37× | 2.26× |
| 0.8 | Combined | 8.53× | 2.24× |

[Queue speedup](../evaluation/queue-speedup.pdf)

The corruption study used five shape families and 20 seeds per condition. Combined editing was the only feasible method in 134 of 660 pair-threshold observations and improved a finite restricted optimum in two. In one such case, five deletions and one insertion beat seven deletions. At δ = 0.02, no restricted method repaired any of the 100 mixed cases. At δ = 0.08, deletion-only repaired 85 of those 100 cases.

These observations separate three outcomes. Deletion can remove outliers when the remaining vertices cover the reference. Insertions can bridge missing intervals if the originals are compatible. The combined model can do both, but repairing a corrupted curve and identifying its source among lookalikes are different tasks.

{{page}}
## 5. New related-work experiment

Each route group contains four similar 28-vertex curves on a common x-grid. They share a smooth backbone and vary in the amplitude of a localized bump and a broader oscillation. Related pairs share a latent route. The three competing candidates come from the other routes in the same group. This construction makes the negatives geometrically close and avoids making absolute location the main cue.

Every candidate receives independent Gaussian coordinate noise with standard deviation 0.009. This background noise is fixed across conditions. Missing vertices are sampled without replacement from the interior. Outliers are inserted at randomly chosen interior gaps, with a fixed displacement magnitude and uniformly random direction. The same corruption realization is used for a candidate against every query.

| Condition | Mild | Strong |
| --- | --- | --- |
| Outlier only | 2 inserts at distance 0.12 | 6 inserts at distance 0.32 |
| Missing only | 3 removals | 9 removals |
| Mixed | 3 removals and 2 inserts at 0.12 | 9 removals and 6 inserts at 0.32 |

Each regime uses 16 calibration groups and 40 independent held-out groups from disjoint seeds. Groups are reused across conditions for pairing. Each held-out regime has 160 queries and 640 scored pairs per method, with one relevant candidate per query. Tolerances are chosen per method and regime on calibration mean group AUC from 0.02, 0.045, 0.085, and 0.15. Calibration top-1 breaks AUC ties, then the smallest tolerance wins.

Group ROC-AUC is the probability that a positive outranks a negative within the same group. A tie gets half credit. Top-1 accuracy credits a correct candidate tied with k best candidates by 1/k. We average across groups and form 95% percentile intervals using 3,000 whole-group resamples. Paired differences share resamples. The intervals condition on the chosen tolerances and do not adjust for multiple comparisons.

Fréchet edit counts are divided by the larger input length. Infeasible scores remain +∞ and tie with each other. EDR and LCSS use their library normalizations. Methods are compared by rankings, not raw score magnitudes.

{{page}}
## 6. Held-out ranking accuracy

[Accuracy](retrieval-accuracy.pdf)

Chance levels are 0.5 for group AUC and 0.25 for top-1. Because each query contributes three plausible distractors, group AUC and top-1 capture different errors. The group-level intervals reflect variability among independent route groups on this generator. The original random-walk pilot used easier negatives and a different corruption mixture. The new results assess robustness to a different synthetic design, not a direct replication or a claim about real trajectories.

Ordinary discrete Fréchet reached 0.921 AUC under strong missing-only corruption and 0.660 under strong outlier-only corruption. Insertion-only dropped to chance in the strong outlier and mixed regimes. Conversely, deletion-only remained strong against outliers and dropped to 0.519 top-1 under strong missing-only corruption.

{{page}}
## 7. Comparative results and paired uncertainty

**Mean group ROC-AUC**

| Condition | Deletion only | Insertion only | Combined | Discrete Fréchet | EDR | LCSS |
| --- | --- | --- | --- | --- | --- | --- |
| outlier mild | 0.985 | 0.812 | 0.998 | 0.896 | 0.998 | 0.998 |
| outlier strong | 0.985 | 0.500 | 0.998 | 0.660 | 0.998 | 0.998 |
| missing mild | 0.907 | 0.986 | 0.998 | 0.970 | 0.999 | 0.998 |
| missing strong | 0.769 | 0.983 | 0.997 | 0.921 | 0.997 | 0.997 |
| mixed mild | 0.902 | 0.816 | 0.998 | 0.895 | 0.999 | 0.998 |
| mixed strong | 0.751 | 0.500 | 0.997 | 0.655 | 0.996 | 0.997 |

**Mean top-1 accuracy**

| Condition | Deletion only | Insertion only | Combined | Discrete Fréchet | EDR | LCSS |
| --- | --- | --- | --- | --- | --- | --- |
| outlier mild | 0.956 | 0.574 | 1.000 | 0.738 | 0.997 | 0.997 |
| outlier strong | 0.956 | 0.250 | 1.000 | 0.344 | 0.997 | 0.997 |
| missing mild | 0.790 | 0.959 | 1.000 | 0.919 | 1.000 | 1.000 |
| missing strong | 0.519 | 0.956 | 1.000 | 0.812 | 0.997 | 0.997 |
| mixed mild | 0.767 | 0.581 | 1.000 | 0.744 | 1.000 | 1.000 |
| mixed strong | 0.605 | 0.250 | 1.000 | 0.350 | 0.988 | 0.997 |

**Paired top-1 differences with 95% bootstrap intervals**

| Condition | Combined − EDR | Combined − LCSS |
| --- | --- | --- |
| outlier mild | +0.003 [+0.000, +0.009] | +0.003 [+0.000, +0.009] |
| outlier strong | +0.003 [+0.000, +0.009] | +0.003 [+0.000, +0.009] |
| missing mild | +0.000 [+0.000, +0.000] | +0.000 [+0.000, +0.000] |
| missing strong | +0.003 [+0.000, +0.009] | +0.003 [+0.000, +0.009] |
| mixed mild | +0.000 [+0.000, +0.000] | +0.000 [+0.000, +0.000] |
| mixed strong | +0.013 [+0.000, +0.028] | +0.003 [+0.000, +0.009] |

A positive difference favors combined editing. The paired AUC differences and all per-method interval endpoints are in the accompanying CSVs. Bootstrap intervals are descriptive. Several methods and conditions share the same held-out groups.

{{page}}
## 8. Disagreements on held-out queries

[Disagreements](disagreements.pdf)

| Case | Method | Tolerance | True route | Top-ranked routes |
| --- | --- | --- | --- | --- |
| 1 | Combined | 0.02 | 3 | 3 |
| 1 | EDR | 0.02 | 3 | 2 |
| 1 | LCSS | 0.02 | 3 | 3 |
| 2 | Combined | 0.02 | 2 | 2 |
| 2 | EDR | 0.02 | 2 | 2, 3 |
| 2 | LCSS | 0.02 | 2 | 2, 3 |
| 3 | Combined | 0.02 | 2 | 2 |
| 3 | EDR | 0.02 | 2 | 2, 3 |
| 3 | LCSS | 0.02 | 2 | 2, 3 |

In Case 1, EDR prefers the distractor, whereas combined editing and LCSS prefer the true route at the same tolerance. EDR permits a substitution at unit cost, whereas a Fréchet repair may need a deletion and insertion. LCSS can skip unmatched samples without paying a substitution cost. The figures establish that rankings differ. They do not identify a unique DP transition responsible for the difference. The full rankings and coordinates are in plotted-disagreements.json.

{{page}}
## 9. Runtime and interpretation

We timed the same four pairs in every held-out group for all six methods, with three repetitions and randomized method order per group. Scoring the complete group beforehand warmed the method. Timing includes preprocessing and per-call API overhead and excludes generation, plotting, and witness reconstruction. The 28-vertex reference length is fixed. Candidates vary from 19 to 34 vertices by condition.

| Method | Implementation | Regime medians (ms) | Strong mixed median [IQR] (ms) |
| --- | --- | --- | --- |
| Deletion only | Python/NumPy | 0.9141–1.5173 | 1.1641 [1.1447, 1.1882] |
| Insertion only | Python/NumPy | 2.3196–5.7058 | 2.3196 [2.2743, 2.3708] |
| Combined | Python/NumPy | 2.1092–2.9049 | 2.4958 [2.4273, 2.5173] |
| Discrete Fréchet | Rust/PyO3 | 0.0077–0.0134 | 0.0101 [0.0099, 0.0102] |
| EDR | Rust/PyO3 | 0.0102–0.0177 | 0.0134 [0.0132, 0.0136] |
| LCSS | Rust/PyO3 | 0.0031–0.0050 | 0.0038 [0.0038, 0.0039] |

In strong mixed corruption, the combined median was about 2.50 ms versus 0.0134 ms for EDR and 0.0038 ms for LCSS. These ratios compare the Python/NumPy implementations with compiled Rust/PyO3, including their different loop overheads and allocations. They do not isolate an algorithmic speed advantage.

| Condition | Methods tied for highest top-1 | Top-1 |
| --- | --- | --- |
| outlier mild | Combined | 1.000 |
| outlier strong | Combined | 1.000 |
| missing mild | Combined, EDR, LCSS | 1.000 |
| missing strong | Combined | 1.000 |
| mixed mild | Combined, EDR, LCSS | 1.000 |
| mixed strong | Combined | 1.000 |

Ordinary discrete Fréchet must align every vertex, so distant samples can dominate its score. With only missing samples, monotone matching can reuse vertices and preserve route identity. Deletion-only cannot fill a gap without a nearby retained sample. Insertion-only cannot bypass an outlier outside the tolerance, so tied infeasible scores contribute chance-level ranking credit.

EDR and LCSS can skip observations in ordered sequence alignment. Combined editing also tolerates those errors and returns an explicit geometric repair. Its ability to repair curves does not imply better rankings.

{{page}}
## 10. Limitations, reproduction, and references

The experiment uses synthetic samples, four candidates per query, and one family of near-neighbor route shapes. Noise is isotropic and deletions are uniform over interior vertices. Real GPS traces can have long gaps, correlated error, speed changes, and repeated traversals. Varying outlier count and displacement together makes the outlier strength effect a joint intervention. Tolerance selection may behave differently on real data or with larger candidate pools.

The AUC estimates describe within-group discrimination. They are not pooled pairwise AUC across unrelated groups. Group resampling accounts for dependence among queries in a group, but the intervals omit calibration variation and are not simultaneous. Runtime comparisons describe these library versions and one ARM64 host. The core suite measures traced allocation, which differs from resident process memory.

**Reproduction.** Install the repository dependencies with the all extra and install traj-dist-rs==1.0.0rc6. From the repository root, run the modules below. Use an empty output directory to preserve the supplied run.

```sh
python -m frechet_edit.experiments.related_work --output experiments/new-ranking
python -m frechet_edit.experiments.related_work_figures --output experiments/new-ranking
```

Raw scores, calibration results, and timings are in experiments/related-work. The archived core measurements are in experiments/evaluation. The new runner does not invoke the core suite. Runtime environment: Python 3.13.5, NumPy 2.5.5, traj-dist-rs 1.0.0rc6, macOS-14.3-arm64-arm-64bit-Mach-O.

**References**

[1] Fox, E., A. Nayyeri, J. J. Perry, and B. Raichel. 2024. [Fréchet Edit Distance](https://doi.org/10.4230/LIPIcs.SoCG.2024.58). Proceedings of the 40th International Symposium on Computational Geometry. See Section 5 of the full version.

[2] Chen, L., M. T. Özsu, and V. Oria. 2005. [Robust and Fast Similarity Search for Moving Object Trajectories](https://cs.uwaterloo.ca/~tozsu/publications/spatial/sigmod05-leichen.pdf). Proceedings of ACM SIGMOD, 491–502.

[3] Vlachos, M., G. Kollios, and D. Gunopulos. 2002. [Discovering Similar Multidimensional Trajectories](https://doi.org/10.1109/ICDE.2002.994784). Proceedings of IEEE ICDE, 673–684.

[4] [traj-dist-rs](https://github.com/Davidham3/traj-dist-rs). Rust trajectory-distance library with Python bindings. Version 1.0.0rc6.
