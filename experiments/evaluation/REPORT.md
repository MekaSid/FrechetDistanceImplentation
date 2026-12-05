# Fréchet edit distance experimental evaluation

Combined editing was the only feasible repair in 134 of 660 pair-threshold observations and improved a finite restricted optimum in 2. At 800 × 800, its median time was 1.07× insertion-only time. The expanded study measures scalability, isolates the effect of the monotonic queue, and tests how geometry and threshold influence repairs.

The primary comparison uses deletion-only, insertion-only, and combined editing on paired planar inputs. Each method minimizes the number of permitted edits at a fixed strong discrete Fréchet threshold. This run uses the corrected prefix DP and enclosing-circle algorithm. The earlier 6,000-trial benchmark and the interrupted expansion are excluded. Earlier focused figures document teaching examples, and their timings predate the enclosing-circle correction.

## Correctness and guarantees

The DP uses a separate state for an alignment ending on the current original vertex. Only that state permits a vertical reuse of the vertex. Insertions use a minimum enclosing ball to test whether one arbitrary planar point can span a contiguous reference interval. Deletion and insertion are restrictions of the combined feasible set, so combined editing cannot cost more than either restricted method. Increasing δ can only expand feasibility, so minimum edit counts cannot increase. Combined editing always admits deleting all editable vertices and inserting the reference vertices.

Let F(i,j) denote the best cost for prefixes of lengths i and j. Let K(i,j) denote the best cost if the final match uses original vertex j. When the last pair is within δ, K is the minimum of F(i−1,j−1), F(i,j−1), and K(i−1,j). These are a diagonal match, a horizontal match, and vertical reuse, respectively. Otherwise K is infinite. F takes the minimum of K and the allowed edit transitions. Deletion adds one to F(i,j−1). Insertion adds one to the minimum of F(k,j) over admissible suffixes π[k+1…i]. The earliest admissible start moves monotonically, so each queue entry is added and removed at most once per column.

The original enclosing-circle routine could replace a constrained boundary circle with an unconstrained three-point circle that excluded earlier points. The revised algorithm retains both boundary points and finds the tightest center constraint on their perpendicular bisector. A separate test compares its radius and containment against exhaustive support-center enumeration for 100 point sets. Floating-point tolerances still apply near equality.

The test suite includes exhaustive checks at δ = 0, deletion-subsequence enumeration, and a positive-δ geometric oracle on 120 tiny randomized pairs. The oracle independently enumerates single-point centers, pair midpoints, and triple circumcenters. A minimum enclosing circle has at most three supporting points, so these candidates include a valid representative for every feasible inserted block on these small inputs. It enumerates edit sequences and checks monotone reachability independently of the edit recurrence. This is a geometric reduction, not a coordinate-grid search. Every feasible repair in the corruption study was reconstructed and checked with ordinary discrete Fréchet distance, including edit-count verification. All timed queue/scan pairs returned equal counts.

## 1. How does runtime scale?

**Hypothesis.** Deletion time follows O(mn). The insertion-based methods have expected O(m² + mn) time in this implementation, with μ preprocessing contributing the m² term. DP storage grows with mn.

**Design.** Normalized noisy random-walk pairs, δ = 0.15, ratios near 1:4, 1:1 and 4:1. Sizes 25–800 refer to the larger length. Ten seeds through 200, five at 400, three at 800. Three wall-clock repetitions following a warmup per seed and stage. Total runtime adds separately timed preprocessing and DP (for deletion, the full call is the DP proxy). Input generation, memory tracing, and plotting are outside timing. Runtime whiskers show seed-median IQR. Memory is a separate traced call on seed 1000 per configuration. We capped the repeated sweep at 800 because tracing the largest insertion-based configurations dominated elapsed experiment time. Extending both dimensions to 1600 would quadruple the DP grid and could substantially increase preprocessing time.

| m:n | Method | Total ms at 800 | μ ms at 800 | Traced KiB |
| --- | --- | --- | --- | --- |
| 1:4 | Deletion only | 280.7 | 0.0 | 3780 |
| 1:4 | Insertion only | 484.4 | 148.7 | 5036 |
| 1:4 | Combined | 513.7 | 148.7 | 5040 |
| 1:1 | Deletion only | 1116.6 | 0.0 | 15044 |
| 1:1 | Insertion only | 2905.2 | 1565.5 | 20061 |
| 1:1 | Combined | 3100.8 | 1565.5 | 20065 |
| 4:1 | Deletion only | 282.8 | 0.0 | 3776 |
| 4:1 | Insertion only | 1946.8 | 1607.7 | 5043 |
| 4:1 | Combined | 2033.0 | 1607.7 | 5043 |

| m:n | Method | Slope vs theoretical work |
| --- | --- | --- |
| 1:4 | Deletion only | 1.01 |
| 1:4 | Insertion only | 1.02 |
| 1:4 | Combined | 1.02 |
| 1:1 | Deletion only | 1.01 |
| 1:1 | Insertion only | 0.92 |
| 1:1 | Combined | 0.92 |
| 4:1 | Deletion only | 1.01 |
| 4:1 | Insertion only | 0.89 |
| 4:1 | Combined | 0.89 |

Slopes fit log median time versus log predicted work over sizes 100, 200, 400, and 800. A slope near 1 is consistent with proportional work. In particular, four points on fixed-ratio paths cannot independently identify m² and mn. Random-walk geometry and μ-window lengths also change with size. This is a scaling check on the measured range, not an asymptotic proof. Peak traced allocation excludes untraced process memory and reflects one input per configuration.

The fitted slopes range from 0.89 to 1.02. At 800 × 800, combined editing took 1.07× insertion-only time and 2.78× deletion-only time. Exchanging the long reference for the short reference at the same grid area reduced median μ time by a factor of 10.8. That swap directly probes the asymmetry between reference-only preprocessing and grid work.

[Runtime](runtime.pdf) · [Memory](memory.pdf) · [Per-size summaries](scalability-summary.csv)

## 2. When does a monotonic queue pay off?

**Hypothesis.** The queue should win as admissible insertion windows widen. Its bookkeeping can be comparable to scanning when windows are short.

**Design.** Balanced smooth pairs with sizes 25–400. δ = 0.04 and 0.8 create different window widths. Both variants share the same preprocessing output, DP, and allocations. Only range-minimum selection changes. Direct scanning explicitly visits each predecessor. Each seed has three measurements after warmup, with alternating execution order. Five seeds through 200 and two at 400.

| δ | Method | First size with Q1 > 1 | Mean window at 400 | DP speedup at 400 | Total speedup at 400 |
| --- | --- | --- | --- | --- | --- |
| 0.04 | Insertion only | 25 | 15.8 | 1.73× | 1.46× |
| 0.04 | Combined | 50 | 15.8 | 1.71× | 1.46× |
| 0.8 | Insertion only | 25 | 200.5 | 9.37× | 2.26× |
| 0.8 | Combined | 25 | 200.5 | 8.53× | 2.24× |

Speedup is scan divided by queue time. The first win column gives the earliest *sampled* size whose lower quartile of seed-level ratios exceeds 1. It is a descriptive crossover criterion, especially with two seeds at 400. Shared preprocessing can dilute the DP speedup in total time. The comparison measures these Python implementations and does not predict a crossover for a compiled direct minimum.

At 25 vertices with narrow windows, the DP speedups were 0.99–1.05×. At 400 vertices with wide windows, the queue was 8.53–9.37× faster in the DP phase and 2.24–2.26× faster including preprocessing.

[Speedup plot](queue-speedup.pdf) · [Paired summary](ablation-summary.csv)

## 3. Which corruptions and geometries need each edit model?

**Hypothesis.** Distant outliers should force deletion. Missing samples should require insertion when retained vertices cannot cover a reference interval. Large thresholds can absorb sampling gaps and eventually outliers.

**Design.** Five shape families, each with 80 reference vertices, independently perturbed and normalized by the larger bounding-box span. Remove ten random interior vertices for missing cases. For outlier cases, insert five vertices at random gaps at radius 1.5 from the reference bounding-box center. Mixed cases combine both. Test δ = 0.02 and 0.08 across all shapes and corruptions, plus three additional thresholds on mixed zigzags. Twenty seeds per condition, reused across thresholds for paired comparisons. Timing is one count-only call per instance. Memory is one separate trace per condition and method. Insertion and deletion counts refer to the selected optimum witness and can depend on tie-breaking.

| Corruption | δ | Pairs | Deletion feasible | Insertion feasible | Combined feasible | Combined alone feasible | Finite strict gain |
| --- | --- | --- | --- | --- | --- | --- | --- |
| outliers | 0.02 | 100 | 100 | 0 | 100 | 0 | 0 |
| outliers | 0.08 | 100 | 100 | 0 | 100 | 0 | 0 |
| missing | 0.02 | 100 | 0 | 100 | 100 | 0 | 0 |
| missing | 0.08 | 100 | 85 | 100 | 100 | 0 | 0 |
| mixed | 0.02 | 100 | 0 | 0 | 100 | 100 | 0 |
| mixed | 0.08 | 100 | 85 | 0 | 100 | 15 | 2 |
| mixed | 0.04 | 20 | 1 | 0 | 20 | 19 | 0 |
| mixed | 0.16 | 20 | 20 | 0 | 20 | 0 | 0 |
| mixed | 1.4 | 20 | 20 | 6 | 20 | 0 | 0 |

A finite strict gain means combined editing requires fewer edits than the best feasible restricted result. The combined-alone column counts feasibility gains. Keeping these quantities separate avoids conflating an infeasible baseline with a finite cost reduction.

Combined editing was the only feasible method in 134/660 scored pair-threshold observations, and beat a finite restricted result in 2/660. On the mixed cases across the two common thresholds, it was the only feasible method in 115/200 observations. These fractions describe the selected conditions and count a pair again when evaluated at another threshold.

| Shape, missing-only at δ=0.02 | Deletion feasible | Median insertion-only edits |
| --- | --- | --- |
| smooth | 0/20 | 6.0 |
| turn | 0/20 | 6.0 |
| zigzag | 0/20 | 9.0 |
| loop | 0/20 | 9.5 |
| random_walk | 0/20 | 9.0 |

The missing-only comparison holds the number of removed vertices fixed and varies the generator. The resulting feasibility differences reflect geometry and sampling together. We use the same pair across thresholds, and the report script checks that each method's count is nonincreasing. Median edits computed only among feasible pairs can mix different subsets at different thresholds.

| Verified example | Shape | δ | Delete | Insert | Combined |
| --- | --- | --- | --- | --- | --- |
| missing no edits | smooth | 0.08 | 0 | 0 | 0 |
| combined only | smooth | 0.02 | Infeasible | Infeasible | 11 |
| strict finite gain | random_walk | 0.08 | 7 | Infeasible | 6 |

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

## 4. Secondary trajectory-ranking comparison

**Question and hypothesis.** Do the edit models distinguish related routes despite mixed corruption? The combined score should be less sensitive to outliers than ordinary discrete Fréchet and less prone to infeasible ties than the restricted edit models.

**Design.** Each partition independently generates 12 groups of three normalized random-walk routes. Within each group, match three queries to three noisy, mixed-corruption candidates after downsampling. The matching underlying route gives 36 positives and 72 negatives per partition. For each thresholded method, select the tolerance that maximizes calibration ROC-AUC from 0.025, 0.05, 0.10, and 0.20. Evaluate that choice on separate held-out trajectories. Edit scores are divided by the larger curve length and infeasible scores tie at infinity. Ranking compares ordering within each method. AUC awards half credit for a tie. EDR, LCSS, and ordinary discrete Fréchet use [traj-dist-rs](https://github.com/Davidham3/traj-dist-rs), version 1.0.0rc6.

| Method | Selected tolerance | Calibration AUC | Held-out AUC |
| --- | --- | --- | --- |
| Ordinary discrete Fréchet | — | 0.526 | 0.513 |
| EDR | 0.025 | 1.000 | 1.000 |
| LCSS | 0.025 | 1.000 | 1.000 |
| Deletion only | 0.2 | 0.916 | 0.986 |
| Insertion only | 0.2 | 0.528 | 0.528 |
| Combined | 0.025 | 1.000 | 0.999 |

The scores describe this small synthetic task with one corruption regime and shared queries. The test pairs within a group are correlated, so the AUC differences do not establish significance or general performance on real trajectories.

[Ranking scores](retrieval.csv) · [Ranking summary](retrieval-summary.csv)


## Reproduction

```sh
python -m pip install -e '.[all]'
python -m pytest -q
python -m frechet_edit.experiments.evaluation all --output experiments/reproduction
python -m frechet_edit.experiments.evaluation_report --output experiments/reproduction
```

Run from the repository root and use a fresh output directory. For the secondary comparison, install `traj-dist-rs==1.0.0rc6` and run `python -m frechet_edit.experiments.retrieval --output experiments/reproduction` before running the report generator. Raw measurements are in scalability.csv, ablation.csv, and situations.csv, with seed, threshold, input size, and method identifiers. exhibits.json records exact plotted coordinates and operations. Environment: macOS-14.3-arm64-arm-64bit-Mach-O, Python 3.13.5, NumPy 2.5.5. The current focused website remains a separate teaching artifact.

Reference: [Fox et al., Fréchet Edit Distance, §5](https://arxiv.org/html/2403.12878#S5).
