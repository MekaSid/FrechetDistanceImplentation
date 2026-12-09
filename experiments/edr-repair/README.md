# EDR-guided curve repair

This experiment compares an alignment-based repair heuristic with the exact discrete
Fréchet edit solvers on the same repair task. The baseline finds a one-to-one
ordered alignment using Euclidean matches within the Fréchet leash length.
It penalizes alignment gaps by one. It drops unmatched observations in modes
allowing deletion, and copies unmatched reference points in modes allowing
insertion. Gaps for prohibited edits leave observations unchanged or skip
reference points. A substitution is available in combined mode and costs two,
since it replaces one observation with one inserted reference point. Diagonal
steps win ties. The original EDR score uses a unit substitution cost. The
restricted alignment and conversion to a repaired curve are project adaptations.
A failed proposal can occur even when the exact solver finds a feasible repair.

Run from the repository root with the project's Python environment active.

```sh
python -m frechet_edit.experiments.edr_repair
```

The script regenerates all curve pairs listed in the saved repair study.
It includes five shapes, three corruption types, twenty original seeds per
condition, the common thresholds of 0.02 and 0.08, and the three extra mixed
zigzag thresholds. This gives 660 curve-pair-and-threshold cases, each tested
in all three edit modes.
Exact feasibility and edit counts come from the saved core experiment. The
script recomputes ordinary discrete Fréchet distance on each nonempty proposed
repair and specifically checks that successful proposals agree with the saved
feasibility and never beat the exact minimum.

- [Case-level results](cases.csv)
- [Summary by corruption and edit mode](summary.csv)

## Findings

| Corruption | Edit mode | Exact feasible | Verified EDR repairs | EDR repairs matching optimum | Median extra edits when verified |
|---|---|---:|---:|---:|---:|
| Outlier | Deletion | 200/200 | 200 | 200 | 0 |
| Outlier | Insertion | 0/200 | 0 | 0 | — |
| Outlier | Both | 200/200 | 200 | 200 | 0 |
| Missing | Deletion | 85/200 | 82 | 82 | 0 |
| Missing | Insertion | 200/200 | 200 | 19 | 5 |
| Missing | Both | 200/200 | 200 | 19 | 5 |
| Mixed | Deletion | 126/260 | 122 | 106 | 0 |
| Mixed | Insertion | 6/260 | 6 | 0 | 7.5 |
| Mixed | Both | 260/260 | 260 | 19 | 7.5 |

Combined editing met the threshold on every case with either method. The
difference was edit count, especially with missing points. The EDR heuristic
copies reference vertices from a one-to-one alignment. The exact solver can
use one inserted vertex to cover several nearby reference vertices. The
deletion-only heuristic also missed seven feasible repairs across the missing
and mixed conditions.

These are paired observations on synthetic curves. The same curve pair occurs
at both thresholds. Timing separates proposal construction and Fréchet
validation. The saved core experiment timed exact edit-count computation, so
those historical measurements do not provide an end-to-end speed comparison.

[Original EDR reference](https://doi.org/10.1145/1066157.1066213)
