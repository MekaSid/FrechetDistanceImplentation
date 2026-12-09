# Discrete Fréchet Edit Distance

An implementation of the three **strong discrete Fréchet edit-distance** algorithms from Fox, Nayyeri, Perry, and Raichel, *Fréchet Edit Distance* (SoCG 2024), together with an interactive presentation website.

The ordered reference curve `pi` is fixed. Only `sigma` may be edited. The goal is the minimum number of permitted vertex edits that produces a curve `sigma_prime` satisfying

```text
ordinary_discrete_frechet(pi, sigma_prime) <= delta.
```

This is not continuous Fréchet distance, weak Fréchet distance, or string edit distance.

## Included algorithms

| Public function | Allowed edits to `sigma` | Implemented running time |
|---|---|---:|
| `deletions_only` | delete existing vertices | O(mn) |
| `insertions_only` | insert arbitrary 2D vertices | O(m² + mn) expected |
| `insertions_and_deletions` | both | O(m² + mn) expected |
| `ordinary_discrete_frechet` | none; verifier/baseline | O(mn) |

The insertion algorithms compute the paper's monotone `mu(i)` preprocessing with randomized incremental 2D minimum enclosing balls, then evaluate each DP column with a monotonic minimum queue. Inserted points are not restricted to existing vertices or midpoints.

The implementation follows Sections 5.1, 5.2, and 5.3 of the full paper, corresponding to Theorems 17, 20, and 21 (Theorems 9, 10, and 11 in the conference version).

## Install

Python 3.11 or newer is required.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
```

## Python API

```python
from frechet_edit import (
    ordinary_discrete_frechet,
    deletions_only,
    insertions_only,
    insertions_and_deletions,
)

pi = [(0, 0), (1, 0), (2, 0)]
sigma = [(0, 0), (99, 0), (2, 0)]
delta = 0.0

print(ordinary_discrete_frechet(pi, sigma))
print(deletions_only(pi, sigma, delta).min_edits)           # inf
print(insertions_only(pi, sigma, delta).min_edits)           # inf
print(insertions_and_deletions(pi, sigma, delta).min_edits)  # 2
```

Every edit method returns an `EditResult` with:

- `min_edits`: an integer or `math.inf`;
- `feasible`: whether the restricted edit type has a solution;
- `method`: the method name;
- `mu`: insertion preprocessing values for insertion-based methods;
- `dp_table`: included only with `return_table=True`.

All three algorithms support `return_witness=True` and independently verify the edited curve with ordinary discrete Fréchet distance. Infeasible results have no edited curve.

## Command line

Compare all methods on a built-in example:

```bash
python -m frechet_edit --example repair-both
```

Supply curves as semicolon-separated points:

```bash
python -m frechet_edit \
  --pi '0,0;1,0;2,0' \
  --sigma '0,0;99,0;2,0' \
  --delta 0
```

Add `--witness` to include verified edited curves and operations for feasible methods.

## Interactive presentation website

The complete static site lives in `dist/`. Run it locally with:

```bash
python3 -m http.server 4173 --directory dist
```

Then open [http://localhost:4173](http://localhost:4173). The site includes:

- draggable curves and click-to-add vertices;
- teaching presets for deletion, insertion, combined repair, and the zero-edit case;
- a live threshold slider and all three edit counts;
- a state-by-state walkthrough that reveals cells in column-major order;
- live curve-pair, leash, and insertion-ball highlights;
- transition candidates with the winning recurrence value highlighted;
- a minimum-enclosing-ball explanation;
- a five-minute presentation talk track.

The browser demo illustrates the earlier recurrence. Use the final report figures for verified repairs and the current Python implementation for quantitative results.

## Experimental evaluation

Start with the [experiment context](EXPERIMENT_CONTEXT.md), the [full GeoLife repair benchmark](experiments/geolife-repair-full/README.md), and the [recorded-route scaling, threshold, and retrieval results](experiments/geolife-evaluation/README.md). The [academic report (PDF)](experiments/related-work/Frechet_Edit_Distance_Final_Report.pdf) and [editable Word report](experiments/related-work/Frechet_Edit_Distance_Final_Report.docx) cover the earlier synthetic evaluation.

The [core evaluation](experiments/evaluation/REPORT.md) covers correctness, scalability through 800 vertices at three length ratios, the monotonic queue versus a matched direct scan, and repairs across five synthetic shape families. The [final related-work study](experiments/related-work/REPORT.md) compares six methods across three corruption types at two strengths, with 40 held-out route groups per condition. Both directories include measured CSVs and figures.

Reproduction commands and an explanation of which measurements support the final conclusions are in the [experiment context](EXPERIMENT_CONTEXT.md).

The `quick.json` configuration is a pipeline check, not evidence for the final report. Preserve the generated metadata alongside any numbers or figures used in the report.

## Tests

```bash
pytest
```

The suite covers the six concrete examples from the project brief, boundary equality, repeated points, input validation, brute-force deletion subsequences, optimized-vs-reference insertion DPs, optimized-vs-reference `mu`, edit-count invariants, threshold monotonicity, deletion-witness verification, seeded data generation, experiment configuration validation, benchmark output, and analysis artifacts.

The slow reference implementations are available as:

```python
from frechet_edit.insertion import insertions_only_reference
from frechet_edit.combined import insertions_and_deletions_reference
```

They use an O(m) range minimum inside DP cells and exist only as correctness oracles. Do not use them for performance claims.

## Scope and limitations

- Curves must be nonempty and currently contain finite 2D Euclidean points.
- `delta` must be finite and nonnegative. The paper assumes positive `delta`; zero is supported for tests.
- Only `sigma` is editable. Insertions and deletions cost one each; substitutions are not allowed.
- The Python insertion preprocessing is O(m²) expected time in 2D. DP storage is O(mn).
- Use the expanded evaluation's measured range and recorded environment when interpreting benchmark results.

## References

- Emily Fox, Amir Nayyeri, Jonathan James Perry, and Benjamin Raichel. “Fréchet Edit Distance.” *40th International Symposium on Computational Geometry (SoCG 2024)*. DOI: [10.4230/LIPIcs.SoCG.2024.58](https://doi.org/10.4230/LIPIcs.SoCG.2024.58)
- Full version: [arXiv:2403.12878](https://arxiv.org/abs/2403.12878)

