# Experiment context

This project implements the three strong discrete Fréchet edit-distance variants from [Fox et al. (2024), Section 5](https://arxiv.org/html/2403.12878#S5). It compares deletion-only, insertion-only, and combined editing of one curve against a fixed reference and a distance threshold. Each feasible method can return an edit sequence and a reconstructed curve whose ordinary discrete Fréchet distance is independently checked.

## Start here

- [Final academic report (PDF)](experiments/related-work/Frechet_Edit_Distance_Final_Report.pdf) and [editable Word report](experiments/related-work/Frechet_Edit_Distance_Final_Report.docx)
- [Final report in Markdown](experiments/related-work/REPORT.md)
- [Core evaluation and data index](experiments/evaluation/REPORT.md)
- [Held-out ranking metrics with bootstrap intervals](experiments/related-work/metrics.csv), [paired differences](experiments/related-work/paired-differences.csv), and [implementation timings](experiments/related-work/timing-summary.csv)

## What was tested

| Experiment | Design | Main result |
| --- | --- | --- |
| Correctness | Known cases, independent exhaustive edit search on tiny inputs, a geometric oracle on 120 positive-threshold pairs, and exhaustive enclosing-circle checks on 100 point sets | The current code tracks whether the alignment ends on the original vertex before reuse and keeps the enclosing circle's boundary constraints. Feasible corruption-study witnesses were independently checked. |
| Scalability | Three methods, larger curve length 25–800, ratios near 1:4, 1:1, and 4:1 | Observed slopes against predicted work were 0.89–1.02. At 800 × 800, combined editing took about 7% longer than insertion-only. These fits describe the tested range. |
| Direct scan vs. monotonic queue | Same insertion-based DP and preprocessing, with only the range-minimum step changed | On 400-vertex curves with wide windows, the queue was 8.53–9.37× faster in the DP phase and 2.24–2.26× faster including preprocessing. Counts agreed on all measured pairs. |
| Repair under corruption | Five synthetic shape families, three corruption types, 20 seeds per condition, and multiple thresholds | Combined editing was the only feasible repair in 134 of 660 pair-threshold observations and improved a finite restricted optimum in two. |
| Related-work ranking | All three edit variants plus ordinary discrete Fréchet, EDR, and LCSS. Forty held-out route groups per condition across mild and strong outlier, missing, and mixed corruption. Separate calibration groups selected tolerances. | Combined editing, EDR, and LCSS all reached at least 0.996 mean group ROC-AUC. Group-bootstrap intervals showed no clear ranking advantage for combined editing. EDR and LCSS were much faster in the tested Rust library than combined editing in Python/NumPy. |

## Evidence and interpretation

- **Core evidence** is under [experiments/evaluation](experiments/evaluation). The raw datasets are `scalability.csv`, `ablation.csv`, and `situations.csv`. Summary CSVs and PDF/PNG figures accompany them. The initial corrected ranking pilot is stored as `retrieval.csv` and `retrieval-summary.csv` for provenance.
- **Final related-work evidence** is under [experiments/related-work](experiments/related-work). It includes calibration scores, 23,040 held-out pair scores, 4,320 timing batches, group-bootstrap intervals, and the exact coordinates and scores for plotted disagreements. This six-condition comparison supersedes the pilot for conclusions about ranking.
- **Earlier run** with 6,000 trials predates the correctness fixes. Its published summaries are available in [Git history](https://github.com/MekaSid/FrechetDistanceImplentation/tree/2c3377d/experiments/results/report).
- **Scope.** Inputs are synthetic and planar. The ranking study measures discrimination among four candidates per query. Runtime results compare concrete implementations in different languages. Fréchet editing also returns feasible repairs, which the baseline ranking calls do not return.
- **Presentation.** The report figures show verified repairs and final measurements. The static walkthrough in `dist/` illustrates the earlier recurrence.

## Reproduce

From the repository root, use fresh output directories to preserve the published data. The installed Rust binding version for the related-work experiment was 1.0.0rc6.

```sh
python -m pip install -e '.[all]'
python -m pytest -q
python -m frechet_edit.experiments.evaluation all --output experiments/reproduction-core
python -m frechet_edit.experiments.evaluation_report --output experiments/reproduction-core

python -m pip install 'traj-dist-rs==1.0.0rc6'
python -m frechet_edit.experiments.related_work --output experiments/reproduction-ranking
python -m frechet_edit.experiments.related_work_figures --output experiments/reproduction-ranking
```

The report source generator, `python -m frechet_edit.experiments.related_work_report`, consolidates the published directories. Machine-dependent timings can differ on a rerun.
