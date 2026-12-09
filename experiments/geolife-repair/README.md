# GeoLife repair comparison

The references are recorded tracks from Microsoft Research's GeoLife 1.3
dataset. The fixed-seed sample uses one eligible track per participant and
all 57 participants with an eligible track. Eligible tracks contain at least 80 fixes, travel 0.8–6 km,
have no step longer than 150 m, and have strictly increasing timestamps
with gaps of at most 120 seconds. Each reference retains 80 distinct recorded
fixes selected at approximately equal distances along the track. Latitude
and longitude are projected to local planar meters. The output tables
contain aggregate results and anonymous route numbers.

Each track yields three observed curves. The outlier condition inserts five
distant points. The missing condition removes a five-fix block and five
other interior fixes. The mixed condition applies both. These errors are
injected on recorded route shapes. The original GPS trace serves as the
reference and may itself contain unlabelled measurement error.

All three exact solvers and all three EDR-guided modes receive the same
observations, using thresholds of 15 and 35 meters. This gives 342 paired
route-and-condition observations per edit mode. Each exact feasible output
is reconstructed and checked by the solver. Each EDR proposal is checked
with ordinary discrete Fréchet distance. Blank exact edit counts mean
infeasibility. Blank EDR excess counts mean the proposal failed validation.

The measured elapsed time includes repair construction and validation for
both implementations. Exact infeasible cases finish without a witness.
The timing describes these implementations on this host. Routes are
repeated across thresholds and corruption conditions, so observations
within a route should be treated as paired.

## Reproduction

Download the [GeoLife 1.3 archive from Microsoft](https://www.microsoft.com/en-us/download/details.aspx?id=52367).
The archive used here has SHA-256
`1107c5ac064d0a23c8d021a8736a77e53abc75b227062e6260342c6a8d86bdb6`.
Run from the repository root using the project's Python environment.

```sh
python -m frechet_edit.experiments.geolife_repair --archive tmp/geolife.zip
```

- [Case-level results](cases.csv)
- [Summary by corruption and edit mode](summary.csv)

Dataset credit is due to the [Microsoft Research GeoLife project](https://www.microsoft.com/en-us/research/project/geolife-building-social-networks-using-human-location-history/tools/)
and the [associated GeoLife publications](https://www.microsoft.com/en-us/download/details.aspx?id=52367).

## Findings

| Corruption | Edit mode | Exact feasible | Verified EDR repairs | EDR repairs matching optimum | Median extra EDR edits |
|---|---|---:|---:|---:|---:|
| Outliers | Deletion | 114/114 | 114 | 114 | 0 |
| Outliers | Insertion | 0/114 | 0 | 0 | — |
| Outliers | Both | 114/114 | 114 | 114 | 0 |
| Missing | Deletion | 3/114 | 3 | 3 | 0 |
| Missing | Insertion | 114/114 | 114 | 23 | 3 |
| Missing | Both | 114/114 | 114 | 23 | 3 |
| Mixed | Deletion | 3/114 | 3 | 3 | 0 |
| Mixed | Insertion | 0/114 | 0 | 0 | — |
| Mixed | Both | 114/114 | 114 | 23 | 3 |

The combined EDR-guided heuristic passed all 342 cases. As on the synthetic
curves, the exact solver tied on outliers and reduced median edit counts
when points were missing. The measured median reduction was three edits
on these recorded routes, versus five for missing and 7.5 for mixed in
the original synthetic benchmark. The GeoLife comparison uses different
sampling, corruption, and threshold settings, so the size of that change
cannot be attributed to real route geometry alone. For mixed combined repair
the median elapsed time was 35.6 ms for exact repair and 18.9 ms for
EDR-guided repair, including the Fréchet check in both.
