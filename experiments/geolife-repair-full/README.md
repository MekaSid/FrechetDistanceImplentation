# Full eligible GeoLife repair comparison

This run includes every GeoLife 1.3 track that meets the eligibility rules
in the [GeoLife repair protocol](../geolife-repair/README.md). The archive
contained 696 eligible recorded tracks from 57 participants. The benchmark
preserves the original 80-fix representation, the same three injected
corruption types, and the 15 m and 35 m thresholds. A recorded route is the
reference and the observed route is produced by injecting controlled errors.

All exact and EDR-guided modes see the same inputs. This yields 4,176
route-and-condition observations per edit mode and 12,528 comparisons between
an exact solver and its matching EDR-guided mode. The all-eligible sample
includes multiple tracks for some participants, so these counts describe
benchmark coverage. They are not counts of independent participants.
The earlier one-track-per-participant benchmark is available separately.

Run with the [official GeoLife 1.3 archive](https://www.microsoft.com/en-us/download/details.aspx?id=52367).

```sh
python -m frechet_edit.experiments.geolife_repair --archive tmp/geolife.zip \
  --all-eligible --output experiments/geolife-repair-full
```

- [Summary by corruption and edit mode](summary.csv)
- [Case-level results](cases.csv)

## Findings

| Corruption | Combined repairs verified, both methods | Median extra EDR-guided edits | EDR-guided repairs matching the exact optimum |
|---|---:|---:|---:|
| Outliers | 1,392/1,392 | 0 | 1,392 |
| Missing points | 1,392/1,392 | 3 | 245 |
| Mixed | 1,392/1,392 | 3 | 245 |

With only insertion allowed, the two methods repaired all missing-only cases
and neither repaired any case containing an outlier. With only deletion
allowed, both repaired all outlier-only cases. For each of the missing and
mixed conditions, the exact deletion solver repaired 62 cases, while the
EDR-guided heuristic repaired 60.

Median validated combined repair time on mixed cases was 35.3 ms for the
exact solver and 18.5 ms for EDR-guided repair on this host. The expanded run
reproduced the earlier one-track-per-participant finding: with combined
editing, the exact solver saved edits in the missing and mixed conditions,
while both methods met the leash threshold in every tested case. The test
uses real reference traces with deliberately injected corruption.
