# Evaluation on recorded GeoLife routes

This benchmark adds scaling, queue ablation, threshold sensitivity, and
route retrieval to the [full recorded-route repair comparison](../geolife-repair-full/README.md).
All reference geometries are GPS tracks from the official GeoLife 1.3
archive. Corruption is injected after sampling recorded fixes, using the
[repair protocol](../geolife-repair/README.md). These experiments do not
measure performance on naturally occurring GPS errors.

- **Scaling and queue ablation.** Eight dense tracks from distinct participants,
  sampled at 25, 50, 100, and 200 reference vertices. Each receives mixed
  corruption and is tested at 35 m and 150 m. The reference and observed
  curves are identical across methods within a case. The insertion and
  combined solvers share preprocessing when comparing the queue and scan
  implementations. Reported total time includes preprocessing and
  edit-count computation. The scan timing is a DP-only ablation.
- **Leash sensitivity.** One 80-point track per eligible participant,
  with mixed corruption and thresholds from 5 to 100 m. The script checks
  that an optimum never rises when the leash is relaxed.
- **Retrieval.** One 80-point track per eligible participant. For each
  corrupted query, rank its source route against five others chosen for
  similar endpoint displacement after translating each route to its
  origin. All methods receive the same candidates and use 35 m where a
  tolerance is needed. Report query-mean AUC and tie-aware top-1 accuracy.
  Bootstrap intervals resample queries and are conditional on the shared
  candidate pool. The Rust/Python timing difference is an implementation
  comparison. This is a shape-retrieval test with injected corruption.

Run from the repository root. The experiment uses NumPy, Matplotlib, and
traj-dist-rs.

```sh
python -m frechet_edit.experiments.geolife_evaluation --archive tmp/geolife.zip
```

- [Scaling and queue summary](scaling-summary.csv)
- [Leash sensitivity summary](threshold-summary.csv)
- [Retrieval summary](retrieval-summary.csv)
- [Scaling and threshold figure](scaling-and-threshold.pdf)

## Findings

At 35 m, the median combined solver time rose from 2.5 ms at 25 points to
147.3 ms at 200. At 200 points and 150 m, the monotonic queue speedup over
scan was about 2× for the DP phase for both insertion and combined editing.
Every paired queue and scan returned the same edit count.

The combined solver repaired all 57 mixed-corruption tracks at every leash
tested. Its median optimum declined from 15 edits at 5 m to five edits at
100 m. Deletion-only repaired none of these tracks at 5 m and 30 at 100 m.
Insertion-only was infeasible throughout this mixed-corruption sweep.

Combined editing, EDR, and LCSS each achieved AUC 0.9965 and top-1 accuracy
0.9825 under every tested corruption type. Ordinary discrete Fréchet
achieved the same scores on missing-only trials and AUC 0.5860 and top-1
0.2456 on mixed and outlier-only trials. These are comparisons on the
same 57 source routes, with a shared candidate pool and controlled errors.

## Repeated scaling confirmation

The confirmation selects eight participants with tracks containing at least
400 usable fixes. It takes samples at 50, 100, 200, and 400 points
from each track and reports the median of three DP timings per input and
mode. It alternates queue and scan order. If equal-distance targets select
the same fix at the original 400-point sample size, the sampler selects
distinct recorded fixes by uniformly spaced indices. The observations remain
recorded coordinates. One shared preprocessing timing is included in the
total for each insertion-capable solver.

```sh
python -m frechet_edit.experiments.geolife_evaluation --archive tmp/geolife.zip \
  --scaling-confirmation
```

[Repeated scaling summary](scaling-confirmation-summary.csv).
In this confirmation at 35 m, median combined runtime rose from 9.6 ms
at 50 reference vertices to 654.2 ms at 400 vertices. The median queue
speedup in the DP phase at 400 vertices was 1.57× for combined editing
and 1.57× for insertion-only. This is a paired timing check across eight
recorded geometries.
