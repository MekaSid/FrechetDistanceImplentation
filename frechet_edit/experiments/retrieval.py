"""Optional held-out synthetic trajectory ranking with traj-dist-rs."""

import argparse
from pathlib import Path

import numpy as np

from .evaluation import METHODS, corrupt, record


TOLERANCES = (0.025, 0.05, 0.10, 0.20)


def auc(labels, distances):
    labels, distances = np.asarray(labels, dtype=bool), np.asarray(distances)
    positive, negative = distances[labels, None], distances[~labels]
    return float(np.mean((positive < negative) + 0.5 * (positive == negative)))


def scores(library, partition):
    rng = np.random.default_rng(6000 + partition)
    for group in range(12):
        # The corruption generator normalizes each latent route's bounding box.
        routes = [corrupt("random_walk", "mixed", 7000 + 100 * partition + 3 * group + k)
                  for k in range(3)]
        for i, (reference, _, _) in enumerate(routes):
            for j, (_, candidate, _) in enumerate(routes):
                pi = np.ascontiguousarray(reference[::2])
                sigma = np.ascontiguousarray(candidate[::2] + rng.normal(0, .015, candidate[::2].shape))
                def row(method, delta, distance):
                    return {"partition": ("calibration", "held-out")[partition], "group": group,
                            "query": i, "candidate": j, "positive": i == j, "method": method,
                            "delta": delta, "distance": distance}

                yield row("Ordinary discrete Fréchet", None,
                          library.discret_frechet(pi, sigma, "euclidean").distance)
                for delta in TOLERANCES:
                    yield row("EDR", delta, library.edr(pi, sigma, "euclidean", delta).distance)
                    yield row("LCSS", delta, library.lcss(pi, sigma, "euclidean", delta).distance)
                    for name, algorithm in METHODS.items():
                        value = algorithm(pi, sigma, delta).min_edits
                        yield row(name, delta, value / max(len(pi), len(sigma)))


def main():
    import traj_dist_rs

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("experiments/evaluation"))
    output = parser.parse_args().output
    raw = output / "retrieval.csv"
    summary = output / "retrieval-summary.csv"
    if raw.exists() or summary.exists():
        parser.error("Retrieval outputs already exist. Choose a fresh output directory.")
    output.mkdir(parents=True, exist_ok=True)
    rows = [*scores(traj_dist_rs, 0), *scores(traj_dist_rs, 1)]
    record(raw, rows)
    results = []
    for method in dict.fromkeys(row["method"] for row in rows):
        candidates = [row for row in rows if row["method"] == method]
        options = dict.fromkeys(row["delta"] for row in candidates)

        def evaluate(partition, delta):
            selected = [row for row in candidates if row["partition"] == partition and row["delta"] == delta]
            return auc([row["positive"] for row in selected], [row["distance"] for row in selected])

        best = max(options, key=lambda delta: evaluate("calibration", delta))
        results.append({"method": method, "selected_delta": best, "calibration_auc": evaluate("calibration", best),
                        "held_out_auc": evaluate("held-out", best), "test_positives": 36, "test_negatives": 72,
                        "library_version": traj_dist_rs.__version__})
    record(summary, results)


if __name__ == "__main__":
    main()
