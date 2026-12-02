"""Deterministic, measurement-driven policies for ranking binary molecular fingerprints.

Only history and the arrays provided by the caller are available to these functions.
Models are fit from scratch on the currently visible measurements at each call.
"""

from typing import NamedTuple

import numpy as np


class Policy(NamedTuple):
    family: str
    parameter: float
    novelty_weight: float = 0.0


# KNN parameter is the number of neighbours. Ridge parameter is diagonal shrinkage
# in a Tanimoto kernel whose diagonal is one. Novelty is scaled in training-label units.
CATALOG = {
    "knn3": Policy("knn", 3),
    "knn5": Policy("knn", 5),
    "knn9": Policy("knn", 9),
    "ridge025": Policy("ridge", 0.25),
    "ridge1": Policy("ridge", 1.0),
    "ridge4": Policy("ridge", 4.0),
    "explore15": Policy("knn", 5, 0.15),
    "explore35": Policy("knn", 5, 0.35),
}


def _binary_matrix(value):
    if hasattr(value, "toarray"):
        value = value.toarray()
    matrix = np.asarray(value, dtype=np.float32)
    if matrix.ndim == 1:
        matrix = matrix.reshape((1, -1) if matrix.size else (0, 0))
    if matrix.ndim != 2:
        raise ValueError("Fingerprints must have shape (n_molecules, n_bits).")
    if matrix.size and not np.all((matrix == 0) | (matrix == 1)):
        raise ValueError("Expected finite binary Morgan bits, 0 or 1.")
    return matrix


def _tanimoto(left, right):
    overlap = left @ right.T
    union = left.sum(axis=1)[:, None] + right.sum(axis=1) - overlap
    # Two all-zero vectors carry no shared chemical evidence and receive zero similarity.
    return np.divide(overlap, union, out=np.zeros_like(overlap), where=union > 0)


def _estimate(policy, train_X, train_y, candidate_X, seed, acquisition):
    if policy != "random" and policy not in CATALOG:
        raise ValueError(f"Unknown ranking policy: {policy!r}")
    train = _binary_matrix(train_X)
    candidates = _binary_matrix(candidate_X)
    labels = np.asarray(train_y, dtype=np.float64)
    if labels.ndim != 1 or labels.size != len(train) or not np.all(np.isfinite(labels)):
        raise ValueError("Provide one finite, already-observed label per training molecule.")
    if train.shape[1] and candidates.shape[1] and train.shape[1] != candidates.shape[1]:
        raise ValueError("Training and candidate fingerprint dimensions differ.")
    if (len(train) and not train.shape[1]) or (len(candidates) and not candidates.shape[1]):
        raise ValueError("A molecule must have at least one fingerprint feature.")
    if policy == "random":
        if acquisition:
            return np.random.default_rng(seed).random(len(candidates))
        return np.full(len(candidates), labels.mean() if labels.size else 0.0)
    if not len(candidates) or not len(labels):
        return np.zeros(len(candidates), dtype=np.float64)
    config = CATALOG[policy]
    similarity = _tanimoto(candidates, train)
    prior = float(np.mean(labels))
    if config.family == "knn":
        k = min(int(config.parameter), len(labels))
        cutoff = np.partition(similarity, len(labels) - k, axis=1)[:, -k]
        # Include all ties at the k-th neighbour, so input row order has no effect.
        weights = np.where(similarity >= cutoff[:, None], similarity**2, 0)
        weights = weights.astype(np.float64)
        total = weights.sum(axis=1)
        scores = np.divide(weights @ labels, total,
                           out=np.full(len(candidates), prior), where=total > 0)
    else:
        kernel = _tanimoto(train, train).astype(np.float64)
        kernel.flat[::len(kernel) + 1] += config.parameter
        coeff = np.linalg.solve(kernel, labels - prior)
        scores = prior + similarity @ coeff
    if acquisition and config.novelty_weight:
        novelty = 1.0 - similarity.max(axis=1)
        scores += config.novelty_weight * np.std(labels) * novelty
    return np.asarray(scores, dtype=np.float64)


def predict(policy, train_X, train_y, candidate_X, seed):
    """Predict effects in training-label units, without novelty or random acquisition.

    A no-data prior returns zero. The random acquisition control predicts the training
    mean. Exploratory variants with the same base model have identical predictions.
    """
    return _estimate(policy, train_X, train_y, candidate_X, seed, acquisition=False)


def rank(policy, train_X, train_y, candidate_X, seed):
    """Return acquisition scores. Sort descending and break ties by stable compound ID.

    KNN and ridge scores estimate the measured effect in the units of train_y.
    Explore policies add a novelty bonus, and the random control uses seeded draws.
    """
    return _estimate(policy, train_X, train_y, candidate_X, seed, acquisition=True)


def _valid_metric(record, key):
    value = record.get(key)
    return value is not None and np.isfinite(value)


def propose(history, incumbent, round_no):
    """Propose at most three challenger configurations from completed, visible rounds.

    Reduce estimator complexity when label volume is low, widen the search when
    observed ranking is poor or MAE worsens, and explore other families after two
    unsuccessful updates. Otherwise use local parameter variants and a comparator.
    Selection of a new incumbent is separately validated by the caller.
    """
    if incumbent not in CATALOG:
        raise ValueError(f"Unknown incumbent: {incumbent!r}")
    if int(round_no) != round_no or round_no < 0:
        raise ValueError("round_no must be a non-negative integer.")
    recent = list(history)[-3:]
    if not recent:
        proposals = ["knn3", "knn9", "ridge1", "explore15"]
    else:
        latest = recent[-1]
        worsened = (len(recent) >= 2 and _valid_metric(latest, "mae")
                    and _valid_metric(recent[-2], "mae")
                    and latest["mae"] > 1.15 * recent[-2]["mae"])
        weak_rank = _valid_metric(latest, "spearman") and latest["spearman"] <= 0
        stalled = len(recent) >= 2 and not any(r.get("promoted", False) for r in recent[-2:])
        if latest.get("n", 0) < 10:
            proposals = ["knn3", "ridge4", "explore15", "knn5"]
        elif weak_rank or worsened:
            proposals = ["ridge4", "explore35", "knn9", "ridge1"]
        elif stalled:
            # Rotate alternatives during observed stagnation rather than retrying a
            # single losing combination on the same small retrospective dataset.
            families = [
                ["ridge025", "explore15", "knn9", "ridge1"],
                ["knn3", "explore35", "ridge4", "knn9"],
                ["ridge1", "knn9", "explore15", "knn3"],
            ]
            proposals = families[int(round_no) % len(families)]
        elif CATALOG[incumbent].family == "ridge":
            proposals = ["ridge025", "ridge4", "knn5", "explore15"]
        elif CATALOG[incumbent].novelty_weight:
            proposals = ["explore15", "explore35", "knn5", "ridge1"]
        else:
            proposals = ["knn3", "knn9", "ridge1", "explore15"]
    return [name for name in proposals if name != incumbent][:3]

