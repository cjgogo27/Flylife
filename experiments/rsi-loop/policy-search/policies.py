"""Fixed-policy acquisitions for retrospective, one-assay-per-compound bandit experiments.

Rewards are measured percentage points. Reference observations can be supplied at
construction; target outcomes enter only through observe(). All observations are
retained at their recorded values. The expert selector alone uses a bounded reward.
"""
from copy import deepcopy
from functools import lru_cache
import hashlib
from numbers import Integral

import numpy as np
from scipy.linalg import cho_factor, cho_solve

NAMES = ("uniform", "knn5", "posterior_mean", "epsilon_greedy", "thompson",
         "exp3", "uniform_experts", "no_context")
EXPERTS = ("knn5", "posterior_mean", "ucb", "diversity")
PRIOR_SD = 10.0
NOISE_RATIO = 0.5
EPSILON = 0.10
GAMMA = 0.20
REWARD_CLIP = 20.0
JITTER = 1e-10


def _fingerprints(value):
    if hasattr(value, "toarray"):
        value = value.toarray()
    matrix = np.asarray(value)
    if matrix.ndim != 2 or matrix.shape[1] == 0 or not np.all((matrix == 0) | (matrix == 1)):
        raise ValueError("Expected a matrix of binary fingerprints with a nonzero width.")
    return np.ascontiguousarray(matrix, dtype=np.uint8)


def _tanimoto(x, y):
    left, right = x.astype(np.float64), y.astype(np.float64)
    common = left @ right.T
    union = left.sum(axis=1)[:, None] + right.sum(axis=1) - common
    return np.divide(common, union, out=np.zeros_like(common), where=union > 0)


@lru_cache(maxsize=8)
def _initial(target_bytes, reference_bytes, reference_y, width):
    x = np.frombuffer(target_bytes, dtype=np.uint8).reshape(-1, width)
    ref = np.frombuffer(reference_bytes, dtype=np.uint8).reshape(-1, width)
    labels = np.frombuffer(reference_y, dtype=np.float64)
    kernel = _tanimoto(x, x)
    # A numerical nugget also permits identical fingerprints and zero-bit rows.
    cov = kernel.copy()
    cov.flat[::len(x) + 1] += JITTER
    cross = _tanimoto(x, ref)
    mean = np.zeros(len(x))
    if len(ref):
        observed = _tanimoto(ref, ref)
        observed.flat[::len(ref) + 1] += NOISE_RATIO + JITTER
        factor = cho_factor(observed, lower=True)
        mean = cross @ cho_solve(factor, labels)
        cov -= cross @ cho_solve(factor, cross.T)
        cov = (cov + cov.T) / 2
    initial_factor = np.linalg.cholesky(cov)
    return kernel, cross, labels, mean, cov, initial_factor


class CompoundPolicy:
    def __init__(self, name, seed, matrices, context_key):
        self.name = name
        self.rng = np.random.default_rng(seed)
        self.context_key = context_key
        self.kernel, self.cross, self.reference_y, self.initial_mean, cov, self.initial_factor = matrices
        self.mean = self.initial_mean.copy()
        self.covariance = cov.copy()
        self.seen = set()
        self.indices = []
        self.rewards = []
        self.gains = []
        self.log_weights = np.zeros(len(EXPERTS))
        self.pending = None

    def expert_probabilities(self):
        weights = np.exp(self.log_weights - self.log_weights.max())
        return (1 - GAMMA) * weights / weights.sum() + GAMMA / len(EXPERTS)

    def observe(self, index, reward):
        if not isinstance(index, Integral) or not 0 <= index < len(self.mean):
            raise ValueError("Observation index outside candidate library.")
        index = int(index)
        if index in self.seen or not np.isfinite(reward):
            raise ValueError("Duplicate compound or non-finite reward.")
        if self.pending is not None and self.pending[0] != index:
            raise ValueError("The pending acquisition must be observed next.")
        if self.pending is not None and self.name == "exp3":
            _, expert, probability = self.pending
            gain = (np.clip(reward, -REWARD_CLIP, REWARD_CLIP) + REWARD_CLIP) / (2 * REWARD_CLIP)
            # Importance-weighted EXP3 update over sampled expert actions.
            self.log_weights[expert] += GAMMA * gain / (len(EXPERTS) * probability)
        self.pending = None
        cross = self.covariance[:, index].copy()
        gain = cross / (self.covariance[index, index] + NOISE_RATIO)
        self.mean += gain * (reward - self.mean[index])
        self.covariance -= np.outer(gain, cross)
        self.indices.append(index)
        self.seen.add(index)
        self.rewards.append(float(reward))
        self.gains.append(gain)

    def _thompson_draw(self):
        # Conditional simulation. Draw jointly from the reference-conditioned
        # prior, then assimilate each target observation with its stored gain.
        draw = self.initial_mean + PRIOR_SD * (self.initial_factor @ self.rng.normal(size=len(self.mean)))
        noise = self.rng.normal(scale=PRIOR_SD * np.sqrt(NOISE_RATIO), size=len(self.indices))
        for index, reward, gain, error in zip(self.indices, self.rewards, self.gains, noise):
            draw += gain * (reward - draw[index] - error)
        return draw

    def _similarities(self, available):
        return np.concatenate((self.cross[available], self.kernel[np.ix_(available, self.indices)]), axis=1)

    def _scores(self, name, available):
        if name == "posterior_mean":
            return self.mean[available]
        if name == "thompson":
            return self._thompson_draw()[available]
        if name == "ucb":
            variance = np.maximum(self.covariance.diagonal()[available], 0)
            return self.mean[available] + PRIOR_SD * np.sqrt(variance)
        similarities = self._similarities(available)
        if not similarities.shape[1]:
            return np.zeros(len(available))
        if name == "diversity":
            return 1 - similarities.max(axis=1)
        # Same convention as the original project: include all ties at k-th
        # similarity, weight by similarity squared, fall back to observed mean.
        labels = np.concatenate((self.reference_y, self.rewards))
        k = min(5, len(labels))
        cutoff = np.partition(similarities, -k, axis=1)[:, -k]
        weights = np.where(similarities >= cutoff[:, None], similarities**2, 0)
        total = weights.sum(axis=1)
        return np.divide(weights @ labels, total, out=np.full(len(available), labels.mean()), where=total > 0)

    def choose(self, available_indices):
        options = list(available_indices)
        if not options or any(not isinstance(i, Integral) for i in options):
            raise ValueError("Need at least one eligible integer index.")
        available = np.asarray(sorted(options), dtype=np.intp)
        if (available[0] < 0 or available[-1] >= len(self.mean) or self.seen.intersection(options)
                or len(set(options)) != len(options)):
            raise ValueError("Eligibility list contains invalid, duplicated or observed indices.")
        if self.pending is not None:
            if self.pending[0] not in options:
                raise ValueError("The already-planned acquisition is no longer eligible.")
            return self.pending[0]
        rule = self.name
        expert, probability = None, None
        if rule in ("exp3", "uniform_experts"):
            probabilities = self.expert_probabilities()
            expert = int(self.rng.choice(len(EXPERTS), p=probabilities))
            probability = float(probabilities[expert])
            rule = EXPERTS[expert]
        if rule == "epsilon_greedy":
            rule = "uniform" if self.rng.random() < EPSILON else "posterior_mean"
        if rule in ("uniform", "no_context"):
            # Without molecular context all remaining arms have the same
            # learned global expectation. Uniform tie-breaking is the ablation.
            pick = int(self.rng.choice(available))
        else:
            # Stable candidate index breaks score ties; eligibility order has no effect.
            pick = int(available[np.argmax(self._scores(rule, available))])
        self.pending = (pick, expert, probability)
        return pick

    def checkpoint(self):
        """Return JSON-safe state, including an unobserved choice, for the same input library."""
        return dict(version=1, name=self.name, context_key=self.context_key,
                    observations=list(zip(self.indices, self.rewards)),
                    pending=self.pending, log_weights=self.log_weights.tolist(),
                    rng_state=deepcopy(self.rng.bit_generator.state))

    def restore(self, state):
        """Restore on a fresh policy created from the exact same prior and candidate library."""
        if self.indices or self.pending is not None or state["version"] != 1 or state["name"] != self.name:
            raise ValueError("Restore requires an empty compatible policy.")
        if state["context_key"] != self.context_key:
            raise ValueError("Target library or reference observations changed.")
        for index, reward in state["observations"]:
            self.observe(index, reward)
        self.log_weights = np.asarray(state["log_weights"], dtype=np.float64).copy()
        self.pending = tuple(state["pending"]) if state["pending"] else None
        self.rng.bit_generator.state = deepcopy(state["rng_state"])
        return self


def build_policy(name, X, seed, prior_X=None, prior_y=None):
    if name not in NAMES:
        raise ValueError(f"Unknown policy {name!r}; choices: {NAMES}")
    x = _fingerprints(X)
    if not len(x):
        raise ValueError("Empty candidate library.")
    if (prior_X is None) != (prior_y is None):
        raise ValueError("Supply reference fingerprints and rewards together.")
    ref = np.empty((0,x.shape[1]), dtype=np.uint8) if prior_X is None else _fingerprints(prior_X)
    labels = np.empty(0, dtype=np.float64) if prior_y is None else np.asarray(prior_y,dtype=np.float64)
    if ref.shape[1] != x.shape[1] or labels.shape != (len(ref),) or not np.isfinite(labels).all():
        raise ValueError("Invalid reference data.")
    key = (x.tobytes(), ref.tobytes(), labels.tobytes(), x.shape[1])
    signature = hashlib.sha256()
    for value in key[:3]:
        signature.update(len(value).to_bytes(8,'little')); signature.update(value)
    signature.update(x.shape[1].to_bytes(8,'little'))
    return CompoundPolicy(name, seed, _initial(*key), signature.hexdigest())
