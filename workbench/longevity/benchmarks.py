"""Immutable synthetic evaluation fixtures for evidence-prioritization policies.

These are engineering tests of a declared research-priority rubric. They contain
no measured clinical outcomes and must never be described as efficacy validation.
The final holdout is audit-only; optimization receives train/dev cases only.
"""
from __future__ import annotations

import hashlib
import json
import random
from types import MappingProxyType

FEATURES = (
    "human_evidence", "lifespan_evidence", "replication", "mechanism",
    "feasibility", "risk", "uncertainty",
)
BENCHMARK_ID = "synthetic-evidence-priority-v1"
RUBRIC = MappingProxyType({
    "human_evidence": 2.8, "lifespan_evidence": 2.2, "replication": 2.0,
    "mechanism": 0.65, "feasibility": 0.65, "risk": 1.8, "uncertainty": 2.0,
})
SPLIT_SPECS = MappingProxyType({"train": (128, 104729), "dev": (80, 130363), "holdout": (96, 155921)})


def _rubric_utility(features: dict[str, float]) -> float:
    return sum(RUBRIC[k] * (1 - features[k] if k in {"risk", "uncertainty"} else features[k]) for k in FEATURES) / sum(RUBRIC.values())


def _build_split(size: int, seed: int) -> tuple:
    rng = random.Random(seed)
    pairs = []
    while len(pairs) < size:
        a = {key: round(rng.uniform(0.02, 0.98), 4) for key in FEATURES}
        b = {key: round(rng.uniform(0.02, 0.98), 4) for key in FEATURES}
        delta = _rubric_utility(a) - _rubric_utility(b)
        # Exclude near-ties: rubric preferences should be clear, not noise.
        if abs(delta) < 0.045:
            continue
        pairs.append((tuple(a[k] for k in FEATURES), tuple(b[k] for k in FEATURES), 1 if delta > 0 else -1, round(abs(delta), 8)))
    return tuple(pairs)


_FIXTURES = MappingProxyType({name: _build_split(*spec) for name, spec in SPLIT_SPECS.items()})
_CANONICAL = json.dumps({"id": BENCHMARK_ID, "rubric": dict(RUBRIC), "fixtures": dict(_FIXTURES)}, sort_keys=True, separators=(",", ":"))
BENCHMARK_HASH = hashlib.sha256(_CANONICAL.encode("utf-8")).hexdigest()


def get_pairs(split: str = "dev") -> list[dict]:
    """Return detached copies; callers cannot mutate benchmark fixtures."""
    if split not in _FIXTURES:
        raise ValueError("split must be train, dev, or holdout")
    return [{"a": dict(zip(FEATURES, a)), "b": dict(zip(FEATURES, b)), "preferred": preference, "target_margin": margin}
            for a, b, preference, margin in _FIXTURES[split]]


def benchmark_metadata() -> dict:
    return {
        "id": BENCHMARK_ID, "hash": BENCHMARK_HASH,
        "kind": "synthetic_evidence_quality", "version": 1,
        "sizes": {name: len(cases) for name, cases in _FIXTURES.items()},
        "purpose": "Check agreement with a declared evidence-prioritization rubric, not biological efficacy.",
        "rubric_weights": dict(RUBRIC),
        "holdout_policy": "Audit once after selection; never used for mutation, acceptance, or rollback.",
        "limitation": "Synthetic labels encode human design assumptions. Repeated runs reuse this public benchmark; external prospective validation is required.",
    }


def verify_benchmark_integrity() -> bool:
    canonical = json.dumps({"id": BENCHMARK_ID, "rubric": dict(RUBRIC), "fixtures": dict(_FIXTURES)}, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest() == BENCHMARK_HASH
