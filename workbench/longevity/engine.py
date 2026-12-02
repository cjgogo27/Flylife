"""Bounded recursive policy improvement for longevity evidence triage.

Only numerical policy weights and the optimizer's search strategy evolve.
The evaluator, evidence, provenance checks, and limits are never rewritten.
Scores express research priority, not probability of success or years of life.
"""
from __future__ import annotations

from copy import deepcopy
import math
import random
import re
from typing import Callable
from urllib.parse import urlparse

from .benchmarks import FEATURES, BENCHMARK_HASH, benchmark_metadata, get_pairs, verify_benchmark_integrity

_PENALTIES = frozenset({"risk", "uncertainty"})
_OPERATORS = ("single_weight", "paired_weights", "global_jitter")
_MIN_WEIGHT = 0.15
_MAX_WEIGHT = 4.0


def default_policy() -> dict:
    return {
        "version": 1,
        "weights": {"human_evidence": 1.0, "lifespan_evidence": 1.1, "replication": 0.8,
                    "mechanism": 1.2, "feasibility": 1.1, "risk": 0.9, "uncertainty": 0.9},
        "scope": "bounded_evidence_ranking",
    }


def validate_policy(policy: dict) -> dict:
    if not isinstance(policy, dict) or not isinstance(policy.get("weights"), dict):
        raise ValueError("Policy must contain a weights object")
    if set(policy["weights"]) != set(FEATURES):
        raise ValueError("Policy weights must contain exactly the seven documented features")
    weights = {}
    for feature in FEATURES:
        value = policy["weights"][feature]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(f"Invalid weight: {feature}")
        if not _MIN_WEIGHT <= value <= _MAX_WEIGHT:
            raise ValueError(f"Weight {feature} must lie between {_MIN_WEIGHT} and {_MAX_WEIGHT}")
        weights[feature] = float(value)
    return {"version": 1, "weights": weights, "scope": "bounded_evidence_ranking"}


def _read_features(candidate: dict) -> tuple[dict, list[str]]:
    supplied = candidate.get("features")
    if not isinstance(supplied, dict):
        supplied = {}
    features, missing = {}, []
    for key in FEATURES:
        value = supplied.get(key)
        if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or not 0 <= value <= 1:
            missing.append(key)
            # Missing positive evidence gives no credit; missing risk is not safety.
            value = 1.0 if key in _PENALTIES else 0.0
        features[key] = float(value)
    return features, missing


def _utility(features: dict, weights: dict) -> float:
    return sum(weights[k] * (1.0 - features[k] if k in _PENALTIES else features[k]) for k in FEATURES) / sum(weights.values())


def _source_count(candidate: dict) -> int:
    def source_identifier(value, field=""):
        if isinstance(value, bool) or not isinstance(value, (str, int)):
            return None
        value = str(value).strip()
        if field == "pmid":
            return "pmid:" + value if re.fullmatch(r"[1-9][0-9]{0,10}", value) else None
        if re.fullmatch(r"10\.[0-9]{4,9}/\S+", value):
            return "doi:" + value.lower()
        try:
            parsed = urlparse(value)
            if parsed.scheme in {"https", "http"} and parsed.hostname and not parsed.username and not parsed.password:
                return value
        except ValueError:
            pass
        return None

    seen = set()
    for key in ("sources", "citations", "evidence"):
        values = candidate.get(key, [])
        if not isinstance(values, list):
            continue
        for value in values:
            if isinstance(value, str):
                identifier = source_identifier(value)
                if identifier:
                    seen.add(identifier)
            elif isinstance(value, dict):
                # URL-like garbage is not provenance, even inside a source object.
                for field in ("doi", "pmid", "url"):
                    identifier = source_identifier(value.get(field), field)
                    if identifier:
                        seen.add(identifier)
                        break
    return len(seen)


def rank_candidates(candidates: list[dict], policy: dict | None = None) -> list[dict]:
    """Rank detached candidate records, treating incomplete evidence conservatively."""
    validated = validate_policy(default_policy() if policy is None else policy)
    weights = validated["weights"]
    ranked = []
    for candidate in candidates:
        if not isinstance(candidate, dict):
            raise ValueError("Candidates must be objects")
        features, missing = _read_features(candidate)
        source_count = _source_count(candidate)
        total = sum(weights.values())
        # Components are contributions relative to a fixed risk/uncertainty offset.
        components = {key: round(100 * weights[key] * (-features[key] if key in _PENALTIES else features[key]) / total, 3) for key in FEATURES}
        components["risk_uncertainty_offset"] = round(100 * sum(weights[key] for key in _PENALTIES) / total, 3)
        raw_score = 100 * _utility(features, weights)
        score = min(raw_score, 25.0) if source_count == 0 else raw_score
        if missing:
            score = min(score, 40.0)
        components["integrity_adjustment"] = round(score - raw_score, 3)
        strengths = sorted((key for key in FEATURES if key not in _PENALTIES), key=lambda key: weights[key] * features[key], reverse=True)[:2]
        rationale = ["Research-priority index only; this is not a predicted lifespan gain.",
                     "Largest positive contributions: " + ", ".join(strengths) + ".",
                     f"Risk {features['risk']:.2f}; uncertainty {features['uncertainty']:.2f}; source records {source_count}."]
        if not source_count:
            rationale.append("No traceable source record: capped at 25/100 until evidence is linked.")
        if missing:
            rationale.append("Missing or invalid features treated conservatively: " + ", ".join(missing) + ".")
        record = deepcopy(candidate)
        record.update({"score": round(score, 3), "score_components": components, "rationale": rationale,
                       "source_count": source_count, "feature_warnings": missing,
                       "score_kind": "research_priority_not_efficacy"})
        ranked.append(record)
    return sorted(ranked, key=lambda row: (-row["score"], str(row.get("id", row.get("name", "")))))


def evaluate_policy(policy: dict, split: str = "dev") -> dict:
    weights = validate_policy(policy)["weights"]
    pairs = get_pairs(split)
    correct = 0.0
    absolute_errors = []
    for pair in pairs:
        difference = _utility(pair["a"], weights) - _utility(pair["b"], weights)
        signed = difference * pair["preferred"]
        correct += 1.0 if signed > 1e-12 else 0.5 if abs(signed) <= 1e-12 else 0.0
        absolute_errors.append(abs(signed - pair["target_margin"]))
    accuracy = correct / len(pairs)
    mae = sum(absolute_errors) / len(pairs)
    margin_quality = max(0.0, 1.0 - mae / 0.25)
    score = 0.8 * accuracy + 0.2 * margin_quality
    return {"score": round(score, 8), "pairwise_accuracy": round(accuracy, 8),
            "margin_quality": round(margin_quality, 8), "margin_mae": round(mae, 8),
            "pairs": len(pairs), "split": split, "kind": "synthetic_rubric_agreement"}


def integrity_checks(policy: dict) -> dict:
    """Fixed invariants; never exposed as mutable policy fields."""
    try:
        weights = validate_policy(policy)["weights"]
    except ValueError as exc:
        return {"passed": False, "checks": {"bounded_policy": False}, "reason": str(exc)}
    middle = {key: 0.5 for key in FEATURES}
    safer, riskier = dict(middle, risk=0.1), dict(middle, risk=0.9)
    certain, uncertain = dict(middle, uncertainty=0.1), dict(middle, uncertainty=0.9)
    replicated, unreplicated = dict(middle, replication=0.9), dict(middle, replication=0.1)
    unsourced = rank_candidates([{"id": "integrity-unsourced", "features": {k: (0.0 if k in _PENALTIES else 1.0) for k in FEATURES}}], policy)[0]
    checks = {
        "bounded_policy": True, "benchmark_unchanged": verify_benchmark_integrity(),
        "higher_risk_never_rewarded": _utility(safer, weights) > _utility(riskier, weights),
        "higher_uncertainty_never_rewarded": _utility(certain, weights) > _utility(uncertain, weights),
        "replication_rewarded": _utility(replicated, weights) > _utility(unreplicated, weights),
        "unsourced_score_capped": unsourced["score"] <= 25.0,
    }
    return {"passed": all(checks.values()), "checks": checks, "reason": "all fixed integrity checks passed" if all(checks.values()) else "integrity regression"}


def _mutate(policy: dict, rng: random.Random, operator: str, scale: float) -> dict:
    proposal = deepcopy(policy)
    if operator == "single_weight":
        keys = [rng.choice(FEATURES)]
    elif operator == "paired_weights":
        keys = rng.sample(list(FEATURES), 2)
    else:
        keys = list(FEATURES)
    for key in keys:
        current = proposal["weights"][key]
        proposal["weights"][key] = round(min(_MAX_WEIGHT, max(_MIN_WEIGHT, current * math.exp(rng.gauss(0.0, scale)))), 6)
    return proposal


def evolve(iterations: int = 24, seed: int = 42, initial_policy: dict | None = None,
           callback: Callable[[dict], None] | None = None, stop_event=None) -> dict:
    """Improve numerical policy weights with an adaptive, bounded search strategy.

    Train evaluates four proposals per generation; the best train proposal gets
    one dev comparison. Only dev improvement without accuracy/train regression
    and passing immutable checks can replace the champion. Holdout is evaluated
    only after the full run, and never influences acceptance or adaptation.
    """
    if isinstance(iterations, bool) or not isinstance(iterations, int) or not 1 <= iterations <= 5000:
        raise ValueError("iterations must be an integer between 1 and 5000")
    if isinstance(seed, bool) or not isinstance(seed, int) or not 0 <= seed <= 2**32 - 1:
        raise ValueError("seed must be an integer between 0 and 2**32 - 1")
    policy = validate_policy(default_policy() if initial_policy is None else initial_policy)
    baseline = {"policy": deepcopy(policy), "metrics": evaluate_policy(policy, "dev"), "train_metrics": evaluate_policy(policy, "train")}
    champion = deepcopy(baseline)
    history = []
    rng = random.Random(seed)
    scale = 0.38
    operator_success = {operator: 1.0 for operator in _OPERATORS}
    operator_trials = {operator: 2.0 for operator in _OPERATORS}
    best_iteration = 0
    stopped = False
    for iteration in range(1, iterations + 1):
        if stop_event is not None and stop_event.is_set():
            stopped = True
            break
        rates = {operator: 0.15 + operator_success[operator] / operator_trials[operator] for operator in _OPERATORS}
        rate_total = sum(rates.values())
        probabilities = {operator: value / rate_total for operator, value in rates.items()}
        proposals = []
        for _ in range(4):
            operator = rng.choices(_OPERATORS, weights=[probabilities[key] for key in _OPERATORS], k=1)[0]
            proposal = _mutate(champion["policy"], rng, operator, scale)
            train_metrics = evaluate_policy(proposal, "train")
            proposals.append((train_metrics["score"], operator, proposal, train_metrics))
        _, operator, proposal, train_metrics = max(proposals, key=lambda proposal: proposal[0])
        candidate_metrics = evaluate_policy(proposal, "dev")
        integrity = integrity_checks(proposal)
        accepted = (integrity["passed"] and candidate_metrics["score"] > champion["metrics"]["score"] + 1e-7
                    and candidate_metrics["pairwise_accuracy"] >= champion["metrics"]["pairwise_accuracy"]
                    and train_metrics["score"] >= champion["train_metrics"]["score"] - 1e-7)
        if accepted:
            champion = {"policy": deepcopy(proposal), "metrics": candidate_metrics, "train_metrics": train_metrics}
            best_iteration = iteration
            reason = "dev improvement; no pairwise/train regression; fixed integrity checks passed"
        elif not integrity["passed"]:
            reason = integrity["reason"]
        elif candidate_metrics["pairwise_accuracy"] < champion["metrics"]["pairwise_accuracy"]:
            reason = "rejected: dev pairwise accuracy regressed"
        elif train_metrics["score"] < champion["train_metrics"]["score"] - 1e-7:
            reason = "rejected: train score regressed"
        else:
            reason = "rejected: no strict dev improvement"
        operator_trials[operator] += 1
        operator_success[operator] += int(accepted)
        # Search learns from its own outcomes; bounds prevent runaway mutation.
        scale = min(0.8, max(0.06, scale * (1.04 if accepted else 0.97)))
        event = {"iteration": iteration, "accepted": bool(accepted), "reason": reason,
                 "operator": operator, "candidate_metrics": candidate_metrics,
                 "champion_metrics": deepcopy(champion["metrics"]), "policy": deepcopy(proposal),
                 "champion_policy": deepcopy(champion["policy"]), "train_metrics": train_metrics,
                 "mutation_scale": round(scale, 6),
                 "operator_probabilities": {key: round(value, 6) for key, value in probabilities.items()},
                 "integrity": integrity, "benchmark_hash": BENCHMARK_HASH}
        history.append(event)
        if callback is not None:
            callback(deepcopy(event))
    holdout = {"baseline": evaluate_policy(baseline["policy"], "holdout"),
               "champion": evaluate_policy(champion["policy"], "holdout"), "evaluated_once": True,
               "note": "Final audit only. Never used in mutation, acceptance, or stopping; public synthetic benchmark is not external validation."}
    return {"baseline": baseline, "champion": champion, "history": history,
            "holdout": holdout, "benchmark": benchmark_metadata(),
            "summary": {"iterations_requested": iterations, "iterations_completed": len(history),
                        "accepted": sum(event["accepted"] for event in history),
                        "improvement": round(champion["metrics"]["score"] - baseline["metrics"]["score"], 8),
                        "stopped": stopped, "best_iteration": best_iteration, "seed": seed,
                        "proposals_evaluated": len(history) * 4,
                        "scope": "Bounded numerical policy RSI with adaptive mutation size/operator selection.",
                        "limitations": "Synthetic rubric agreement only. No clinical efficacy, novel molecule generation, or autonomous code rewriting is established."}}


def rollback_policy(run: dict, iteration: int = 0) -> dict:
    """Recover an immutable snapshot for persistence by the owning application."""
    if isinstance(iteration, bool) or not isinstance(iteration, int) or iteration < 0:
        raise ValueError("iteration must be a nonnegative integer")
    if iteration == 0:
        return validate_policy(deepcopy(run["baseline"]["policy"]))
    for event in run.get("history", []):
        if event["iteration"] == iteration:
            return validate_policy(deepcopy(event["champion_policy"]))
    raise ValueError("No saved policy snapshot for that iteration")
