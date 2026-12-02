import copy
import math
import threading
import unittest
from unittest.mock import patch

from longevity.benchmarks import BENCHMARK_HASH, FEATURES, get_pairs, verify_benchmark_integrity
from longevity.engine import default_policy, evaluate_policy, evolve, integrity_checks, rank_candidates, rollback_policy, validate_policy


def candidate(identifier="candidate", **updates):
    features = {key: 0.5 for key in FEATURES}
    features.update(updates)
    return {"id": identifier, "features": features, "sources": [{"url": "https://example.org/synthetic-test-source"}]}


class RankingTests(unittest.TestCase):
    def test_risk_and_uncertainty_are_penalties(self):
        ranked = rank_candidates([candidate("high", risk=0.9, uncertainty=0.9), candidate("low", risk=0.1, uncertainty=0.1)])
        self.assertEqual(ranked[0]["id"], "low")
        self.assertGreater(ranked[0]["score"], ranked[1]["score"])

    def test_unlinked_evidence_never_receives_full_credit(self):
        row = candidate(human_evidence=1, lifespan_evidence=1, replication=1, mechanism=1, feasibility=1, risk=0, uncertainty=0)
        row.pop("sources")
        row["evidence_ids"] = ["not-yet-resolved"]
        self.assertLessEqual(rank_candidates([row])[0]["score"], 25)
        row["sources"] = [{"doi": "10.0000/test-only"}]
        self.assertEqual(rank_candidates([row])[0]["score"], 100)

    def test_invalid_missing_and_nonfinite_features_are_conservative(self):
        row = candidate()
        row["features"].update({"risk": float("nan"), "human_evidence": float("inf"), "replication": True, "feasibility": 2})
        row["features"].pop("uncertainty")
        result = rank_candidates([row])[0]
        self.assertTrue(math.isfinite(result["score"]))
        self.assertLessEqual(result["score"], 40)
        self.assertEqual(set(result["feature_warnings"]), {"risk", "human_evidence", "replication", "feasibility", "uncertainty"})
        self.assertLess(result["score_components"]["risk"], 0)
        self.assertEqual(result["score_components"]["human_evidence"], 0)

    def test_inputs_are_not_mutated_and_duplicate_sources_count_once(self):
        row = candidate()
        row["sources"].append(copy.deepcopy(row["sources"][0]))
        original = copy.deepcopy(row)
        ranked = rank_candidates([row])
        self.assertEqual(row, original)
        self.assertEqual(ranked[0]["source_count"], 1)
        ranked[0]["features"]["risk"] = 1
        self.assertEqual(row, original)

    def test_malformed_source_identifiers_do_not_establish_provenance(self):
        row = candidate(human_evidence=1, lifespan_evidence=1, replication=1, mechanism=1, feasibility=1, risk=0, uncertainty=0)
        for source in [{"url": "javascript:alert(1)"}, {"url": "https://"}, {"doi": "invented"}, {"pmid": True}, {"pmid": "0"}]:
            row["sources"] = [source]
            ranked = rank_candidates([row])[0]
            self.assertEqual(ranked["source_count"], 0)
            self.assertLessEqual(ranked["score"], 25)
        row["sources"] = [{"pmid": "12345678"}]
        self.assertEqual(rank_candidates([row])[0]["source_count"], 1)

    def test_policy_rejects_nan_infinite_extra_missing_negative_and_bool(self):
        for value in [float("nan"), float("inf"), -1, 0, True, "1", 5]:
            policy = default_policy()
            policy["weights"]["risk"] = value
            with self.assertRaises(ValueError):
                validate_policy(policy)
        for missing in [True, False]:
            policy = default_policy()
            if missing:
                policy["weights"].pop("risk")
            else:
                policy["weights"]["untrusted_extra"] = 1
            with self.assertRaises(ValueError):
                validate_policy(policy)

    def test_all_integrity_checks_pass_default(self):
        self.assertTrue(integrity_checks(default_policy())["passed"])


class EvolutionTests(unittest.TestCase):
    def test_seeded_run_reproducible_and_accepted_dev_monotonic(self):
        first = evolve(iterations=18, seed=42)
        second = evolve(iterations=18, seed=42)
        self.assertEqual(first, second)
        previous = first["baseline"]["metrics"]["score"]
        for event in first["history"]:
            self.assertGreaterEqual(event["champion_metrics"]["score"], previous)
            if event["accepted"]:
                self.assertGreater(event["candidate_metrics"]["score"], previous)
                self.assertTrue(event["integrity"]["passed"])
            previous = event["champion_metrics"]["score"]
        self.assertGreater(first["summary"]["accepted"], 0)
        self.assertEqual(first["summary"]["proposals_evaluated"], 72)

    def test_holdout_only_accessed_at_end(self):
        actual = evaluate_policy
        splits = []
        def logged(policy, split="dev"):
            splits.append(split)
            return actual(policy, split)
        with patch("longevity.engine.evaluate_policy", side_effect=logged):
            evolve(iterations=5, seed=17)
        self.assertEqual(splits[-2:], ["holdout", "holdout"])
        self.assertNotIn("holdout", splits[:-2])

    def test_benchmark_copies_cannot_modify_shared_fixtures(self):
        pairs = get_pairs("dev")
        before = copy.deepcopy(pairs)
        pairs[0]["a"]["risk"] = 500
        pairs[0]["preferred"] = 5
        self.assertEqual(get_pairs("dev"), before)
        self.assertTrue(verify_benchmark_integrity())
        self.assertEqual(len(BENCHMARK_HASH), 64)

    def test_callback_cannot_mutate_history_or_champion(self):
        def adversarial_callback(event):
            event["champion_policy"]["weights"]["risk"] = -100
            event["champion_metrics"]["score"] = 0
        actual = evolve(iterations=3, callback=adversarial_callback)
        expected = evolve(iterations=3)
        self.assertEqual(actual, expected)

    def test_stop_event_before_and_during_run(self):
        stop = threading.Event()
        stop.set()
        run = evolve(iterations=20, stop_event=stop)
        self.assertTrue(run["summary"]["stopped"])
        self.assertEqual(run["summary"]["iterations_completed"], 0)
        stop.clear()
        def callback(event):
            if event["iteration"] == 3:
                stop.set()
        run = evolve(iterations=20, stop_event=stop, callback=callback)
        self.assertEqual(run["summary"]["iterations_completed"], 3)
        self.assertTrue(run["summary"]["stopped"])

    def test_rollback_returns_detached_valid_snapshot(self):
        run = evolve(iterations=7)
        self.assertEqual(rollback_policy(run, 0), run["baseline"]["policy"])
        snapshot = rollback_policy(run, 3)
        self.assertEqual(snapshot, run["history"][2]["champion_policy"])
        snapshot["weights"]["risk"] = 0.15
        self.assertNotEqual(snapshot, run["history"][2]["champion_policy"])
        with self.assertRaises(ValueError):
            rollback_policy(run, 900)

    def test_recursive_search_state_adapts_and_remains_bounded(self):
        run = evolve(iterations=25)
        self.assertGreater(len({event["mutation_scale"] for event in run["history"]}), 1)
        first_probs = run["history"][0]["operator_probabilities"]
        self.assertTrue(any(event["operator_probabilities"] != first_probs for event in run["history"][1:]))
        for event in run["history"]:
            self.assertLessEqual(event["mutation_scale"], 0.8)
            self.assertGreaterEqual(event["mutation_scale"], 0.06)
            self.assertEqual(event["benchmark_hash"], BENCHMARK_HASH)
            validate_policy(event["policy"])

    def test_iteration_and_seed_limits(self):
        for bad in [0, 5001, 1.2, True]:
            with self.assertRaises(ValueError):
                evolve(iterations=bad)
        for bad in [-1, True, "42", 2**32]:
            with self.assertRaises(ValueError):
                evolve(seed=bad)


if __name__ == "__main__":
    unittest.main()
