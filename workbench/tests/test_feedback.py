import copy
import unittest

from longevity.feedback import summarize_feedback, validate_observation


def payload(**updates):
    item = {"candidate_id": "candidate-a", "source": {"title": "Study of candidate A", "url": "https://example.org/study", "doi": "10.1234/example"},
            "species": "mouse", "endpoint_type": "lifespan", "outcome": "positive",
            "independent_replication": False, "summary": "Observed a difference in the measured endpoint.",
            "limitations": "Small sample; independent replication remains required.", "reviewer": "Researcher A"}
    item.update(updates)
    return item


class FeedbackTests(unittest.TestCase):
    def test_valid_observation_normalized_without_input_mutation_or_clinical_claim(self):
        raw = payload(species=" human ", reviewer=" Researcher A ")
        before = copy.deepcopy(raw)
        normalized = validate_observation(raw, {"candidate-a"})
        self.assertEqual(raw, before)
        self.assertEqual(normalized["species"], "human")
        self.assertEqual(normalized["reviewer"], "Researcher A")
        self.assertEqual(len(normalized["id"]), 12)
        self.assertIn("created_at", normalized)
        self.assertFalse(normalized["human_lifespan_demonstrated"])
        self.assertFalse(normalized["affects_ranking"])
        self.assertEqual(normalized["review_status"], "reviewer_recorded")

    def test_required_fields_boolean_and_known_candidate(self):
        for key in ["source", "species", "summary", "limitations", "reviewer", "independent_replication"]:
            raw = payload()
            raw.pop(key)
            with self.subTest(missing=key), self.assertRaises(ValueError):
                validate_observation(raw, {"candidate-a"})
        for value in [1, "true", None]:
            with self.subTest(replication=value), self.assertRaises(ValueError):
                validate_observation(payload(independent_replication=value), {"candidate-a"})
        with self.assertRaises(ValueError):
            validate_observation(payload(), {"different-candidate"})
        with self.assertRaises(ValueError):
            validate_observation([], {"candidate-a"})

    def test_enum_length_type_and_reserved_fields_validation(self):
        cases = [payload(endpoint_type="survival_gain"), payload(outcome="proven"),
                 payload(endpoint_type=[]), payload(outcome={}), payload(summary="x" * 4001),
                 payload(reviewer=" "), payload(species=42), payload(limitations=""),
                 payload(human_lifespan_demonstrated=True), payload(id="client-controlled")]
        for raw in cases:
            with self.subTest(raw=raw), self.assertRaises(ValueError):
                validate_observation(raw, {"candidate-a"})

    def test_source_uri_and_doi_validation(self):
        for url in ["javascript:alert(1)", "file:///private/file", "https://", "https://user:pass@example.org/paper", "https://example.org:99999/paper", "https://example.org/a b"]:
            raw = payload()
            raw["source"]["url"] = url
            with self.subTest(url=url), self.assertRaises(ValueError):
                validate_observation(raw, {"candidate-a"})
        raw = payload()
        raw["source"]["doi"] = "not-a-doi"
        with self.assertRaises(ValueError):
            validate_observation(raw, {"candidate-a"})

    def test_summary_filters_candidates_and_surfaces_conflicts_without_rank_changes(self):
        observations = [validate_observation(payload(outcome="positive"), {"candidate-a"}),
                        validate_observation(payload(outcome="negative", endpoint_type="safety", independent_replication=True), {"candidate-a"}),
                        validate_observation(payload(candidate_id="candidate-b"), {"candidate-b"})]
        before = copy.deepcopy(observations)
        summary = summarize_feedback(observations, "candidate-a")
        self.assertEqual(summary["counts"]["total"], 2)
        self.assertEqual(summary["counts"]["positive"], 1)
        self.assertEqual(summary["counts"]["negative"], 1)
        self.assertEqual(summary["counts"]["independent_replications"], 1)
        self.assertIn("安全性", summary["next_action"])
        self.assertTrue(any("不一致" in gap for gap in summary["evidence_gaps"]))
        self.assertFalse(summary["affects_ranking"])
        self.assertFalse(summary["human_lifespan_demonstrated"])
        self.assertEqual(observations, before)
        empty = summarize_feedback(observations, "missing")
        self.assertEqual(empty["counts"]["total"], 0)
        self.assertTrue(empty["evidence_gaps"])


if __name__ == "__main__":
    unittest.main()
