import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from longevity.server import Application, ROOT
from longevity.research import search_literature
from integrations.openevolve_evaluator import evaluate, read_policy


class IntegrationTests(unittest.TestCase):
    def test_external_feedback_persists_deduplicates_and_never_changes_score(self):
        with tempfile.TemporaryDirectory() as directory:
            app = Application(database=Path(directory) / "db.sqlite3")
            try:
                before = app.ranked()
                candidate_id = before[0]["id"]
                payload = {"candidate_id": candidate_id, "source": {"title": "Software-test fixture; not a real study", "url": "https://example.org/study"}, "species": "Mus musculus", "endpoint_type": "safety", "outcome": "negative", "independent_replication": False, "summary": "Test-only observation, not evidence", "limitations": "Fabricated test fixture, never used in the delivered evidence database", "reviewer": "Test fixture"}
                app.add_observation(payload)
                with self.assertRaises(ValueError):
                    app.add_observation(payload)
                summary = app.feedback(candidate_id)["summary"]
                self.assertEqual(summary["counts"]["negative"], 1)
                self.assertEqual(before, app.ranked())
                self.assertEqual(app.dossier(candidate_id, retrieve=False)["external_feedback"]["counts"]["total"], 1)
                self.assertEqual(len(app.export()["observations"]), 1)
                self.assertTrue(app.store.verify_audit()["valid"])
            finally:
                app.close()

    def test_model_proposal_is_parsed_without_execution(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "proposal.py"
            marker = Path(directory) / "executed.txt"
            path.write_text(f"from pathlib import Path\nPath({str(marker)!r}).write_text('bad')", encoding="utf-8")
            self.assertEqual(evaluate(path)["combined_score"], 0)
            self.assertFalse(marker.exists())
            self.assertGreater(evaluate(ROOT / "integrations" / "initial_policy.py")["combined_score"], 0)

    def test_retrieved_paper_is_unreviewed_and_retraction_flag_retained(self):
        fixture = {"hitCount": 1, "resultList": {"result": [{"title": "<b>Example</b> &amp; test", "id": "123", "source": "MED", "doi": "10.1000/test", "abstractText": "<p>Summary</p>", "isRetracted": "Y"}]}}
        with patch("longevity.research.fetch_json", return_value=fixture) as fetch:
            result = search_literature("example", limit=2)
            self.assertNotIn("sort=", fetch.call_args.args[0])
        paper = result["results"][0]
        self.assertEqual(paper["title"], "Example  & test")
        self.assertEqual(paper["review_status"], "unreviewed")
        self.assertTrue(paper["is_retracted"])


if __name__ == "__main__":
    unittest.main()
