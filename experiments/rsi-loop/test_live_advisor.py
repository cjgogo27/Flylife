"""Shadow-adviser fixtures. All external calls are replaced by deterministic local functions."""

from contextlib import closing
import json
import sqlite3
import unittest

from live_advisor import poll
import test_live


class ShadowTests(unittest.TestCase):
    setUp = test_live.FeedbackTests.setUp
    tick = test_live.FeedbackTests.tick
    orders = test_live.FeedbackTests.orders
    rows = test_live.FeedbackTests.rows
    submit = test_live.FeedbackTests.submit

    def make_provider(self, calls):
        def offline(prompt, model):
            info = json.loads(prompt.split("Data: ", 1)[1])
            self.assertNotIn("DONOR", prompt)
            self.assertNotIn("vicinal", prompt)
            self.assertNotIn("fixture.txt", prompt)
            self.assertNotIn("source_ref", prompt)
            ids = sorted(info["candidate_similarities"])
            self.assertTrue(all(x.startswith("C") and len(x) == 3 for x in ids))
            calls.append(info)
            reply = {
                "predictions": [
                    dict(id=k, mean_difference_pp=10 - i) for i, k in enumerate(ids)
                ],
                "rationale": "offline fixture",
            }
            return model, reply

        return offline

    def test_cap_prospective_scores_and_privacy(self):
        calls = []
        provider = self.make_provider(calls)

        def check():
            return poll(self.state, "fixture-model", provider)

        self.assertEqual(check()["reserved_attempts"], 0)
        self.submit(self.rows(["DONOR-A"]))
        self.assertEqual(check()["reserved_attempts"], 0)
        self.submit(self.rows(["DONOR-B"]))
        first = (self.state / "work_orders.csv").read_bytes()
        self.assertEqual(check()["outcomes"], {"sealed": 1})
        self.assertEqual(check()["reserved_attempts"], 1)
        self.assertEqual((self.state / "work_orders.csv").read_bytes(), first)
        for n in (2, 3, 4):
            self.submit(self.rows(["DONOR-A", "DONOR-B"]))
            summary = check()
            scores = summary["scores"][n]
            self.assertEqual(scores["n_scored"], 2)
            self.assertEqual(scores["shadow"]["comparable_pairs"], 1)
            self.assertGreaterEqual(scores["fixed_policy"]["mae_pp"], 0)
        self.assertEqual(len(calls), 3)
        self.assertEqual(calls[0]["prior_scoring"], [])
        self.assertEqual(len(calls[2]["prior_scoring"]), 2)
        self.assertTrue(summary["campaign_complete"])
        self.assertEqual(check()["reserved_attempts"], 3)

    def test_wrong_model_and_no_automatic_retry(self):
        self.submit(self.rows(["DONOR-A", "DONOR-B"]))

        def bad(prompt, model):
            return "unexpected-alias", {}

        s = poll(self.state, "fixture-model", bad)
        self.assertEqual(s["outcomes"], {"failed_ValueError": 1})

        def never(*a):
            raise AssertionError("No retry expected")

        self.assertEqual(
            poll(self.state, "fixture-model", never)["reserved_attempts"], 1
        )

    def test_early_observation_and_inflight_reveal(self):
        self.submit(self.rows(["DONOR-A", "DONOR-B"]))

        def too_late(p, m):
            self.submit(self.rows(["DONOR-A"]))
            return self.make_provider([])(p, m)

        self.assertEqual(
            poll(self.state, "fixture-model", too_late)["outcomes"],
            {"late_excluded": 1},
        )
        self.submit(self.rows(["DONOR-B"]))
        self.submit(self.rows(["DONOR-A"]))

        def never(*a):
            raise AssertionError("Known observation must block dispatch")

        state = poll(self.state, "fixture-model", never)
        self.assertEqual(state["reserved_attempts"], 1)
        self.assertEqual(state["scores"], {})
        with closing(sqlite3.connect(self.state / "shadow.sqlite")) as db:
            self.assertIsNone(db.execute("SELECT reply FROM outcome").fetchone()[0])


if __name__ == "__main__":
    unittest.main()
