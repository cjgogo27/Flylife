"""Isolated live-loop regression tests; all observations are invented software fixtures."""

import csv
import sqlite3
from contextlib import closing
import tempfile
import unittest
from pathlib import Path

from inbox import FORM, REQUEST, save_csv
from live_step import DEFAULT, rank_next, run

DATA = Path(__file__).resolve().parent / "data"


class FeedbackTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.state = self.root / "state"
        self.source = self.root / "sources"
        self.source.mkdir()
        (self.source / "fixture.txt").write_text(
            "Synthetic software fixture only.", encoding="utf-8"
        )
        self.tick()

    def tick(self, path=None, min_units=2):
        return run(DATA, self.state, DEFAULT, min_units, 2, self.source, path)

    def orders(self):
        with (self.state / "work_orders.csv").open(encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f))

    def rows(self, donors, rep="A"):
        results = []
        for i, order in enumerate(self.orders()):
            for d in donors:
                mid = f"{order['id']}/{d}/{rep}"
                results.append(
                    dict(
                        {k: order[k] for k in REQUEST},
                        donor_id=d,
                        replicate_id=rep,
                        measurement_id=mid,
                        candidate_value=str(20 + i),
                        control_value="10",
                        source_ref="fixture.txt",
                        source_locator=mid,
                        qc_status="pass",
                    )
                )
        return results

    def submit(self, rows, filename="return.csv"):
        path = self.root / filename
        save_csv(path, FORM, rows)
        return self.tick(path)

    def test_complete_four_rounds_and_replay(self):
        self.assertEqual(
            {r["id"] for r in self.orders()}, {"vicinal_cis_at", "vicinal_trans_at"}
        )
        self.assertEqual(self.tick()["raw_measurements"], 0)
        first = self.rows(["D1"])
        result = self.submit(first)
        self.assertEqual(
            (result["round"], result["raw_measurements"], result["shared_donors"]),
            (1, 2, 1),
        )
        self.assertEqual(self.submit(list(reversed(first)))["raw_measurements"], 2)
        technical = self.submit(self.rows(["D1"], rep="B"))
        self.assertEqual(
            (technical["round"], technical["measured_candidate_donor_pairs"]), (1, 2)
        )
        second = self.submit(self.rows(["D2"]))
        self.assertEqual(
            (second["round"], second["rounds_closed"], second["raw_measurements"]),
            (2, 1, 6),
        )
        self.assertFalse(
            set(second["pending_candidates"]) & {"vicinal_cis_at", "vicinal_trans_at"}
        )
        # Matched sample count alone would mishandle this different donor panel.
        foreign = self.submit(self.rows(["D3", "D4"]))
        self.assertEqual((foreign["round"], foreign["shared_donors"]), (2, 0))
        for active_round in (2, 3, 4):
            measured = self.submit(self.rows(["D1", "D2"]))
            self.assertEqual(measured["rounds_closed"], active_round)
        self.assertEqual(measured["state"], "catalog_exhausted")
        self.assertEqual(self.orders(), [])
        self.assertEqual(self.tick()["round"], 4)
        # Source-row IDs can be reimported from another file without doubling evidence.
        retry = self.submit(first, "replay.csv")
        self.assertEqual(retry["raw_measurements"], measured["raw_measurements"])

    def test_conflicts_and_bad_records_roll_back_whole_file(self):
        original = self.rows(["D1"])[0]
        self.assertEqual(self.submit([original])["raw_measurements"], 1)
        good = self.rows(["D2"])[0]
        for changes in [
            {"candidate_value": "100"},
            {"measurement_id": "new-id-for-same-replicate"},
            {"source_ref": ""},
            {"source_ref": "../outside.txt"},
            {"endpoint": "different"},
            {"qc_status": "fail"},
            {"candidate_value": "nan"},
            {"control_value": "inf"},
            {"source_locator": ""},
            {"control": "unmatched"},
        ]:
            with self.subTest(changes=changes):
                result = self.submit([good, dict(original, **changes)])
                self.assertTrue(result["ingest_errors"])
                self.assertEqual(result["raw_measurements"], 1)
        self.assertEqual(self.submit([original])["raw_measurements"], 1)
        with self.assertRaisesRegex(ValueError, "Campaign config"):
            self.tick(min_units=3)
        with closing(sqlite3.connect(self.state / "live.sqlite")) as con:
            self.assertEqual(
                len(con.execute("SELECT local_artifact_sha256 FROM obs").fetchone()[0]),
                64,
            )

    def test_incoming_batch_and_evidence_response(self):
        back = self.state / "incoming" / "batch.csv"
        save_csv(back, FORM, self.rows(["D1", "D2"]))
        self.assertEqual(self.tick()["rounds_closed"], 1)
        self.assertEqual(self.tick()["raw_measurements"], 4)
        with (self.state / "rounds.csv").open(encoding="utf-8", newline="") as f:
            rounds = list(csv.DictReader(f))
        self.assertIn("training_snapshot", rounds[1]["decision"])
        keys = {"a": {1, 2}, "b": {3, 4}, "c": {1, 2, 5}, "d": {3, 4, 6}}
        for outcomes, desired in [({"a": 5, "b": -5}, "c"), ({"a": -5, "b": 5}, "d")]:
            chosen, _ = rank_next(keys, outcomes, keys, 2)
            self.assertEqual(chosen[0], desired)


if __name__ == "__main__":
    unittest.main()
