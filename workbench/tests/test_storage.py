"""Persistence regressions, including interrupted writes and branch rollback."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from longevity.engine import default_policy
from longevity.storage import Store, canonical, digest, utcnow


class StorageTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.database = Path(self.temporary.name) / "lab.sqlite3"
        self.store = Store(self.database)
        self.store.init_policy(default_policy())

    def tearDown(self):
        self.temporary.cleanup()

    def run_record(self, status="completed"):
        return {"id": "012345abcdef", "created_at": utcnow(), "status": status,
                "initial_version": self.store.current_policy()["version"],
                "initial_policy": default_policy(), "history": [], "events": [],
                "result": {"summary": {"accepted": 1}, "champion": {"policy": default_policy()}, "history": []}}

    def test_initialization_is_idempotent_and_policy_survives_reopen(self):
        first = self.store.current_policy()
        self.store.init_policy(default_policy())
        reopened = Store(self.database)
        self.assertEqual(reopened.current_policy(), first)
        self.assertTrue(reopened.verify_audit()["valid"])

    def test_rollback_follows_parent_after_branch_not_numeric_previous(self):
        initial_version = self.store.current_policy()["version"]
        policy = default_policy()
        policy["weights"]["risk"] = 1.2
        abandoned = self.store.promote(policy, "branch-a")
        self.assertEqual(self.store.rollback()["version"], initial_version)
        policy["weights"]["risk"] = 1.4
        branch = self.store.promote(policy, "branch-b")
        self.assertGreater(branch, abandoned)
        self.assertEqual(self.store.rollback()["version"], initial_version)
        with self.assertRaises(ValueError):
            self.store.rollback()
        self.assertTrue(self.store.verify_audit()["valid"])

    def test_finalize_persists_result_policy_and_journal_together(self):
        run = self.run_record()
        policy = default_policy()
        policy["weights"]["replication"] = 1.25
        run["result"]["champion"]["policy"] = policy
        self.store.finalize_run(run, promote_policy=policy)
        saved = self.store.get_run(run["id"])
        current = self.store.current_policy()
        self.assertEqual(saved["status"], "completed")
        self.assertEqual(saved["promoted_version"], current["version"])
        self.assertEqual(current["policy"], policy)
        self.assertTrue(any(row["kind"] == "run_finished" for row in self.store.audit_log()))
        self.assertTrue(self.store.verify_audit()["valid"])

    def test_finalize_failure_rolls_back_policy_run_and_journal(self):
        run = self.run_record()
        original = self.store.current_policy()
        journal_before = self.store.audit_log()
        original_audit = self.store.audit
        def fail_final_audit(kind, payload, db=None):
            if kind == "run_finished":
                raise RuntimeError("injected audit failure")
            return original_audit(kind, payload, db)
        policy = default_policy()
        policy["weights"]["replication"] = 1.4
        with patch.object(self.store, "audit", side_effect=fail_final_audit):
            with self.assertRaisesRegex(RuntimeError, "injected audit failure"):
                self.store.finalize_run(run, promote_policy=policy)
        self.assertEqual(self.store.current_policy(), original)
        self.assertIsNone(self.store.get_run(run["id"]))
        self.assertEqual(self.store.audit_log(), journal_before)

    def test_finalize_without_promotion_does_not_change_policy(self):
        original = self.store.current_policy()
        run = self.run_record("stopped")
        self.store.finalize_run(run)
        self.assertEqual(self.store.current_policy(), original)
        self.assertIsNone(self.store.get_run(run["id"])["promoted_version"])

    def test_current_policy_rejects_artifact_hash_mismatch(self):
        with self.store.connection() as db:
            policy = default_policy()
            policy["weights"]["risk"] = 1.5
            db.execute("UPDATE versions SET policy=?", (canonical(policy),))
        with self.assertRaises(ValueError):
            self.store.current_policy()

    def test_audit_detects_payload_tampering(self):
        self.store.audit("test_event", {"value": 1})
        self.assertTrue(self.store.verify_audit()["valid"])
        with self.store.connection() as db:
            db.execute("UPDATE audit SET payload=? WHERE kind='test_event'", (canonical({"value": 2}),))
        self.assertFalse(self.store.verify_audit()["valid"])

    def test_recovery_preserves_partial_history_without_promoting(self):
        original = self.store.current_policy()
        run = self.run_record("running")
        run["history"] = [{"iteration": 1, "accepted": False}]
        self.store.save_run(run)
        self.store.recover_interrupted()
        saved = self.store.get_run(run["id"])
        self.assertEqual(saved["status"], "interrupted")
        self.assertEqual(saved["history"], run["history"])
        self.assertEqual(self.store.current_policy(), original)


if __name__ == "__main__":
    unittest.main()
