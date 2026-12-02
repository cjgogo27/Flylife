"""Local application and actual HTTP integration tests; no external network calls."""
import copy
import http.client
import json
from pathlib import Path
import tempfile
import threading
import unittest
from unittest.mock import patch

from longevity.engine import evolve
from longevity.server import Application, ROOT, Server, make_handler


class ApplicationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.database = Path(self.temporary.name) / "lab.sqlite3"
        self.app = Application(root=ROOT, database=self.database)

    def tearDown(self):
        self.app.close()
        self.temporary.cleanup()

    def join_worker(self):
        self.app.worker.join(timeout=5)
        self.assertFalse(self.app.worker.is_alive(), "background run did not finish")

    def test_completed_run_persists_champion_and_survives_restart(self):
        original = self.app.store.current_policy()
        run = self.app.start_run(iterations=12, seed=42)
        self.join_worker()
        saved = self.app.get_run(run["id"])
        self.assertEqual(saved["status"], "completed")
        self.assertEqual(saved["completed"], 12)
        self.assertEqual(saved["result"]["summary"]["iterations_completed"], 12)
        self.assertGreater(saved["result"]["champion"]["metrics"]["score"], saved["result"]["baseline"]["metrics"]["score"])
        active = self.app.store.current_policy()
        self.assertGreater(active["version"], original["version"])
        self.assertEqual(active["policy"], saved["result"]["champion"]["policy"])
        self.assertEqual(saved["promoted_version"], active["version"])
        self.assertTrue(self.app.store.verify_audit()["valid"])
        self.app.close()
        self.app = Application(root=ROOT, database=self.database)
        self.assertEqual(self.app.store.current_policy()["policy"], active["policy"])
        self.assertEqual(self.app.get_run(run["id"])["status"], "completed")

    def test_cancel_and_overlap_are_serialized_without_promotion(self):
        original = self.app.store.current_policy()
        ready = threading.Event()
        improved_result = evolve(iterations=6, seed=42)
        def waiting_evolve(*, stop_event, **kwargs):
            ready.set()
            if not stop_event.wait(timeout=5):
                raise RuntimeError("test stop did not arrive")
            return copy.deepcopy(improved_result)
        with patch("longevity.server.evolve", side_effect=waiting_evolve):
            run = self.app.start_run(iterations=6)
            self.assertTrue(ready.wait(timeout=3))
            with self.assertRaises(RuntimeError):
                self.app.start_run(iterations=6)
            with self.assertRaises(RuntimeError):
                self.app.rollback()
            self.app.stop_run(run["id"])
            self.join_worker()
        saved = self.app.get_run(run["id"])
        self.assertEqual(saved["status"], "stopped")
        self.assertIsNone(saved["promoted_version"])
        self.assertEqual(self.app.store.current_policy(), original)
        self.assertIsNone(self.app.active)

    def test_invalid_iteration_seed_and_missing_run(self):
        for value in [0, 501, True, "10", 3.5]:
            with self.assertRaises(ValueError):
                self.app.start_run(iterations=value)
        for value in [-1, 2**32, True, "42"]:
            with self.assertRaises(ValueError):
                self.app.start_run(seed=value)
        with self.assertRaises(KeyError):
            self.app.stop_run("ffffffffffff")
        self.assertIsNone(self.app.get_run("ffffffffffff"))

    def test_process_lease_prevents_duplicate_application(self):
        with self.assertRaises((RuntimeError, OSError)):
            duplicate = Application(root=ROOT, database=self.database)
            duplicate.close()

    def test_offline_dossier_is_persisted_and_export_is_explicit(self):
        candidate_id = self.app.seed["candidates"][0]["id"]
        with patch("longevity.server.search_literature") as search:
            dossier = self.app.dossier(candidate_id, retrieve=False)
        search.assert_not_called()
        self.assertEqual(dossier["candidate_id"], candidate_id)
        self.assertTrue(dossier["evidence"])
        self.assertEqual(len(self.app.store.dossiers()), 1)
        exported = self.app.export()
        self.assertEqual(exported["report_type"], "longevity-research-prototype")
        self.assertTrue(exported["limitations"])
        self.assertTrue(all(candidate["human_lifespan_demonstrated"] is False for candidate in exported["candidates"]))


class HttpTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.app = Application(root=ROOT, database=Path(self.temporary.name) / "http.sqlite3")
        handler = make_handler(self.app)
        handler.log_message = lambda *args: None
        self.server = Server(("127.0.0.1", 0), handler)
        self.thread = threading.Thread(target=self.server.serve_forever, kwargs={"poll_interval": 0.01}, daemon=True)
        self.thread.start()

    def tearDown(self):
        self.server.shutdown()
        self.server.server_close()
        self.thread.join(timeout=3)
        self.app.close()
        self.temporary.cleanup()

    def request(self, path, method="GET", body=None, headers=None):
        request_headers = dict(headers or {})
        if isinstance(body, (dict, list)):
            body = json.dumps(body).encode()
            request_headers.setdefault("Content-Type", "application/json")
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=5)
        try:
            connection.request(method, path, body=body, headers=request_headers)
            response = connection.getresponse()
            data = response.read()
            parsed = json.loads(data) if "application/json" in response.getheader("Content-Type", "") else data
            return response.status, dict(response.getheaders()), parsed
        finally:
            connection.close()

    def test_health_state_and_security_headers(self):
        status, headers, body = self.request("/api/health")
        self.assertEqual(status, 200)
        self.assertTrue(body["ok"])
        self.assertEqual(headers["X-Content-Type-Options"], "nosniff")
        self.assertIn("frame-ancestors 'none'", headers["Content-Security-Policy"])
        status, _, body = self.request("/api/state")
        self.assertEqual(status, 200)
        self.assertTrue(body["candidates"])
        self.assertEqual(body["stats"]["runs"], 0)

    def test_cross_origin_and_untrusted_host_rejected(self):
        for headers in [{"Origin": "https://untrusted.example"}, {"Host": "attacker.example"}, {"Origin": "null"}]:
            self.assertEqual(self.request("/api/state", headers=headers)[0], 403)
            self.assertEqual(self.request("/api/runs", "POST", {}, headers)[0], 403)

    def test_path_traversal_and_missing_resources_rejected(self):
        for path in ["/../data/seed.json", "/%2e%2e/data/seed.json", "/api/runs/ffffffffffff", "/api/not-real"]:
            self.assertEqual(self.request(path)[0], 404)

    def test_bad_request_bodies_and_inputs(self):
        self.assertEqual(self.request("/api/runs", "POST", b"{bad", {"Content-Type": "application/json"})[0], 400)
        self.assertEqual(self.request("/api/runs", "POST", [1, 2])[0], 400)
        self.assertEqual(self.request("/api/runs", "POST", "{}", {"Content-Type": "text/plain"})[0], 415)
        self.assertEqual(self.request("/api/runs", "POST", b"", {"Content-Type": "application/json", "Content-Length": "65537"})[0], 413)
        self.assertEqual(self.request("/api/runs", "POST", {"iterations": True})[0], 400)
        self.assertEqual(self.request("/api/dossiers", "POST", {"candidate_id": "missing", "retrieve": False})[0], 404)
        self.assertEqual(self.request("/api/dossiers", "POST", {"retrieve": "false"})[0], 400)

    def test_http_offline_dossier_and_downloadable_export(self):
        candidate_id = self.app.seed["candidates"][0]["id"]
        with patch("longevity.server.search_literature") as search:
            status, _, dossier = self.request("/api/dossiers", "POST", {"candidate_id": candidate_id, "retrieve": False})
        search.assert_not_called()
        self.assertEqual(status, 201)
        self.assertEqual(dossier["candidate_id"], candidate_id)
        status, headers, report = self.request("/api/export")
        self.assertEqual(status, 200)
        self.assertIn("attachment", headers["Content-Disposition"])
        self.assertEqual(len(report["dossiers"]), 1)
        self.assertTrue(report["audit"]["valid"])


if __name__ == "__main__":
    unittest.main()
