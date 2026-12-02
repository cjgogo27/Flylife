"""Local HTTP application; no framework, API keys, or external services required."""
from __future__ import annotations

import argparse
import copy
import json
import mimetypes
import re
import socket
import threading
import time
import urllib.parse
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from .engine import default_policy, evaluate_policy, evolve, rank_candidates
from .drugage import query_catalog
from .feedback import summarize_feedback, validate_observation
from .research import build_dossier, search_literature
from .storage import Store, WorkspaceLease, digest, utcnow

ROOT = Path(__file__).resolve().parent.parent


def bounded_integer(value, name, low, high):
    if isinstance(value, bool) or not isinstance(value, int) or not low <= value <= high:
        raise ValueError(f"{name} 须为 {low}–{high} 的整数。")
    return value


class Application:
    def __init__(self, root=ROOT, database=None):
        self.root = Path(root)
        self.seed = json.loads((self.root / "data" / "seed.json").read_text(encoding="utf-8-sig"))
        self._validate_seed()
        self.dataset_hash = digest(self.seed)
        database_path = Path(database or self.root / "runtime" / "lab.sqlite3")
        self.lease = WorkspaceLease(database_path.with_suffix(".lock"))
        self.store = Store(database_path)
        self.store.init_policy(default_policy())
        self.store.recover_interrupted()
        self.lock = threading.RLock()
        self.active = None
        self.stop_event = None
        self.worker = None

    def _validate_seed(self):
        sources = self.seed.get("sources", [])
        source_ids = [s["id"] for s in sources]
        if len(set(source_ids)) != len(source_ids):
            raise ValueError("证据来源 ID 重复。")
        candidate_ids = set()
        for candidate in self.seed.get("candidates", []):
            if candidate["id"] in candidate_ids:
                raise ValueError("候选 ID 重复。")
            candidate_ids.add(candidate["id"])
            if not candidate.get("evidence_ids") or not set(candidate["evidence_ids"]) <= set(source_ids):
                raise ValueError(f"候选 {candidate['id']} 引用不完整。")
            if candidate.get("human_lifespan_demonstrated") is not False:
                raise ValueError("种子库不能声称已证明人体延寿。")

    def ranked(self, policy=None):
        policy = policy or self.store.current_policy()["policy"]
        source_map = {s["id"]: s for s in self.seed["sources"]}
        candidates = [{**c, "sources": [source_map[s] for s in c["evidence_ids"]]} for c in self.seed["candidates"]]
        return rank_candidates(candidates, policy)

    def state(self):
        with self.lock:
            policy = self.store.current_policy()
            runs = self.store.runs()
            accepted = sum(int((r.get("result") or {}).get("summary", {}).get("accepted", 0)) for r in runs)
            # Engine event schema is also the canonical source for acceptance counts.
            accepted_events = sum(sum(bool(h.get("accepted")) for h in r.get("history", [])) for r in runs)
            metrics = evaluate_policy(policy["policy"], split="dev")
            return {"app": "Longevity Lab", "version": "0.1.0", "candidates": self.ranked(policy["policy"]), "sources": self.seed["sources"], "projects": self.seed.get("projects", []), "runs": runs, "policy": policy["policy"], "policy_info": policy, "metrics": metrics, "stats": {"candidates": len(self.seed["candidates"]), "sources": len(self.seed["sources"]), "runs": len(runs), "accepted": max(accepted, accepted_events), "policy_version": policy["version"], "benchmark_score": metrics.get("score", 0), "dossiers": len(self.store.dossiers())}, "active_run": copy.deepcopy(self.active), "dataset_hash": self.dataset_hash, "dataset_updated_at": self.seed.get("updated_at"), "audit": self.store.verify_audit(), "mode": "bounded_policy_evolution", "model_enabled": False, "notice": "研究优先级与合成基准分数不代表人体疗效；系统不提供用药方案。"}

    def start_run(self, iterations=32, seed=42):
        iterations = bounded_integer(iterations, "iterations", 1, 500)
        seed = bounded_integer(seed, "seed", 0, 2**32 - 1)
        with self.lock:
            if self.active is not None:
                raise RuntimeError("已有迭代正在运行，请先停止或等待完成。")
            current = self.store.current_policy()
            run = {"id": uuid.uuid4().hex[:12], "created_at": utcnow(), "status": "running", "iterations": iterations, "seed": seed, "completed": 0, "history": [], "events": [], "result": None, "initial_policy": current["policy"], "initial_version": current["version"], "dataset_hash": self.dataset_hash}
            self.store.save_run(run)
            self.store.audit("run_started", {"id": run["id"], "iterations": iterations, "seed": seed, "dataset_hash": self.dataset_hash, "policy_hash": current["hash"]})
            self.active = run
            self.stop_event = threading.Event()
            self.worker = threading.Thread(target=self._evolve, args=(run, self.stop_event), daemon=True, name=f"evolution-{run['id']}")
            self.worker.start()
            return copy.deepcopy(run)

    def _evolve(self, run, stop_event):
        started = time.monotonic()
        def callback(event):
            with self.lock:
                run["history"].append(copy.deepcopy(event))
                run["events"] = run["history"]
                run["completed"] = max(run["completed"], int(event.get("iteration", len(run["history"]))))
                self.store.save_run(run)
        try:
            result = evolve(iterations=run["iterations"], seed=run["seed"], initial_policy=run["initial_policy"], callback=callback, stop_event=stop_event)
            with self.lock:
                run["result"] = result
                run["history"] = result.get("history", run["history"])
                run["events"] = run["history"]
                run["completed"] = len(run["history"])
                run["status"] = "stopped" if stop_event.is_set() else "completed"
                champion = result["champion"]
                baseline = result["baseline"]
                improved = champion["metrics"].get("score", 0) > baseline["metrics"].get("score", 0) + 1e-10
                # A stopped run remains a report and does not replace the active policy.
                run["finished_at"] = utcnow()
                run["duration_seconds"] = round(time.monotonic() - started, 4)
                self.store.finalize_run(run, champion["policy"] if improved and not stop_event.is_set() else None)
        except Exception as exc:
            with self.lock:
                run.update(status="failed", error=f"{type(exc).__name__}: {exc}", finished_at=utcnow())
                self.store.save_run(run)
                self.store.audit("run_failed", {"id": run["id"], "error": run["error"]})
        finally:
            with self.lock:
                self.active = None
                self.stop_event = None

    def get_run(self, run_id):
        with self.lock:
            if self.active and self.active["id"] == run_id:
                return copy.deepcopy(self.active)
            return self.store.get_run(run_id)

    def stop_run(self, run_id):
        with self.lock:
            if self.active and self.active["id"] == run_id:
                self.stop_event.set()
                self.active["status"] = "stopping"
                return copy.deepcopy(self.active)
            run = self.store.get_run(run_id)
            if run is None:
                raise KeyError("运行记录不存在。")
            return run

    def rollback(self):
        with self.lock:
            if self.active:
                raise RuntimeError("请在迭代结束或停止后回滚。")
            return self.store.rollback()

    def dossier(self, candidate_id, retrieve=True):
        candidate = next((c for c in self.seed["candidates"] if c["id"] == candidate_id), None)
        if not candidate:
            raise KeyError("候选不存在。")
        retrieved = None
        error = None
        if retrieve:
            try:
                retrieved = search_literature(f"{candidate['name']} AND (aging OR longevity OR lifespan)", self.store)
            except Exception as exc:
                error = f"实时检索未完成：{type(exc).__name__}。计划仍引用本地已核验文献。"
        dossier = build_dossier(candidate, self.seed["sources"], retrieved, error)
        dossier["external_feedback"] = summarize_feedback(self.store.observations(candidate_id), candidate_id)
        self.store.save_dossier(dossier)
        return dossier

    def add_observation(self, payload):
        observation = validate_observation(payload, {c["id"] for c in self.seed["candidates"]})
        return self.store.save_observation(observation)

    def feedback(self, candidate_id=None):
        if candidate_id is not None and candidate_id not in {c["id"] for c in self.seed["candidates"]}:
            raise ValueError("未知候选。")
        observations = self.store.observations(candidate_id)
        return {"observations": observations, "summary": summarize_feedback(observations, candidate_id) if candidate_id else None}

    def export(self):
        state = self.state()
        return {"report_type": "longevity-research-prototype", "exported_at": utcnow(), "limitations": ["人工策展的有限证据集，不是系统综述。", "特征数值由人工启发式标注，不是临床效应量。", "进化基准是合成证据质量任务，不能验证药物发现能力或临床疗效。", "保留集只在单次运行末尾报告，不用于该次晋升；跨运行反复查看会削弱其独立性。", "仅改变受约束的策略参数和搜索参数，不进行通用代码自我重写。"], **state, "dossiers": self.store.dossiers(), "observations": self.store.observations(), "audit_log": self.store.audit_log()}

    def close(self):
        with self.lock:
            if self.stop_event:
                self.stop_event.set()
        if self.worker and self.worker is not threading.current_thread():
            self.worker.join(timeout=15)
            if self.worker.is_alive():
                raise RuntimeError("迭代线程尚未结束，数据库锁继续保留。")
        self.lease.close()


class Server(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = False

    def server_bind(self):
        if hasattr(socket, "SO_EXCLUSIVEADDRUSE"):
            self.socket.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        super().server_bind()


def make_handler(app):
    class Handler(BaseHTTPRequestHandler):
        server_version = "LongevityLab/0.1"

        def log_message(self, format, *args):
            print(f"[{utcnow()}] {self.address_string()} {format % args}")

        def _headers(self, status, content_type, size, attachment=None):
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(size))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header("Content-Security-Policy", "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data:; connect-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'self'")
            if attachment:
                self.send_header("Content-Disposition", f'attachment; filename="{attachment}"')
            self.end_headers()

        def _json(self, value, status=200, attachment=None):
            raw = json.dumps(value, ensure_ascii=False, allow_nan=False).encode("utf-8")
            self._headers(status, "application/json; charset=utf-8", len(raw), attachment)
            self.wfile.write(raw)

        def _trusted(self):
            host = self.headers.get("Host", "")
            allowed = {f"127.0.0.1:{self.server.server_port}", f"localhost:{self.server.server_port}"}
            if host not in allowed:
                return False
            origin = self.headers.get("Origin")
            return not origin or origin in {"http://" + h for h in allowed}

        def do_GET(self):
            if not self._trusted():
                return self._json({"error": "仅允许本机同源请求。"}, 403)
            url = urllib.parse.urlsplit(self.path)
            route = url.path
            try:
                if route == "/api/health":
                    return self._json({"ok": True, "version": "0.1.0", "mode": "local", "model_enabled": False})
                if route == "/api/state":
                    return self._json(app.state())
                if route == "/api/runs":
                    return self._json(app.store.runs())
                if re.fullmatch(r"/api/runs/[a-f0-9]{12}", route):
                    run = app.get_run(route.rsplit("/", 1)[1])
                    return self._json(run if run else {"error": "运行不存在。"}, 200 if run else 404)
                if route == "/api/dossiers":
                    return self._json(app.store.dossiers())
                if route == "/api/observations":
                    candidate_id = urllib.parse.parse_qs(url.query).get("candidate_id", [None])[0]
                    return self._json(app.feedback(candidate_id))
                if route == "/api/drugage":
                    query = urllib.parse.parse_qs(url.query).get("q", [""])[0]
                    if len(query) > 240:
                        raise ValueError("检索词最多 240 字符。")
                    return self._json(query_catalog(query, limit=100, path=app.root / "runtime" / "drugage.json"))
                if route == "/api/search":
                    query = urllib.parse.parse_qs(url.query).get("q", [""])[0]
                    return self._json(search_literature(query, app.store))
                if route == "/api/export":
                    return self._json(app.export(), attachment="longevity-research-report.json")
                if route == "/api/audit":
                    return self._json(app.store.verify_audit())
                if route.startswith("/api/"):
                    return self._json({"error": "API 不存在。"}, 404)
                relative = urllib.parse.unquote(route).lstrip("/") or "index.html"
                file_path = (app.root / "web" / relative).resolve()
                if not file_path.is_relative_to((app.root / "web").resolve()) or not file_path.is_file():
                    return self._json({"error": "文件不存在。"}, 404)
                raw = file_path.read_bytes()
                mime = mimetypes.guess_type(file_path.name)[0] or "application/octet-stream"
                if mime.startswith("text/") or mime in ("application/javascript", "application/json"):
                    mime += "; charset=utf-8"
                self._headers(200, mime, len(raw))
                self.wfile.write(raw)
            except ValueError as exc:
                self._json({"error": str(exc)}, 400)
            except (OSError, TimeoutError) as exc:
                self._json({"error": f"外部文献服务暂不可用：{type(exc).__name__}。本地功能仍可使用。"}, 502)
            except Exception as exc:
                self.log_error("request failed: %s", exc)
                self._json({"error": "请求失败，请查看本地日志。"}, 500)

        def do_POST(self):
            if not self._trusted():
                return self._json({"error": "仅允许本机同源请求。"}, 403)
            try:
                size = int(self.headers.get("Content-Length", "0"))
                if not 0 <= size <= 65536:
                    return self._json({"error": "请求体大小超出限制。"}, 413)
                if size and "application/json" not in self.headers.get("Content-Type", ""):
                    return self._json({"error": "请使用 application/json。"}, 415)
                body = json.loads(self.rfile.read(size) or b"{}")
                if not isinstance(body, dict):
                    raise ValueError("请求体必须是 JSON 对象。")
                route = urllib.parse.urlsplit(self.path).path
                if route == "/api/runs":
                    return self._json(app.start_run(body.get("iterations", 32), body.get("seed", 42)), 202)
                if re.fullmatch(r"/api/runs/[a-f0-9]{12}/stop", route):
                    return self._json(app.stop_run(route.split("/")[3]))
                if route == "/api/rollback":
                    return self._json(app.rollback())
                if route == "/api/dossiers":
                    if not isinstance(body.get("retrieve", True), bool):
                        raise ValueError("retrieve 必须是布尔值。")
                    return self._json(app.dossier(body.get("candidate_id"), body.get("retrieve", True)), 201)
                if route == "/api/observations":
                    return self._json(app.add_observation(body), 201)
                return self._json({"error": "API 不存在。"}, 404)
            except (ValueError, json.JSONDecodeError) as exc:
                self._json({"error": str(exc)}, 400)
            except KeyError as exc:
                self._json({"error": str(exc)}, 404)
            except RuntimeError as exc:
                self._json({"error": str(exc)}, 409)
            except Exception as exc:
                self.log_error("request failed: %s", exc)
                self._json({"error": "请求失败，请查看本地日志。"}, 500)
    return Handler


def serve(port=8791, database=None):
    app = Application(database=database)
    server = Server(("127.0.0.1", port), make_handler(app))
    print(f"Longevity Lab: http://127.0.0.1:{server.server_port}")
    print("研究原型 · Ctrl+C 停止 · 数据保存在 runtime/lab.sqlite3")
    try:
        server.serve_forever(poll_interval=.25)
    except KeyboardInterrupt:
        pass
    finally:
        app.close()
        server.server_close()
