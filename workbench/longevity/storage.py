"""Small transactional journal. Policies and run artifacts survive restarts."""
from __future__ import annotations

import hashlib
import json
import sqlite3
import os
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path


def utcnow():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def canonical(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


class WorkspaceLease:
    """OS-held one-byte lock prevents two app instances owning one journal."""
    def __init__(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        self.handle = path.open("a+b")
        self.handle.seek(0, 2)
        if not self.handle.tell():
            self.handle.write(b"0")
            self.handle.flush()
        self.handle.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(self.handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(self.handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            self.handle.close()
            raise RuntimeError("该数据库已被另一个工作台或命令占用。请使用运行中的页面，或通过 --database 指定另一个文件。") from None

    def close(self):
        if not self.handle.closed:
            self.handle.seek(0)
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(self.handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl
                fcntl.flock(self.handle.fileno(), fcntl.LOCK_UN)
            self.handle.close()


class Store:
    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.connection() as db:
            db.executescript("""
                PRAGMA journal_mode=WAL;
                CREATE TABLE IF NOT EXISTS runs (id TEXT PRIMARY KEY, created_at TEXT NOT NULL, payload TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS versions (id INTEGER PRIMARY KEY AUTOINCREMENT, created_at TEXT NOT NULL, run_id TEXT, policy TEXT NOT NULL, hash TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS settings (key TEXT PRIMARY KEY, value TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS audit (seq INTEGER PRIMARY KEY AUTOINCREMENT, created_at TEXT NOT NULL, kind TEXT NOT NULL, payload TEXT NOT NULL, previous_hash TEXT NOT NULL, hash TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS dossiers (id TEXT PRIMARY KEY, created_at TEXT NOT NULL, payload TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS cache (key TEXT PRIMARY KEY, created_at TEXT NOT NULL, payload TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS observations (id TEXT PRIMARY KEY, created_at TEXT NOT NULL, candidate_id TEXT NOT NULL, fingerprint TEXT UNIQUE NOT NULL, payload TEXT NOT NULL);
            """)
            columns = {r[1] for r in db.execute("PRAGMA table_info(versions)")}
            if "parent_version" not in columns:
                db.execute("ALTER TABLE versions ADD COLUMN parent_version INTEGER")
                # Recover ancestry of any pre-release journal using recorded run inputs.
                for row in db.execute("SELECT id,run_id FROM versions WHERE id > 1"):
                    run = db.execute("SELECT payload FROM runs WHERE id=?", (row["run_id"],)).fetchone()
                    parent = json.loads(run[0]).get("initial_version") if run else None
                    if parent:
                        db.execute("UPDATE versions SET parent_version=? WHERE id=?", (parent, row["id"]))

    @contextmanager
    def connection(self):
        db = sqlite3.connect(self.path, timeout=15)
        db.row_factory = sqlite3.Row
        try:
            with db:
                yield db
        finally:
            db.close()

    def audit(self, kind, payload, db=None):
        if db is None:
            with self.connection() as conn:
                return self.audit(kind, payload, conn)
        db.execute("UPDATE settings SET value=value WHERE key='active_version'")
        prev = db.execute("SELECT hash FROM audit ORDER BY seq DESC LIMIT 1").fetchone()
        previous = prev[0] if prev else "0" * 64
        timestamp = utcnow()
        hash_value = digest({"created_at": timestamp, "kind": kind, "payload": payload, "previous_hash": previous})
        db.execute("INSERT INTO audit(created_at,kind,payload,previous_hash,hash) VALUES(?,?,?,?,?)", (timestamp, kind, canonical(payload), previous, hash_value))
        return hash_value

    def init_policy(self, policy):
        with self.connection() as db:
            if db.execute("SELECT value FROM settings WHERE key='active_version'").fetchone() is None:
                self._add_policy(db, policy, None)

    def _add_policy(self, db, policy, run_id):
        parent = db.execute("SELECT value FROM settings WHERE key='active_version'").fetchone()
        parent_version = int(parent[0]) if parent else None
        cursor = db.execute("INSERT INTO versions(created_at,run_id,policy,hash,parent_version) VALUES(?,?,?,?,?)", (utcnow(), run_id, canonical(policy), digest(policy), parent_version))
        version = cursor.lastrowid
        db.execute("INSERT OR REPLACE INTO settings(key,value) VALUES('active_version',?)", (str(version),))
        self.audit("policy_promoted", {"version": version, "parent_version": parent_version, "run_id": run_id, "policy_hash": digest(policy)}, db)
        return version

    def promote(self, policy, run_id):
        with self.connection() as db:
            return self._add_policy(db, policy, run_id)

    def current_policy(self):
        with self.connection() as db:
            row = db.execute("SELECT v.* FROM versions v JOIN settings s ON v.id=CAST(s.value AS INTEGER) WHERE s.key='active_version'").fetchone()
            policy = json.loads(row["policy"])
            if digest(policy) != row["hash"]:
                raise ValueError("策略快照的哈希校验失败，已阻止使用。")
            return {"version": row["id"], "parent_version": row["parent_version"], "policy": policy, "hash": row["hash"], "created_at": row["created_at"]}

    def rollback(self):
        with self.connection() as db:
            db.execute("UPDATE settings SET value=value WHERE key='active_version'")
            active = int(db.execute("SELECT value FROM settings WHERE key='active_version'").fetchone()[0])
            row = db.execute("SELECT p.* FROM versions v JOIN versions p ON p.id=v.parent_version WHERE v.id=?", (active,)).fetchone()
            if not row:
                raise ValueError("已经是初始策略，没有更早版本。")
            if digest(json.loads(row["policy"])) != row["hash"]:
                raise ValueError("目标策略快照哈希校验失败，已阻止回滚。")
            db.execute("UPDATE settings SET value=? WHERE key='active_version'", (str(row["id"]),))
            self.audit("policy_rollback", {"from_version": active, "to_version": row["id"]}, db)
            return {"version": row["id"], "policy": json.loads(row["policy"])}

    def save_run(self, run):
        with self.connection() as db:
            db.execute("INSERT OR REPLACE INTO runs VALUES(?,?,?)", (run["id"], run["created_at"], canonical(run)))

    def finalize_run(self, run, promote_policy=None):
        """Completion, optional policy change, and audit are one transaction."""
        finished = dict(run)
        with self.connection() as db:
            db.execute("UPDATE settings SET value=value WHERE key='active_version'")
            finished["promoted_version"] = self._add_policy(db, promote_policy, finished["id"]) if promote_policy is not None else None
            db.execute("INSERT OR REPLACE INTO runs VALUES(?,?,?)", (finished["id"], finished["created_at"], canonical(finished)))
            self.audit("run_finished", {"id": finished["id"], "status": finished["status"], "result_hash": digest(finished.get("result")), "promoted_version": finished["promoted_version"]}, db)
        run.update(finished)
        return run

    def get_run(self, run_id):
        with self.connection() as db:
            row = db.execute("SELECT payload FROM runs WHERE id=?", (run_id,)).fetchone()
            return json.loads(row[0]) if row else None

    def runs(self, limit=100):
        with self.connection() as db:
            rows = db.execute("SELECT payload FROM runs ORDER BY created_at DESC, rowid DESC LIMIT ?", (limit,)).fetchall()
            return [json.loads(r[0]) for r in rows]

    def recover_interrupted(self):
        for run in self.runs(10000):
            if run.get("status") in ("running", "queued", "stopping"):
                run.update(status="interrupted", finished_at=utcnow(), error="进程中断；保留已保存记录，未晋升未完成的策略。")
                self.save_run(run)

    def save_dossier(self, dossier):
        with self.connection() as db:
            db.execute("INSERT INTO dossiers VALUES(?,?,?)", (dossier["id"], dossier["created_at"], canonical(dossier)))
            self.audit("dossier_created", {"id": dossier["id"], "candidate_id": dossier["candidate_id"], "hash": digest(dossier)}, db)

    def dossiers(self):
        with self.connection() as db:
            return [json.loads(r[0]) for r in db.execute("SELECT payload FROM dossiers ORDER BY created_at DESC LIMIT 100")]

    def save_observation(self, observation):
        fingerprint = digest({k: v for k, v in observation.items() if k not in {"id", "created_at"}})
        with self.connection() as db:
            try:
                db.execute("INSERT INTO observations VALUES(?,?,?,?,?)", (observation["id"], observation["created_at"], observation["candidate_id"], fingerprint, canonical(observation)))
            except sqlite3.IntegrityError:
                raise ValueError("这条完整相同的研究反馈已记录，无需重复导入。") from None
            self.audit("observation_recorded", {"id": observation["id"], "candidate_id": observation["candidate_id"], "hash": digest(observation), "affects_ranking": False}, db)
        return observation

    def observations(self, candidate_id=None):
        with self.connection() as db:
            if candidate_id is None:
                rows = db.execute("SELECT payload FROM observations ORDER BY created_at DESC, rowid DESC")
            else:
                rows = db.execute("SELECT payload FROM observations WHERE candidate_id=? ORDER BY created_at DESC, rowid DESC", (candidate_id,))
            return [json.loads(row[0]) for row in rows]

    def cached(self, key):
        with self.connection() as db:
            row = db.execute("SELECT created_at,payload FROM cache WHERE key=?", (key,)).fetchone()
            if row and (datetime.now(timezone.utc) - datetime.fromisoformat(row[0])).total_seconds() < 86400:
                return json.loads(row[1])

    def cache(self, key, value):
        with self.connection() as db:
            db.execute("INSERT OR REPLACE INTO cache VALUES(?,?,?)", (key, utcnow(), canonical(value)))

    def audit_log(self):
        with self.connection() as db:
            return [{**dict(r), "payload": json.loads(r["payload"])} for r in db.execute("SELECT * FROM audit ORDER BY seq")]

    def verify_audit(self):
        previous = "0" * 64
        rows = self.audit_log()
        for row in rows:
            expected = digest({k: row[k] for k in ("created_at", "kind", "payload", "previous_hash")})
            if row["previous_hash"] != previous or row["hash"] != expected:
                return {"valid": False, "entries": len(rows), "broken_at": row["seq"]}
            previous = row["hash"]
        return {"valid": True, "entries": len(rows), "head": previous, "scope": "local hash chain; not an external tamper-proof attestation"}
