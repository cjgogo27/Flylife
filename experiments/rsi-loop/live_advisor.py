"""Shadow GPT ranking after completed C40 rounds, with sealed prospective scoring."""

import argparse
from contextlib import closing, contextmanager
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import tempfile
import time

from inbox import atomic
from live_step import DEFAULT

LIMIT = 3
DDL = """
CREATE TABLE IF NOT EXISTS attempt(
 target_round INTEGER PRIMARY KEY,model TEXT NOT NULL,input_json TEXT NOT NULL,
 prompt_sha256 TEXT NOT NULL,created_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP);
CREATE TABLE IF NOT EXISTS outcome(target_round INTEGER PRIMARY KEY REFERENCES attempt,
 status TEXT NOT NULL,returned_model TEXT,reply TEXT,created_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP);
CREATE TABLE IF NOT EXISTS score(target_round INTEGER PRIMARY KEY REFERENCES outcome,
 metrics TEXT NOT NULL,created_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP);
"""


def dump(o):
    return json.dumps(o, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()


@contextmanager
def snapshot(path):
    # Hold a read snapshot while sealing, never across a model call.
    with closing(
        sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True, timeout=30)
    ) as con:
        con.row_factory = sqlite3.Row
        con.execute("BEGIN")
        yield con
        con.rollback()


def anonymous(con):
    ids = [r[0] for r in con.execute("SELECT id FROM compound ORDER BY id")]
    return {cid: f"C{n:02d}" for n, cid in enumerate(ids, 1)}


def newest(con):
    return con.execute(
        "SELECT * FROM round_log ORDER BY number DESC LIMIT 1"
    ).fetchone()


def ready(con, rec):
    if not rec or rec["closed"] or not 2 <= rec["number"] <= LIMIT + 1:
        return False
    cfg = json.loads(con.execute("SELECT config FROM campaign").fetchone()[0])
    if cfg["context"] != DEFAULT:
        raise ValueError("Unexpected live assay")
    prev = con.execute(
        "SELECT closed FROM round_log WHERE number=?", (rec["number"] - 1,)
    ).fetchone()
    if not prev or not prev[0]:
        return False
    cl = json.loads(prev[0])
    if len(set(cl["panel"])) != cfg["min_units"] or cl["n_units"] != cfg["min_units"]:
        return False
    params = [*DEFAULT.values(), *json.loads(rec["requested_ids"])]
    ids = ",".join("?" for _ in json.loads(rec["requested_ids"]))
    sql = (
        "SELECT 1 FROM obs JOIN orders USING(request_id) WHERE "
        + " AND ".join(k + "=?" for k in DEFAULT)
        + f" AND id IN ({ids}) LIMIT 1"
    )
    return con.execute(sql, params).fetchone() is None


def payload(con, db, rec):
    alias = anonymous(con)
    decision = json.loads(rec["decision"])
    closure = decision["training_snapshot"]
    candidates = decision["candidate_scores"]
    past = [
        dict(round=r[0], summary=json.loads(r[1]))
        for r in db.execute(
            "SELECT target_round,metrics FROM score ORDER BY target_round"
        )
    ]
    return dict(
        target_round=rec["number"],
        shared_donor_count=closure["n_units"],
        observed_mean_difference_pp={
            alias[k]: v for k, v in closure["measured_differences"].items()
        },
        candidate_similarities={
            alias[k]: {alias[m]: v for m, v in record["similarities"].items()}
            for k, record in candidates.items()
        },
        prior_scoring=past,
    )


def prompt_for(data):
    return (
        "Act as a shadow ranker for a fibroblast experiment. Predict the within-donor mean "
        "difference in pAKT(S473)/total AKT preservation relative to sirolimus in percentage points, "
        "at matched mTORC1 inhibition and acceptable viability. Higher is preferred. "
        "Only the following anonymised aggregate outcomes and chiral fingerprint Tanimoto similarities "
        "are available. Return a JSON array inside 'predictions', one {id,mean_difference_pp} for every "
        "unmeasured candidate, ordered highest predicted value first. Provide a short 'rationale'. "
        "Use no external information, tools, or project files. Predict an assay readout only. Data: "
        + dump(data)
    )


def validate(value, ids):
    if (
        type(value) != dict
        or set(value) != {"predictions", "rationale"}
        or not isinstance(value["rationale"], str)
        or not 0 < len(value["rationale"]) <= 1200
    ):
        raise ValueError("Invalid shadow reply")
    predictions = value["predictions"]
    if type(predictions) != list or len(predictions) != len(ids):
        raise ValueError("Missing candidate predictions")
    previous = math.inf
    names = []
    for p in predictions:
        if type(p) != dict or set(p) != {"id", "mean_difference_pp"}:
            raise ValueError("Unexpected prediction fields")
        name = p["id"]
        v = p["mean_difference_pp"]
        if (
            name not in ids
            or name in names
            or type(v) not in (int, float)
            or not math.isfinite(v)
            or abs(v) > 10000
            or v > previous
        ):
            raise ValueError("Invalid ID, rank or number")
        names.append(name)
        previous = v
    return value


def codex_provider(prompt, model):
    exe = shutil.which("codex")
    if not exe:
        raise RuntimeError("Codex CLI unavailable")
    item = {
        "type": "object",
        "properties": {
            "id": {"type": "string"},
            "mean_difference_pp": {"type": "number"},
        },
        "required": ["id", "mean_difference_pp"],
        "additionalProperties": False,
    }
    schema = {
        "type": "object",
        "properties": {
            "predictions": {"type": "array", "items": item},
            "rationale": {"type": "string"},
        },
        "required": ["predictions", "rationale"],
        "additionalProperties": False,
    }
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        (tmp / "schema.json").write_text(dump(schema), encoding="utf-8")
        args = [
            exe,
            "exec",
            "--ephemeral",
            "--skip-git-repo-check",
            "--ignore-user-config",
            "--ignore-rules",
            "--sandbox",
            "read-only",
            "-c",
            "features.shell_tool=false",
            "-c",
            'web_search="disabled"',
            "-c",
            "features.apps=false",
            "-c",
            "features.multi_agent=false",
            "-c",
            "features.js_repl=false",
            "-c",
            "features.unified_exec=false",
            "-c",
            'model_reasoning_effort="low"',
            "--color",
            "never",
            "-m",
            model,
            "--output-schema",
            str(tmp / "schema.json"),
            "-o",
            str(tmp / "reply.json"),
            "-",
        ]
        res = subprocess.run(
            args,
            cwd=tmp,
            input=prompt,
            text=True,
            encoding="utf-8",
            errors="replace",
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            timeout=180,
        )
        if res.returncode:
            raise RuntimeError(f"Codex CLI exit {res.returncode}")
        # Fail closed when the runtime banner is absent or displays a fallback model.
        match = re.search(r"(?m)^model:\s*([^\r\n]+)$", res.stderr)
        if not match or match.group(1).strip() != model:
            raise ValueError("Model identity mismatch")
        return match.group(1).strip(), json.loads(
            (tmp / "reply.json").read_text(encoding="utf-8-sig")
        )


def evaluate(con, db):
    alias = anonymous(con)
    tickets = list(
        db.execute(
            "SELECT target_round,reply FROM outcome WHERE status='sealed' AND target_round NOT IN (SELECT target_round FROM score)"
        )
    )
    for n, reply in tickets:
        rec = con.execute("SELECT * FROM round_log WHERE number=?", (n,)).fetchone()
        if not rec or not rec["closed"]:
            continue
        measured = json.loads(rec["closed"])["measured_differences"]
        proposed = {
            p["id"]: p["mean_difference_pp"] for p in json.loads(reply)["predictions"]
        }
        baseline = json.loads(rec["decision"])["candidate_scores"]
        ids = json.loads(rec["requested_ids"])
        actual = [measured[k] for k in ids]
        a = [proposed[alias[k]] for k in ids]
        b = [baseline[k]["predicted_difference"] for k in ids]

        def metrics(predictions):
            errors = [abs(y - yhat) for y, yhat in zip(actual, predictions)]
            concordance = []
            for i in range(len(ids)):
                for j in range(i):
                    if actual[i] == actual[j]:
                        continue
                    direction = (actual[i] - actual[j]) * (
                        predictions[i] - predictions[j]
                    )
                    concordance.append(
                        1 if direction > 0 else 0.5 if direction == 0 else 0
                    )
            return dict(
                mae_pp=sum(errors) / len(errors),
                concordance=(
                    sum(concordance) / len(concordance) if concordance else None
                ),
                comparable_pairs=len(concordance),
            )

        report = dict(n_scored=len(ids), shadow=metrics(a), fixed_policy=metrics(b))
        db.execute(
            "INSERT INTO score(target_round,metrics) VALUES(?,?)", (n, dump(report))
        )


def poll(state, model, provider=codex_provider):
    if not model or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._:-]{0,127}", model):
        raise ValueError("Explicit model ID required")
    live = state / "live.sqlite"
    if not live.is_file():
        raise ValueError("Initialise the live campaign first")
    with closing(
        sqlite3.connect(state / "shadow.sqlite", isolation_level=None, timeout=30)
    ) as db:
        db.executescript(DDL)
        # Lock order is consistent for competing pollers. An attempt is written before dispatch.
        job = None
        with snapshot(live) as con, atomic(db):
            evaluate(con, db)
            rec = newest(con)
            campaign_complete = bool(rec and rec["closed"])
            if (
                ready(con, rec)
                and not db.execute(
                    "SELECT 1 FROM attempt WHERE target_round=?", (rec["number"],)
                ).fetchone()
                and db.execute("SELECT count(*) FROM attempt").fetchone()[0] < LIMIT
            ):
                data = payload(con, db, rec)
                n = rec["number"]
                p = prompt_for(data)
                db.execute(
                    "INSERT INTO attempt(target_round,model,input_json,prompt_sha256) VALUES(?,?,?,?)",
                    (n, model, dump(data), digest(p)),
                )
                job = (n, data, p)
        if job:
            n, data, p = job
            try:
                returned, response = provider(p, model)
                if returned != model:
                    raise ValueError("Unexpected provider model")
                response = validate(response, set(data["candidate_similarities"]))
            except (
                sqlite3.Error,
                ValueError,
                KeyError,
                TypeError,
                RuntimeError,
                subprocess.SubprocessError,
                OSError,
            ) as exc:
                with atomic(db):
                    db.execute(
                        "INSERT INTO outcome(target_round,status) VALUES(?,?)",
                        (n, "failed_" + type(exc).__name__),
                    )
            else:
                with snapshot(live) as con, atomic(db):
                    rec = newest(con)
                    valid = rec["number"] == n and ready(con, rec)
                    db.execute(
                        "INSERT INTO outcome(target_round,status,returned_model,reply) VALUES(?,?,?,?)",
                        (
                            n,
                            "sealed" if valid else "late_excluded",
                            returned,
                            dump(response) if valid else None,
                        ),
                    )
        attempts = db.execute("SELECT count(*) FROM attempt").fetchone()[0]
        outcomes = {
            s: c
            for s, c in db.execute(
                "SELECT status,count(*) FROM outcome GROUP BY status"
            )
        }
        return dict(
            campaign_complete=campaign_complete,
            reserved_attempts=attempts,
            unresolved_reservations=attempts - sum(outcomes.values()),
            max_attempts=LIMIT,
            outcomes=outcomes,
            scores={
                n: json.loads(v)
                for n, v in db.execute("SELECT target_round,metrics FROM score")
            },
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", required=True)
    parser.add_argument(
        "--state-dir", type=Path, default=Path(__file__).resolve().parent / "live"
    )
    parser.add_argument("--watch", type=int, metavar="SECONDS")
    args = parser.parse_args()
    if args.watch is not None and args.watch < 1:
        parser.error("watch must be >=1")
    last = None
    while True:
        state = poll(args.state_dir, args.model)
        line = dump(state)
        if line != last:
            print(line, flush=True)
            last = line
        if args.watch is None or state["campaign_complete"]:
            break
        time.sleep(args.watch)


if __name__ == "__main__":
    main()
