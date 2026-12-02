"""Process verified feedback and issue local work orders for the next C40 experiment."""

import argparse
import hashlib
import json
import math
import sqlite3
import time
from pathlib import Path
from inbox import (
    CANDIDATE,
    CTX,
    FORM,
    atomic,
    connect,
    donor_values,
    form_rows,
    import_rows,
    read_csv,
    register,
    request,
    save_csv,
)

LOCKED_PAIR = ("WCHYOJHTZRQYAI-NBLQZIPESA-N", "WCHYOJHTZRQYAI-CCTVEUAWSA-N")
DEFAULT = dict(
    cohort="older-human-dermal-fibroblast-donor-panel-v1",
    endpoint="mTORC2-pAKT-S473-relative-to-total-at-matched-mTORC1",
    unit="percent-of-within-donor-vehicle",
    control="sirolimus",
    condition="C40-panel-v1/paired-donor-matched-mTORC1-and-viability-QC",
)
SCHEMA = """
CREATE TABLE IF NOT EXISTS campaign(singleton INTEGER PRIMARY KEY CHECK(singleton=1),config TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS round_log(number INTEGER PRIMARY KEY, requested_ids TEXT NOT NULL,
 decision TEXT NOT NULL, closed TEXT);
CREATE TABLE IF NOT EXISTS intake_file(sha TEXT PRIMARY KEY,filename TEXT NOT NULL);
"""


def signature(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tan(a, b):
    return len(a & b) / len(a | b)


def rank_next(ids, observed, bits, batch):
    # Similarity-weighted local regression. All responses are within-panel, candidate minus parent.
    if not observed:
        raise ValueError("New rounds require real matched responses")
    remaining = sorted(set(ids) - set(observed))
    record = {}
    for cid in remaining:
        weights = {k: tan(bits[cid], bits[k]) ** 4 for k in sorted(observed)}
        total = sum(weights.values())
        prediction = (
            sum(observed[k] * w for k, w in weights.items()) / total
            if total
            else sum(observed.values()) / len(observed)
        )
        record[cid] = {
            "predicted_difference": prediction,
            "similarities": {k: tan(bits[cid], bits[k]) for k in weights},
        }
    picked = []
    for slot in range(min(batch, len(remaining))):
        if slot == 0:
            cid = min(remaining, key=lambda x: (-record[x]["predicted_difference"], x))
        else:
            # Keep exploration local to the registered candidate pool.
            known = list(observed) + picked
            cid = min(
                remaining,
                key=lambda x: (
                    max(tan(bits[x], bits[k]) for k in known),
                    -record[x]["predicted_difference"],
                    x,
                ),
            )
        picked.append(cid)
        remaining.remove(cid)
    return picked, record


def assets(data):
    cfile = data / "unmeasured_candidates.csv"
    ffile = data / "candidate_fingerprints.csv"
    compounds = read_csv(cfile, CANDIDATE)
    keys = {r["inchikey"]: r["id"] for r in compounds}
    ids = {r["id"] for r in compounds}
    if (
        len(keys) != len(compounds)
        or len(ids) != len(compounds)
        or not set(LOCKED_PAIR) <= set(keys)
    ):
        raise ValueError("Missing locked structures or duplicate candidates")
    fps = read_csv(ffile, ("id", "bits"))
    bits = {r["id"]: set(map(int, r["bits"].split())) for r in fps}
    if (
        len(fps) != len(bits)
        or set(bits) != ids
        or any(not x or min(x) < 0 or max(x) > 2047 for x in bits.values())
    ):
        raise ValueError("Invalid 2048-bit candidate fingerprint registry")
    return (
        compounds,
        bits,
        [keys[k] for k in LOCKED_PAIR],
        {"candidates": signature(cfile), "features": signature(ffile)},
    )


def add_round(con, n, ids, ctx, reason):
    for cid in ids:
        request(con, cid, ctx)
    con.execute(
        "INSERT INTO round_log VALUES(?,?,?,NULL)",
        (n, json.dumps(ids), json.dumps(reason, sort_keys=True)),
    )


def process(con, compounds, bits, pair, config):
    ctx = config["context"]
    need = config["min_units"]
    batch = config["batch_size"]
    register(con, compounds)
    saved = con.execute("SELECT config FROM campaign").fetchone()
    encoded = json.dumps(config, sort_keys=True)
    if not saved:
        con.execute("INSERT INTO campaign VALUES(1,?)", (encoded,))
    elif saved["config"] != encoded:
        raise ValueError(
            "Campaign config or inputs changed; start a separate state directory"
        )
    rec = con.execute("SELECT * FROM round_log ORDER BY number DESC LIMIT 1").fetchone()
    if rec is None:
        add_round(
            con,
            1,
            pair,
            ctx,
            {"rule": "locked-crystal-geometry-pair", "keys": LOCKED_PAIR},
        )
        return "requested", 1
    if rec["closed"]:
        return "complete", rec["number"]
    n = rec["number"]
    current = json.loads(rec["requested_ids"])
    obs = donor_values(con, ctx)
    sets = [set(obs.get(cid, {})) for cid in current]
    first = con.execute("SELECT closed FROM round_log WHERE number=1").fetchone()[
        "closed"
    ]
    if first:
        panel = json.loads(first)["panel"]
        if not set(panel) <= set.intersection(*sets):
            return "waiting", n
    else:
        common = set.intersection(*sets)
        if len(common) < need:
            return "waiting", n
        # Select on identical ID hashes, never on outcome, then freeze the comparison panel.
        panel = sorted(common, key=lambda x: hashlib.sha256(x.encode()).digest())[:need]
    # Preserve the evidence used for past decisions if additional assay rows arrive later.
    previous = con.execute(
        "SELECT closed FROM round_log WHERE number=?", (n - 1,)
    ).fetchone()
    labels = json.loads(previous["closed"])["measured_differences"] if previous else {}
    labels.update(
        {cid: math.fsum(obs[cid][d] for d in panel) / need for cid in current}
    )
    closure = {
        "panel": panel,
        "measured_differences": labels,
        "n_units": need,
        "estimator": "equal weight per donor; candidate minus sirolimus; higher prioritised",
    }
    con.execute(
        "UPDATE round_log SET closed=? WHERE number=?",
        (json.dumps(closure, sort_keys=True), n),
    )
    candidates, ranking = rank_next(bits, labels, bits, batch)
    if not candidates:
        return "complete", n
    add_round(
        con,
        n + 1,
        candidates,
        ctx,
        {
            "rule": "response-weighted-chiral-similarity-and-diversity",
            "training_snapshot": closure,
            "candidate_scores": ranking,
        },
    )
    return "requested", n + 1


def run(data, state, ctx, min_units, batch, source_root=None, measurement_file=None):
    compounds, bits, pair, hashes = assets(data)
    if min_units < 2 or batch < 1:
        raise ValueError("Invalid unit/batch count")
    state.mkdir(parents=True, exist_ok=True)
    incoming = state / "incoming"
    incoming.mkdir(exist_ok=True)
    con = connect(state / "live.sqlite", create=True)
    config = {
        "context": ctx,
        "min_units": min_units,
        "batch_size": batch,
        "hashes": hashes,
        "policy_version": "c40-panel-1",
    }
    failures = []
    try:
        con.executescript(SCHEMA)
        # Establish the first work order before importing responses. Initialization is idempotent.
        with atomic(con):
            st, n = process(con, compounds, bits, pair, config)
        paths = (
            [measurement_file] if measurement_file else sorted(incoming.glob("*.csv"))
        )
        for path in paths:
            try:
                with atomic(con):
                    digest = signature(path)
                    if con.execute(
                        "SELECT 1 FROM intake_file WHERE sha=?", (digest,)
                    ).fetchone():
                        continue
                    rows = read_csv(path, FORM)
                    if any(any(r[k] != ctx[k] for k in CTX) for r in rows):
                        raise ValueError("Assay mismatch with this campaign")
                    if signature(path) != digest:
                        raise ValueError("File changed while being read")
                    import_rows(con, rows, source_root)
                    con.execute(
                        "INSERT INTO intake_file VALUES(?,?)", (digest, Path(path).name)
                    )
            except (ValueError, OSError, sqlite3.Error) as exc:
                failures.append(f"{path}: {exc}")
        with atomic(con):
            st2, n2 = process(con, compounds, bits, pair, config)
            if st2 != "waiting" or n != n2 or st != "requested":
                st, n = st2, n2
            rec = con.execute("SELECT * FROM round_log WHERE number=?", (n,)).fetchone()
            active = set() if rec["closed"] else set(json.loads(rec["requested_ids"]))
            fst = con.execute("SELECT closed FROM round_log WHERE number=1").fetchone()[
                0
            ]
            panel = json.loads(fst)["panel"] if fst else []
            obs = donor_values(con, ctx)
            tmpl = []
            for r in form_rows(con):
                if r["id"] not in active or any(r[k] != ctx[k] for k in CTX):
                    continue
                missing = [d for d in panel if d not in obs.get(r["id"], {})]
                tmpl.append(
                    dict(
                        r,
                        round=n,
                        min_shared_donors=min_units,
                        required_panel=json.dumps(panel),
                        missing_donors=json.dumps(missing),
                    )
                )
            save_csv(
                state / "work_orders.csv",
                (
                    *FORM,
                    "smiles",
                    "inchikey",
                    "round",
                    "min_shared_donors",
                    "n_units",
                    "required_panel",
                    "missing_donors",
                ),
                tmpl,
            )
            hist = [
                dict(
                    number=row["number"],
                    ids=json.loads(row["requested_ids"]),
                    decision=json.loads(row["decision"]),
                    closed=json.loads(row["closed"]) if row["closed"] else None,
                )
                for row in con.execute("SELECT * FROM round_log ORDER BY number")
            ]
            common = (
                set.intersection(*(set(obs.get(cid, {})) for cid in active))
                if active
                else set()
            )
            if panel:
                common.intersection_update(panel)
            raw_count = con.execute(
                "SELECT COUNT(*) FROM obs JOIN orders USING(request_id) WHERE "
                + " AND ".join(k + "=?" for k in CTX),
                tuple(ctx[k] for k in CTX),
            ).fetchone()[0]
            status = dict(
                state="pending_measurements" if active else "catalog_exhausted",
                round=n,
                candidates_registered=len(bits),
                pending_candidates=sorted(active),
                rounds_closed=sum(r["closed"] is not None for r in hist),
                shared_donors=len(common) if active else None,
                required_shared_donors=min_units,
                measured_candidate_donor_pairs=sum(len(v) for v in obs.values()),
                raw_measurements=raw_count,
                ingest_errors=failures,
            )
            # CSV is reconstructible; SQLite is the source of truth. Keep snapshots as atomic single-row files too.
            save_csv(
                state / "rounds.csv",
                ("round", "ids", "decision", "closed"),
                [
                    dict(
                        round=x["number"],
                        ids=json.dumps(x["ids"]),
                        decision=json.dumps(x["decision"]),
                        closed=json.dumps(x["closed"]),
                    )
                    for x in hist
                ],
            )
            tmp = state / "status.json.tmp"
            tmp.write_text(json.dumps(status, indent=2), encoding="utf-8")
            tmp.replace(state / "status.json")
    finally:
        con.close()
    return status


def main():
    home = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=home / "data")
    parser.add_argument("--state-dir", type=Path, default=home / "live")
    parser.add_argument("--min-units", type=int, default=18)
    parser.add_argument("--batch-size", type=int, default=2)
    parser.add_argument("--source-root", type=Path)
    parser.add_argument(
        "--measurements",
        type=Path,
        help="Import a completed CSV now (otherwise check incoming/*.csv)",
    )
    parser.add_argument(
        "--watch",
        type=int,
        metavar="SECONDS",
        help="Remain in the local foreground and poll the inbox",
    )
    args = parser.parse_args()
    if args.watch is not None and args.watch < 1:
        parser.error("--watch must be >=1")
    last = None
    while True:
        s = run(
            args.data,
            args.state_dir,
            DEFAULT,
            args.min_units,
            args.batch_size,
            args.source_root,
            args.measurements,
        )
        line = json.dumps(s, sort_keys=True)
        if line != last:
            print(line, flush=True)
            last = line
        if args.watch is None or s["state"] == "catalog_exhausted":
            if s["ingest_errors"]:
                raise SystemExit(2)
            return
        time.sleep(args.watch)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, sqlite3.Error) as e:
        raise SystemExit(str(e))
