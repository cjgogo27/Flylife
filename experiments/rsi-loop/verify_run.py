"""Exercise the public replay CLI with isolated processes and a guarded assay oracle."""
import argparse
import csv
from contextlib import closing
import hashlib
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
TRACKS = ("adaptive", "fixed", "random")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def connect(dbfile):
    return closing(sqlite3.connect(dbfile.resolve().as_uri() + "?mode=ro", uri=True))


def ledger(work):
    with connect(work/"ledger.sqlite") as db:
        return {(tr, t, ph): (row, json.loads(raw)) for row,tr,t,ph,raw in
                db.execute("SELECT rowid,track,round_no,phase,payload FROM ledger ORDER BY rowid")}


def worker(action, work, root, trace):
    import loop
    loop.ROOT = root
    file = (root/"data"/"replay_oracle.csv").resolve()
    allowed = None
    ticket = None
    original_hash, original_observe, original_collect = loop.sha, loop.observe, loop.Dataset.collect

    def open_guard(event, args):
        if event == "open" and isinstance(args[0], (str, bytes)) and os.path.basename(os.fsdecode(args[0])) == file.name:
            if Path(os.fsdecode(args[0])).resolve() == file and allowed not in ("integrity", "assay"):
                raise RuntimeError("Oracle read outside an integrity hash or a committed assay ticket")

    sys.addaudithook(open_guard)

    def guarded_hash(path):
        nonlocal allowed
        allowed = "integrity"
        try:
            return original_hash(path)
        finally:
            allowed = None

    def guarded_observe(track, t, data, plan):
        nonlocal ticket
        ticket = (track, t)
        try:
            return original_observe(track, t, data, plan)
        finally:
            ticket = None

    def guarded_collect(data, indices, mode):
        nonlocal allowed
        ids = [data.ids[i] for i in indices]
        label = ("test", 0) if mode == "holdout" else ticket
        require(label is not None, "Pool observation outside a track")
        entries = ledger(work)  # Separate read-only connection sees committed tickets only.
        require((*label, "plan") in entries, "Observation before its plan was committed")
        require((*label, "observe") not in entries, "Duplicate observation")
        require(entries[(*label, "plan")][1]["ids"] == ids, "Revealed outside the committed ticket")
        if mode == "holdout":
            require(all((track, data.config["rounds"], "observe") in entries for track in TRACKS),
                    "Holdout was opened before all tracks completed")
        require(all(data.split[i] == mode for i in indices), "Label split mismatch")
        allowed = "assay"
        try:
            result = original_collect(data, indices, mode)
        finally:
            allowed = None
        require(set(result) == ({"live", "uv"} if mode == "holdout" else {"live"}), "Unexpected label endpoint")
        with trace.open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(dict(track=label[0], round=label[1], mode=mode, n=len(ids))) + "\n")
        return result

    loop.sha, loop.observe, loop.Dataset.collect = guarded_hash, guarded_observe, guarded_collect
    sys.argv = ["loop.py", action, "--run-dir", str(work)]
    loop.main()


def run(action, work, root, trace, fail=False):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    args = [sys.executable, str(Path(__file__).resolve()), "_worker", action, str(work), str(root), str(trace)]
    result = subprocess.run(args, capture_output=True, env=env)
    err = result.stderr.decode("utf-8", errors="replace")
    if fail:
        require(result.returncode != 0 and "Cannot unseal before all tracks finish" in err,
                "Early finish did not produce its documented refusal: " + err)
    else:
        require(result.returncode == 0, err)


def trace_rows(path):
    return [json.loads(line) for line in path.read_text().splitlines()] if path.exists() else []


def compare(a, b, scope="payload", tol=1e-9):
    if isinstance(a, dict) and isinstance(b, dict):
        require(a.keys() == b.keys(), f"Different keys at {scope}")
        for k in a:
            compare(a[k], b[k], f"{scope}.{k}", tol)
    elif isinstance(a, list) and isinstance(b, list):
        require(len(a) == len(b), f"Different lengths at {scope}")
        for i,(x,y) in enumerate(zip(a,b)):
            compare(x,y,f"{scope}[{i}]",tol)
    elif isinstance(a,float) and isinstance(b,float):
        require(abs(a-b) <= tol, f"Float difference at {scope}: {a} vs {b}")
    else:
        require(a == b and type(a) == type(b), f"Value mismatch at {scope}: {a} vs {b}")


def validate(records, config, data):
    with np.load(data/"features.npz", allow_pickle=False) as f:
        ids, groups, splits = (f[n].astype(str) for n in ("ids", "group", "split"))
    group, split = dict(zip(ids,groups)), dict(zip(ids,splits))
    held = {i for i in ids if split[i] == "holdout"}
    pool = set(ids) - held
    require({group[i] for i in held}.isdisjoint({group[i] for i in pool}), "Scaffolds cross holdout")
    r = config["rounds"]
    expected = {(tr,t,ph) for tr in TRACKS for t in range(r+1) for ph in ("plan","observe")}
    expected.update({("test",0,"plan"),("test",0,"observe")})
    require(set(records) == expected, "Ledger record set is incomplete")
    sent_history, initial, orders, budgets = {}, None, [], {}
    for tr in TRACKS:
        seen, active, sentinel_groups = set(), set(), set()
        for t in range(r+1):
            p, plan = records[tr,t,"plan"]
            o, result = records[tr,t,"observe"]
            require(p < o and (t==0 or records[tr,t-1,"observe"][0] < p), "Selection/reveal order violation")
            orders.append((tr,t))
            batch = plan["ids"]
            require(batch == result["ids"] and len(set(batch))==len(batch)==len(result["values"]), "Ticket cardinality mismatch")
            require(set(batch).issubset(pool) and seen.isdisjoint(batch), "Repeated purchase or holdout included")
            if not t:
                require(len(batch) == config["initial"], "Incorrect initial budget")
                require(initial is None or initial == batch, "Initial cohort differs by track")
                initial = batch
                active.update(batch)
            else:
                sent, acquired = plan["sentinel"], plan["active"]
                require(len(sent) == config["sentinel"] and len(acquired) == config["active"] and batch == sent+acquired,
                        "Incorrect round budget")
                require(plan["n_train"] == len(seen), "Training set size differs from visible measurements")
                require(len(plan["incumbent_forecast"]) == len(plan["challenger_forecast"]) == len(sent),
                        "Prediction missing before sentinel reveal")
                require(t not in sent_history or sent == sent_history[t], "Tracks have different sentinel samples")
                sent_history[t] = sent
                sg = {group[i] for i in sent}
                require(len(sg) == len(sent) and sentinel_groups.isdisjoint(sg), "Sentinel scaffold reused")
                sentinel_groups.update(sg)
                active.update(acquired)
            seen.update(batch)
        require({group[i] for i in active}.isdisjoint(sentinel_groups), "Acquired labels leak onto sentinel scaffolds")
        budgets[tr] = len(seen)
    p,test = records["test",0,"plan"]
    obs,testobs = records["test",0,"observe"]
    require(obs > p > max(records[tr,r,"observe"][0] for tr in TRACKS), "Final holdout commitment/reveal order")
    require(set(test["ids"]) == held and len(test["ids"]) == len(held), "Incomplete or duplicate final holdout")
    require(all(len(t["forecast"]) == len(t["score"]) == len(held) for t in test["tracks"].values()), "Incomplete final forecast")
    require(all(len(v) == len(held) for v in testobs["values"].values()), "Final truth cardinality")
    require(len(set(budgets.values()))==1, "Unequal budgets")
    return dict(budgets=budgets,per_track_initial=config["initial"],per_track_rounds=r, per_round_sentinel=config["sentinel"],
                per_round_active=config["active"],committed_pool_plan_observation_pairs=len(orders),
                holdout_compounds=len(held),holdout_scaffolds=len({group[i] for i in held}),
                reserved_scaffolds_per_track=r*config["sentinel"],holdout_committed_after_all_tracks=True)


def alternate(root, initial, work, newroot, trace):
    # This separate replay modifies every still-hidden live value and every secondary value.
    for relative in ("protocol.json","loop.py","policies.py","data/features.npz"):
        target = newroot/relative
        target.parent.mkdir(exist_ok=True,parents=True)
        shutil.copy2(root/relative,target)
    with (root/"data"/"replay_oracle.csv").open(encoding="utf-8-sig",newline="") as src:
        reader = csv.DictReader(src)
        contents = list(reader)
        fields = reader.fieldnames
    hidden = 0
    for row in contents:
        if row["id"] not in initial:
            row["live"] = str(float(row["live"])+123.45)
            hidden+=1
        row["uv"] = str(float(row["uv"])-234.56)
    with (newroot/"data"/"replay_oracle.csv").open("w",newline="",encoding="utf-8") as stream:
        w = csv.DictWriter(stream,fields)
        w.writeheader()
        w.writerows(contents)
    run("step",work,newroot,trace)
    run("plan",work,newroot,trace)
    return hidden, len(contents)


def verify(root, official, output):
    config = json.loads((root/"protocol.json").read_text(encoding="utf-8-sig"))
    with tempfile.TemporaryDirectory(prefix="rsi-replay-verify-") as tmp:
        tmp = Path(tmp)
        work, trace = tmp/"run", tmp/"trace.jsonl"
        run("plan",work,root,trace)
        first = ledger(work)
        require(len(first)==3 and all(k[2]=="plan" for k in first), "Initial plan exposes observations")
        run("plan",work,root,trace)
        require(ledger(work)==first and not trace_rows(trace), "Duplicate plan revealed labels or changed tickets")
        run("finish",work,root,trace,fail=True)
        require(ledger(work)==first and not trace_rows(trace), "Early finish changed state")
        run("step",work,root,trace)
        require(len(trace_rows(trace))==3, "Initial observation count")
        run("plan",work,root,trace)
        checkpoint = ledger(work)
        require(len(checkpoint)==9 and len(trace_rows(trace))==3, "Round 1 plan disclosed new labels")
        run("plan",work,root,trace)
        require(ledger(work)==checkpoint and len(trace_rows(trace))==3, "Repeated predictive plan disclosed labels")
        initial = set(first["adaptive",0,"plan"][1]["ids"])
        shadow = tmp/"shadow"
        hidden,secondary = alternate(root,initial,shadow,tmp/"shadow_source",tmp/"shadow_trace")
        mixed = ledger(shadow)
        for tr in TRACKS:
            compare(checkpoint[tr,1,"plan"][1],mixed[tr,1,"plan"][1],f"masked future {tr}")
        run("finish",work,root,trace,fail=True)
        require(ledger(work)==checkpoint and len(trace_rows(trace))==3, "Early finish changed predictive checkpoint")
        # A fresh interpreter reopens the existing SQLite ticket and finishes the run.
        run("run",work,root,trace)
        final = ledger(work)
        for k,v in checkpoint.items():
            require(final[k]==v, "Resume replaced an already committed row")
        counts = validate(final,config,root/"data")
        calls = trace_rows(trace)
        require(len(calls)==counts["committed_pool_plan_observation_pairs"]+1, "Unexpected number of label reads")
        require(calls[-1]["mode"]=="holdout" and sum(e["mode"]=="holdout" for e in calls)==1,
                "Holdout was observed more than once")
        hashes = {name:sha(work/name) for name in ("ledger.jsonl","summary.json")}
        run("run",work,root,trace)
        require(final==ledger(work) and calls==trace_rows(trace), "Second run changed ledger or oracle calls")
        require(hashes=={f:sha(work/f) for f in hashes}, "Second run changed exported results")
        saved = ledger(official)
        require(saved.keys()==final.keys(), "Official keys differ")
        for key in saved:
            compare(final[key][1],saved[key][1],str(key))
        compare(json.loads((official/"summary.json").read_text()),json.loads((work/"summary.json").read_text()))
        with connect(official/"ledger.sqlite") as a, connect(work/"ledger.sqlite") as b:
            require(a.execute("SELECT * FROM meta").fetchall()==b.execute("SELECT * FROM meta").fetchall(),
                    "Fresh and official input hashes differ")
        official_hashes = {f:sha(official/f) for f in hashes}
        result = dict(status="passed",frozen_inputs_match_official=True,
                      repeated_initial_plans_zero_assay_calls=True,repeated_round1_plans_zero_additional_calls=True,
                      early_finish_refused_both_before_and_after_initial_reveal=True,
                      confirmed_future_perturbation=dict(hidden_live_values_changed=hidden,secondary_values_changed=secondary,
                          first_adaptive_fixed_and_random_round_predictions_and_selections_unchanged=True),
                      all_oracle_reads_checked_against_precommitted_tickets=True,primary_pool_only=True,
                      pool_oracle_calls=len(calls)-1,holdout_oracle_calls=1,
                      resume_preserved_checkpoint_entries=len(checkpoint),second_run_changed_events=0,
                      second_run_extra_oracle_calls=0,official_ledger_records_compared=len(final),
                      official_float_absolute_tolerance=1e-9,official_output_sha256=official_hashes,
                      repeated_output_sha256=hashes,byte_identical_exports=hashes==official_hashes,**counts)
        output.parent.mkdir(parents=True,exist_ok=True)
        output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="_worker":
        action, work, root, trace = sys.argv[2:]
        worker(action,Path(work),Path(root),Path(trace))
    else:
        p = argparse.ArgumentParser(description=__doc__)
        p.add_argument("--official",type=Path,default=ROOT/"runs"/"official")
        p.add_argument("--output",type=Path,default=ROOT/"runs"/"replay_verification.json")
        a=p.parse_args()
        verify(ROOT,a.official.resolve(),a.output.resolve())

