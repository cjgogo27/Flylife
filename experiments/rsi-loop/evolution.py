"""Six sealed replay rounds where a GPT proposes successive numeric ranking policies."""
import argparse
import hashlib
import json
import shutil
import sqlite3
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from loop import Dataset, ROOT, dump, get, paired_sign, put, sha, txn
from policies import _tanimoto

INITIAL = dict(k=5, power=2.0, shrink=0.0, novelty=0.0)
FIELDS = {"k": (1, 20), "power": (0.25, 4), "shrink": (0, 0.9), "novelty": (0, 1)}
DEFAULT_BUDGET = 6


def checked(result):
    if set(result) != set(FIELDS) | {"reason"} or not isinstance(result["reason"], str):
        raise ValueError("Expected a rationale and exactly four numerical parameters")
    for key, (low, high) in FIELDS.items():
        value = result[key]
        if type(value) not in (int, float) or not low <= value <= high:
            raise ValueError(f"Out of bounds {key}")
    if type(result["k"]) is not int or len(result["reason"]) > 1500:
        raise ValueError("Invalid k or rationale")
    return result


def advise(history, model):
    cmd = shutil.which("codex")
    if not cmd:
        raise RuntimeError("Missing authenticated Codex CLI")
    prompt = (
        "Return JSON only. Do not call tools, read files or use the internet. "
        "You propose the next novel fingerprint-neighbour policy in a budgeted retrospective "
        "worm compound-selection experiment. Only use the aggregate observations below. "
        "Choose k nearest Tanimoto neighbours (ties included), similarity exponent power, "
        "shrinkage fraction toward the observed mean and novelty reward in label standard deviations. "
        "Novelty affects queries only. Objective: reduce prediction MAE versus incumbent and learn "
        "which compounds to query. Per round 8 evaluation compounds on distinct new scaffolds, "
        "4 exploratory acquisitions. A challenger may be promoted only at a preset gate. "
        "Return a distinct plausible tuple; explain briefly how the latest feedback or initial "
        "uncertainty motivated it. Do not make efficacy claims. Bounds: "
        + dump(FIELDS) + ". Initial policy: " + dump(INITIAL) + ". Previous rounds: " + dump(history)
    )
    schema = {"type":"object","additionalProperties":False,"properties":{
        **{k:{"type":"integer" if k=="k" else "number"} for k in FIELDS},
        "reason":{"type":"string"}},"required":[*FIELDS,"reason"]}
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)
        (path/"schema.json").write_text(json.dumps(schema), encoding="utf-8")
        args = [cmd, "exec", "--ephemeral", "--skip-git-repo-check", "--sandbox", "read-only",
                "-c", "features.shell_tool=false", "-c", "model_reasoning_effort=\"low\"",
                "--output-schema", str(path/"schema.json"), "-o", str(path/"reply.json")]
        if model:
            args += ["-m",model]
        res = subprocess.run(args + ["-"], cwd=path, input=prompt, text=True, encoding="utf-8",
                             stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=150)
        if res.returncode or not (path/"reply.json").is_file():
            errors = [line for line in res.stderr.splitlines() if any(w in line.lower() for w in ("error","401","403","429","timed out","quota"))]
            # Error classes only. Do not persist credential snippets or provider configuration.
            kind = next((w for w in ("401","403","429","quota","timed out","connection") if w in str(errors).lower()), "unavailable")
            raise RuntimeError(f"Codex proposal unavailable ({kind}, exit {res.returncode}); no experiment was recorded")
        response = checked(json.loads((path/"reply.json").read_text(encoding="utf-8-sig")))
        model_line = next((line.partition(":")[2].strip() for line in res.stderr.splitlines() if line.startswith("model:")), model or "CLI configured default")
        return response, hashlib.sha256(prompt.encode()).hexdigest(), model_line


def estimate(cfg, X, y, query):
    sim = _tanimoto(query.astype("float32"), X.astype("float32")).astype(float)
    k = min(int(cfg["k"]), len(y))
    cutoff = np.partition(sim, -k, axis=1)[:, -k]
    w = np.where(sim >= cutoff[:,None], sim**cfg["power"], 0)
    sums = w.sum(axis=1)
    base = np.divide(w @ y, sums, out=np.full(len(query), y.mean()), where=sums>0)
    pred = (1-cfg["shrink"])*base + cfg["shrink"]*y.mean()
    return pred, pred + cfg["novelty"]*np.std(y)*(1-sim.max(axis=1))


def campaign(out, action, model=None):
    out.mkdir(parents=True, exist_ok=True)
    d = Dataset()
    db = sqlite3.connect(out/"evolution.sqlite", timeout=240, isolation_level=None)
    db.execute("CREATE TABLE IF NOT EXISTS ledger(track TEXT, round_no INTEGER, phase TEXT, payload TEXT NOT NULL, PRIMARY KEY(track,round_no,phase))")
    db.execute("CREATE TABLE IF NOT EXISTS metadata(k TEXT PRIMARY KEY,v TEXT)")
    fingerprint = dump({p:sha(ROOT/p) for p in ["evolution.py","loop.py","policies.py","protocol.json","data/features.npz","data/replay_oracle.csv"]})
    with txn(db):
        key = db.execute("SELECT v FROM metadata WHERE k='fingerprint'").fetchone()
        if key and key[0] != fingerprint:
            raise RuntimeError("Program or inputs changed: start a new campaign")
        if not key:
            db.execute("INSERT INTO metadata VALUES('fingerprint',?)",(fingerprint,))
        if not get(db,"gpt",0,"observe"):
            values = d.collect(d.initial,"pool")["live"]
            put(db,"gpt",0,"observe",dict(ids=[d.ids[i] for i in d.initial], values=values))
    for t in range(1, DEFAULT_BUDGET+1):
        if get(db,"gpt",t,"observe"):
            continue
        if action == "status":
            break
        with txn(db):
            old = [get(db,"gpt",i,"observe") for i in range(t)]
            if any(o is None for o in old):
                raise RuntimeError("Incomplete lineage")
            seen = [d.index[id_] for o in old for id_ in o["ids"]]
            y = np.array([v for o in old for v in o["values"]])
            history = [o["feedback"] for o in old[1:]]
            champ = history[-1]["next_incumbent"] if history else INITIAL
            ticket = get(db,"gpt",t,"plan")
            if not ticket:
                answer, phash, provider_model = advise(history, model)
                config = {k:answer[k] for k in FIELDS}
                pool = np.array(sorted(d.acquirable-set(seen)))
                sentinel = d.sentinels[(t-1)*8:t*8]
                pred0 = estimate(champ,d.X[seen],y,d.X[sentinel])[0]
                pred1 = estimate(config,d.X[seen],y,d.X[sentinel])[0]
                active_score = estimate(config,d.X[seen],y,d.X[pool])[1]
                active = pool[np.argsort(-active_score,kind="stable")[:4]].tolist()
                ticket = dict(round=t,provider="Codex CLI",model=provider_model,prior_rounds=len(history),prompt_sha256=phash,
                              rationale=answer["reason"],config=config,incumbent=champ,n_train=len(y),
                              sentinel=[d.ids[j] for j in sentinel],active=[d.ids[j] for j in active],
                              pred0=pred0.tolist(),pred1=pred1.tolist())
                put(db,"gpt",t,"plan",ticket)
        if action=="plan":
            break
        with txn(db):
            if get(db,"gpt",t,"observe"):
                continue
            ids=ticket["sentinel"]+ticket["active"]
            values=d.collect([d.index[k] for k in ids],"pool")["live"]
            actual=np.array(values[:8])
            err0=abs(np.array(ticket["pred0"])-actual)
            err1=abs(np.array(ticket["pred1"])-actual)
            gain=err0-err1
            p=paired_sign(gain)
            promoted=bool(p<=.05/DEFAULT_BUDGET and gain.mean()>0)
            feedback=dict(round=t,proposal=ticket["config"],incumbent=ticket["incumbent"],
                          incumbent_mae=float(err0.mean()),proposal_mae=float(err1.mean()),
                          mean_signed_residual=float((np.array(ticket["pred1"])-actual).mean()),
                          wins=int((gain>1e-10).sum()),losses=int((gain< -1e-10).sum()),
                          exploratory_mean=float(np.mean(values[8:])),sign_p=p,promoted=promoted,
                          next_incumbent=ticket["config"] if promoted else ticket["incumbent"])
            put(db,"gpt",t,"observe",dict(ids=ids,values=values,feedback=feedback))
            print("sealed and evaluated",t,"challenger MAE",round(feedback["proposal_mae"],3),"promoted",promoted,flush=True)
        if action=="step":
            break
    stages=[]
    for t in range(1,DEFAULT_BUDGET+1):
        plan=get(db,"gpt",t,"plan")
        if plan:
            obs=get(db,"gpt",t,"observe")
            stages.append(dict(plan=plan,feedback=obs["feedback"] if obs else None))
    summary=dict(budget=DEFAULT_BUDGET,kind="secondary exploratory replay; same study; terminal holdout never queried",
                 rounds=stages,completed=sum(s["feedback"] is not None for s in stages))
    (out/"lineage.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    db.close()
    print("completed",summary["completed"],"/",DEFAULT_BUDGET,flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action",choices=["status","run","step","plan"])
    cli.add_argument("--run-dir",type=Path,default=ROOT/"runs"/"gpt")
    cli.add_argument("--model",help="Model ID available in your authenticated Codex CLI")
    args=cli.parse_args()
    campaign(args.run_dir,args.action,args.model)

