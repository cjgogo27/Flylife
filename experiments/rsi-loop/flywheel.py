"""Run, resume and inspect the research flywheel. The Linux listener serves assay feedback."""
import argparse
import json
import os
import signal
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SERVICE = ROOT / "service"


def run_script(name, *args):
    subprocess.run([sys.executable,str(ROOT/name),*map(str,args)],check=True,cwd=ROOT)


def live_args():
    return ["live_step.py","--state-dir","live","--source-root","live/sources","--watch","60"]


def listener_pid(name="live", script="live_step.py"):
    if not sys.platform.startswith("linux"):
        return None
    try:
        pid=int((SERVICE/(name+".pid")).read_text().strip())
        path=Path("/proc")/str(pid)
        argv=(path/"cmdline").read_bytes().decode().split("\x00")
        if (path/"cwd").resolve()==ROOT and any(Path(arg).name==script for arg in argv) and "--watch" in argv:
            return pid
    except (FileNotFoundError,ProcessLookupError,ValueError,PermissionError):
        pass
    return None


def manage_listener(action, model):
    if not sys.platform.startswith("linux"):
        raise SystemExit("Use live_step.py --watch 60 in the foreground on this platform.")
    import fcntl
    SERVICE.mkdir(exist_ok=True)
    with (SERVICE/"start.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        (ROOT/"live"/"sources").mkdir(parents=True,exist_ok=True)
        roles={"live":live_args(), "advisor":["live_advisor.py","--state-dir","live",
                                             "--model",model,"--watch","60"]}
        for name, args in roles.items():
            existing=listener_pid(name,args[0])
            if action=="stop":
                if existing:
                    os.kill(existing,signal.SIGTERM)
                print(name,"stop requested",existing)
                continue
            if existing:
                print(name,"active",existing)
                continue
            with (SERVICE/(name+".log")).open("ab") as log:
                child=subprocess.Popen([sys.executable,"-u",*args],cwd=ROOT,stdin=subprocess.DEVNULL,
                                       stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
            (SERVICE/(name+".pid")).write_text(str(child.pid)+"\n",encoding="ascii")
            print(name,"started",child.pid)


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig")) if path.exists() else None


def status(runs, geometry_out):
    info={"listener_pid":listener_pid(),"advisor_pid":listener_pid("advisor","live_advisor.py"),"live":read(ROOT/"live"/"status.json")}
    replay=read(runs/"official"/"summary.json")
    if replay:
        info["replay"]=dict(n=replay["n_compounds"],promoted_final=replay["passed"],p=replay["sign_test_p"])
    geom=read(geometry_out/"result.json")
    if geom:
        info["geometry"]=geom
    subsequent=read(geometry_out/"extension"/"results"/"result.json")
    if subsequent:
        info["geometry_total"]=dict(pairs_screened=sum(subsequent[k] for k in ("first_batch_new_pairs","additional_pairs")),
                                    retained=subsequent["retained"],extension_full_passes=subsequent["full_passes"])
    if runs.resolve()==(ROOT/"runs").resolve():
        acquisition=read(ROOT/"external"/"acquisition"/"results.json")
        if acquisition:
            ref=acquisition["reference"]
            info["acquisition_audit"]=dict(eligible=acquisition["eligible"],per_policy=acquisition["active_per_policy"],
                                          uniform_mean=ref["population_mean"],uniform_range=ref["central95_conservative_unrounded_means"])
    for name in ("gpt-openai","gpt"):
        lineage=read(runs/name/"lineage.json")
        if lineage:
            info["openai_advisor" if name=="gpt-openai" else "server_default_advisor"]=dict(completed=lineage["completed"],models=sorted({r["plan"]["model"] for r in lineage["rounds"]}))
    print(json.dumps(info,indent=2,ensure_ascii=False))


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action",choices=["run","status","serve","stop"])
    cli.add_argument("--run-root",type=Path,default=ROOT/"runs")
    cli.add_argument("--geometry-out",type=Path,default=ROOT/"geometry")
    cli.add_argument("--advisor-model",default="gpt-6.2-sol",help="Explicit model ID to use for any remaining proposal calls")
    args=cli.parse_args()
    args.run_root=args.run_root.resolve()
    args.geometry_out=args.geometry_out.resolve()
    if args.action=="status":
        return status(args.run_root,args.geometry_out)
    if args.action in ("serve","stop"):
        return manage_listener(args.action,args.advisor_model)
    run_script("loop.py","run","--run-dir",args.run_root/"official")
    if not (args.geometry_out/"result.json").is_file():
        run_script("geometry_loop.py","--design-dir",ROOT/"geometry_reference","--output",args.geometry_out)
    run_script("evolution.py","run","--model",args.advisor_model,"--run-dir",args.run_root/"gpt-openai")
    run_script("live_step.py","--state-dir",ROOT/"live","--source-root",ROOT/"live"/"sources")
    status(args.run_root,args.geometry_out)


if __name__=="__main__":
    main()

