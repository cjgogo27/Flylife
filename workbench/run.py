"""Run `python run.py` for the local research workbench."""
import argparse
import json
import sys
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

from longevity.server import Application, serve


def main():
    parser = argparse.ArgumentParser(description="Longevity Lab — 证据驱动的长寿干预研究原型")
    parser.add_argument("command", nargs="?", choices=["serve", "evolve", "search", "report", "verify"], default="serve")
    parser.add_argument("--port", type=int, default=8791)
    parser.add_argument("--iterations", type=int, default=64)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--query", default="rapamycin aging randomized trial")
    parser.add_argument("--output", default="runtime/research-report.json")
    parser.add_argument("--database", default=None)
    args = parser.parse_args()
    if args.command == "serve":
        serve(args.port, args.database)
        return
    app = Application(database=args.database)
    if args.command == "evolve":
        run = app.start_run(args.iterations, args.seed)
        print(f"Started {run['id']} · {args.iterations} iterations · seed {args.seed}")
        app.worker.join()
        result = app.get_run(run["id"])
        print(json.dumps({"id": result["id"], "status": result["status"], "summary": (result.get("result") or {}).get("summary"), "promoted_version": result.get("promoted_version"), "error": result.get("error")}, ensure_ascii=False, indent=2))
        if result["status"] == "failed":
            sys.exit(1)
    elif args.command == "search":
        from longevity.research import search_literature
        print(json.dumps(search_literature(args.query, app.store), ensure_ascii=False, indent=2))
    elif args.command == "verify":
        audit = app.store.verify_audit()
        print(json.dumps(audit, ensure_ascii=False, indent=2))
        if not audit["valid"]:
            sys.exit(1)
    else:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(app.export(), ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
        print(output.resolve())


if __name__ == "__main__":
    main()
