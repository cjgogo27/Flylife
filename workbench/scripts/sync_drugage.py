"""Fetch the official DrugAge snapshot. Run from any working directory."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from longevity.drugage import DEFAULT_PATH, download_catalog, save_catalog


def main():
    parser = argparse.ArgumentParser(description="Download and normalize the official DrugAge catalog once.")
    parser.add_argument("--output", type=Path, default=DEFAULT_PATH)
    args = parser.parse_args()
    try:
        data = download_catalog()
        saved = save_catalog(data, args.output)
    except Exception as exc:
        print(f"DrugAge sync failed; previous snapshot retained: {exc}", file=sys.stderr)
        return 1
    print(json.dumps({"path": str(saved), "summary": data["summary"], "provenance": data["provenance"]}, ensure_ascii=True, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
