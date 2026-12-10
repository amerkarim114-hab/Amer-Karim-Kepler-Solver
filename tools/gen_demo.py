#!/usr/bin/env python3
"""Regenerate demo_data.json and the data block of index.html.

The numbers on the live page come from the compiled program, never from
hand-written values: this script runs `kepler-cli --sweep --json`, checks the
result and writes it into the page. Run from the repository root after a build:

    cmake -S . -B build && cmake --build build
    python3 tools/gen_demo.py --index index.html
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

DEFAULT_CLI = "build/kepler-cli"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", default=DEFAULT_CLI, help="path to kepler-cli")
    ap.add_argument("--samples", type=int, default=90, help="samples per orbit")
    ap.add_argument("--out", default="demo_data.json")
    ap.add_argument("--index", default=None, help="index.html to rewrite in place")
    args = ap.parse_args()

    out = subprocess.run(
        [args.cli, "--sweep", "--samples", str(args.samples), "--json"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    data = json.loads(out)

    orbits = data.get("orbits", [])
    if len(orbits) != 3:
        raise SystemExit(f"expected 3 orbits, got {len(orbits)}")
    for o in orbits:
        if len(o["points"]) != args.samples:
            raise SystemExit(f"orbit e={o['e']} has {len(o['points'])} points")
        if not o["points"] or any(p["r"] <= 0 for p in o["points"]):
            raise SystemExit(f"orbit e={o['e']} has a non-positive radius")

    text = json.dumps(data, separators=(",", ":"))
    Path(args.out).write_text(text + "\n")
    print(f"wrote {args.out}: {sum(len(o['points']) for o in orbits)} points")

    if args.index:
        html = Path(args.index).read_text()
        start = html.index('<script id="data" type="application/json">')
        start = html.index(">", start) + 1
        end = html.index("</script>", start)
        Path(args.index).write_text(html[:start] + text + html[end:])
        print(f"rewrote data block in {args.index}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
