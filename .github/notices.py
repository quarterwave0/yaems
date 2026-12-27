#!/usr/bin/env python3
"""Licences of all the crates in the binary for a target, for the release archives.
Usage: notices.py <target> > THIRD_PARTY.txt     Fails on a licence that is not permissive."""
import json, pathlib, subprocess, sys

sys.stdout.reconfigure(encoding="utf-8")
FINE = ("MIT", "Apache-2.0", "BSD-2-Clause", "BSD-3-Clause", "BSL-1.0", "Zlib", "Unlicense")
m = json.loads(subprocess.run(["cargo", "metadata", "--format-version", "1", "--locked", "--filter-platform", sys.argv[1]], capture_output=True, check=True, encoding="utf-8").stdout)
nodes, todo, used = {n["id"]: n for n in m["resolve"]["nodes"]}, [m["resolve"]["root"]], set()
while todo:
    i = todo.pop()
    if i not in used:
        used.add(i)
        todo += [d["pkg"] for d in nodes[i]["deps"] if any(k["kind"] is None for k in d["dep_kinds"])]
print("YAEMS contains the following packages.\n")
for p in sorted((p for p in m["packages"] if p["id"] in used and p["id"] != m["resolve"]["root"]), key=lambda p: p["name"]):
    lic = p["license"] or ""
    if not any(f in lic for f in FINE):
        sys.exit(f"{p['name']}: licence {lic!r} needs a look")
    print(f"{'=' * 78}\n{p['name']} {p['version']}, {lic}\n{p['repository'] or ''}\nby {', '.join(p['authors']) or 'its contributors'}\n")
    files = sorted(f for f in pathlib.Path(p["manifest_path"]).parent.iterdir() if f.is_file() and f.name.upper().startswith(("LICEN", "COPYING", "NOTICE")))
    for f in [f for f in files if "MIT" in f.name.upper()] or files:
        print(f.read_text(encoding="utf-8", errors="replace").strip() + "\n")
