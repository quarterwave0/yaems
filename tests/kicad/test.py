#!/usr/bin/env python3
"""A board with an L and a C, as KiCad 9 and 10 write it, against the same layout made by hand.
Usage: tests/kicad/test.py [yaems binary]"""
import json, os, pathlib, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
BIN = sys.argv[1] if len(sys.argv) > 1 else ROOT / "target/release/yaems"
W = 0.55
pad = lambda net, x, y: {"layer": "F.Cu", "net": net, "rect": [x - 0.3, y - 0.3, x + 0.3, y + 0.3]}
HAND = {
    "stackup": [{"copper": "F.Cu"}, {"er": 4.3, "tand": 0.02, "h": 0.3}, {"copper": "B.Cu", "plane": True}],
    "copper": [{"layer": "F.Cu", "net": "IN", "path": [[0, 0], [8, 0]], "width": W}, {"layer": "F.Cu", "net": "OUT", "path": [[9, 0], [14, 0], [14, 6]], "width": W},
               pad("IN", 0, 0), pad("IN", 8, 0), pad("OUT", 9, 0), pad("OUT", 14, 6), pad("OUT", 12, 0), pad("GND", 12, -1)],
    "vias": [{"at": [12, -1], "drill": 0.2, "pad": 0.4, "net": "GND"}],
    "parts": [{"layer": "F.Cu", "from": [8.3, 0], "to": [8.7, 0], "l_nh": 2.7}, {"layer": "F.Cu", "from": [12, -0.3], "to": [12, -0.7], "c_pf": 1}],
    "ports": [{"id": 1, "at": [-0.3, 0], "layer": "F.Cu", "ref": "B.Cu"}, {"id": 2, "at": [14, 6.3], "layer": "F.Cu", "ref": "B.Cu"}],
}


def solve(design, tmp):
    run = lambda tool, args: subprocess.run([BIN, tool], input=json.dumps(args), capture_output=True, text=True, encoding="utf-8", check=True, env={**os.environ, "YAEMS_CACHE": tmp}).stdout
    handle = run("simulate", {"design": design, "from_ghz": 1, "to_ghz": 4}).split()[1].strip(",")
    out = os.path.join(tmp, "a.s2p")
    run("query", {"result": handle, "export": out, "points": 7})
    return [[float(v) for v in l.split()] for l in open(out) if l[0] not in "!#"]


with tempfile.TemporaryDirectory() as tmp:
    want = solve(HAND, tmp)
    for name in ("match", "match_v10"):
        out = os.path.join(tmp, name + ".json")
        subprocess.run([sys.executable, ROOT / "importers/kicad.py", HERE / f"{name}.kicad_pcb", "IN", "OUT", "-o", out], check=True, stderr=subprocess.DEVNULL)
        got = solve(json.load(open(out, encoding="utf-8")), tmp)
        worst = max(abs(a - b) for g, w in zip(got, want) for a, b in zip(g, w))
        assert len(got) == len(want) == 7 and worst < 0.02, f"{name}: off by {worst}"
        print(f"{name}: same as by hand within {worst:.4f}")
