#!/usr/bin/env python3
"""A board with an L and a C, as tscircuit routed it, against the same layout made by hand.
Usage: tests/tscircuit/test.py [yaems binary]"""
import json, os, pathlib, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
BIN = sys.argv[1] if len(sys.argv) > 1 else ROOT / "target/release/yaems"
W = 0.55
pad = lambda net, x, y, w=0.6, h=0.6: {"layer": "top", "net": net, "rect": [x - w / 2, y - h / 2, x + w / 2, y + h / 2]}
HAND = {
    "stackup": [{"copper": "top"}, {"er": 4.5, "tand": 0.02, "h": 0.3}, {"copper": "bottom", "plane": True}],
    "copper": [{"layer": "top", "net": "IN", "path": [[-7, 0], [1, 0]], "width": W}, {"layer": "top", "net": "OUT", "path": [[2, 0], [5, 0], [5, 3], [7, 5]], "width": W},
               {"layer": "top", "net": "GND", "path": [[5, -1], [5, -2]], "width": 0.3},
               pad("IN", -7, 0), pad("IN", 0.99, 0, 0.54, 0.64), pad("OUT", 2.01, 0, 0.54, 0.64), pad("OUT", 7, 5), pad("OUT", 5, 0, 0.64, 0.54), pad("GND", 5, -1.02, 0.64, 0.54)],
    "vias": [{"at": [5, -2], "drill": 0.2, "pad": 0.4, "net": "GND"}],
    "parts": [{"layer": "top", "from": [1.26, 0], "to": [1.74, 0], "l_nh": 2.7}, {"layer": "top", "from": [5, -0.27], "to": [5, -0.75], "c_pf": 1}],
    "ports": [{"id": 1, "at": [-7.3, 0], "layer": "top", "ref": "bottom"}, {"id": 2, "at": [7.3, 5], "layer": "top", "ref": "bottom"}],
}


def solve(design, tmp):
    run = lambda tool, args: subprocess.run([BIN, tool], input=json.dumps(args), capture_output=True, text=True, encoding="utf-8", check=True, env={**os.environ, "YAEMS_CACHE": tmp}).stdout
    handle = run("simulate", {"design": design, "from_ghz": 1, "to_ghz": 4}).split()[1].strip(",")
    out = os.path.join(tmp, "a.s2p")
    run("query", {"result": handle, "export": out, "points": 7})
    return [[float(v) for v in l.split()] for l in open(out) if l[0] not in "!#"]


def convert(name, *nets, tmp):
    out = os.path.join(tmp, "b.json")
    said = subprocess.run([sys.executable, ROOT / "importers/tscircuit.py", HERE / name, *nets, "-o", out], check=True, capture_output=True, text=True, encoding="utf-8").stderr
    return json.load(open(out, encoding="utf-8")), said


with tempfile.TemporaryDirectory() as tmp:
    want = solve(HAND, tmp)
    got = solve(convert("match.circuit.json", ".J1 > .pin1", "J2.1", tmp=tmp)[0], tmp)
    worst = max(abs(a - b) for g, w in zip(got, want) for a, b in zip(g, w))
    assert len(got) == len(want) == 7 and worst < 0.02, f"off by {worst}"
    print(f"match: same as by hand within {worst:.4f}")
    # As version 0.0.673 wrote it: the via has no net, and the inductor lost its unit.
    d, said = convert("match_2025.circuit.json", "J1.1", "J2.1", tmp=tmp)
    assert "2.7 H" in said and "no net in the file: took GND" in said, said
    assert [p["name"] for p in d["parts"]] == ["C1"] and [v["net"] for v in d["vias"]] == ["GND"], d
    solve({**d, "ports": d["ports"][:2]}, tmp)
    print("match_2025: read as meant")
    # The program carries both importers.
    for script, name, nets in (("tscircuit", HERE / "match.circuit.json", ["J1.1", "J2.1"]), ("kicad", ROOT / "tests/kicad/match.kicad_pcb", ["IN", "OUT"])):
        ways = [[sys.executable, str(ROOT / f"importers/{script}.py")], [BIN, "import"]]
        one, two = (subprocess.run([*w, str(name), *nets], capture_output=True, text=True, encoding="utf-8") for w in ways)
        assert one.returncode == two.returncode == 0 and json.loads(one.stdout) == json.loads(two.stdout) and one.stderr == two.stderr, two.stderr
        assert "yaems import" in subprocess.run([BIN, "import", str(name), "--help"], check=True, capture_output=True, text=True, encoding="utf-8").stdout
    wrong = subprocess.run([BIN, "import", str(HERE / "match.circuit.json"), "nothing"], capture_output=True, text=True, encoding="utf-8")
    assert wrong.returncode == 1 and "there is no net or pad nothing" in wrong.stderr, wrong.stderr
    print("yaems import: same as the scripts")
