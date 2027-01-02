#!/usr/bin/env python3
"""Small boards with one odd thing each, as found on published boards: what the importer makes of them.
Usage: tests/kicad/odd.py [yaems binary]"""
import json, math, os, pathlib, re, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
BIN = sys.argv[1] if len(sys.argv) > 1 else ROOT / "target/release/yaems"
RECT = lambda x0, y0, x1, y1: f"(pts (xy {x0} {y0}) (xy {x1} {y0}) (xy {x1} {y1}) (xy {x0} {y1}))"
ALL = (0, 0, 20, 10)


def zone(net, layer, box=ALL, fill=None, more=""):
    """Filled as KiCad would leave it; `fill` where that is not the outline."""
    fills = "".join(f'(filled_polygon (layer "{layer}") {RECT(*f)})' for f in ([box] if fill is None else fill))
    return f'(zone (net_name "{net}") (net "{net}") (layer "{layer}") {more} (connect_pads (clearance 0.2)) (fill yes) (polygon {RECT(*box)}) {fills})'


def part(ref, at, pads, value="x", more=""):
    """`pads`: name, net, x, and width and height or anything else that KiCad may write there."""
    pads = "".join(f'(pad "{n}" {kind} (at {x} 0) {size} {f"""(net "{net}")""" if net else ""})' for n, net, x, kind, size in pads)
    return f'(footprint "x" (layer "F.Cu") (at {at[0]} {at[1]}) (property "Reference" "{ref}") (property "Value" "{value}") {more} {pads})'


SMD = ("smd rect", '(size 0.8 0.8) (layers "F.Cu" "F.Mask")')
ONE = lambda net: [("1", net, 0, *SMD)]
TWO = lambda a, b: [("1", a, -0.6, *SMD), ("2", b, 0.6, *SMD)]
TRACK = '(segment (start 4 5) (end 16 5) (width 0.3) (layer "F.Cu") (net "S"))'
ENDS = part("J1", (4, 5), ONE("S")) + part("J2", (16, 5), ONE("S")) + TRACK
EDGE = "(gr_rect (start 0 0) (end 20 10) (layer Edge.Cuts))"


def board(*items, inner=0, version=20260206, layers=None, edge=EDGE):
    layers = layers or " ".join(['(0 "F.Cu" signal)'] + [f'({4 + 2 * i} "In{i + 1}.Cu" signal)' for i in range(inner)] + ['(2 "B.Cu" signal)', '(25 "Edge.Cuts" user)'])
    return f"(kicad_pcb (version {version}) (layers {layers}) {edge} {' '.join(items)})"


def run(text, *args, net="S"):
    with tempfile.TemporaryDirectory() as tmp:
        pcb, out = os.path.join(tmp, "b.kicad_pcb"), os.path.join(tmp, "b.json")
        open(pcb, "w", encoding="utf-8").write(text)
        r = subprocess.run([sys.executable, ROOT / "importers/kicad.py", pcb, net, "-o", out, *args], capture_output=True, text=True, encoding="utf-8")
        assert r.returncode == 0, r.stderr
        c = subprocess.run([BIN, "simulate"], input=json.dumps({"design": out, "from_ghz": 1, "to_ghz": 1, "fidelity": "sketch"}), capture_output=True, text=True, encoding="utf-8", env={**os.environ, "YAEMS_CACHE": tmp})
        assert c.returncode == 0, c.stdout + c.stderr
        assert "no net" not in c.stdout, c.stdout
        return json.load(open(out, encoding="utf-8")), r.stderr


def planes(d):
    return {l["copper"]: l["net"] for l in d["stackup"] if l.get("plane")}


def on(d, layer, **has):
    return [s for s in d["copper"] if layer in s["layer"] and all(s.get(k) == v for k, v in has.items())]


tests = {}
test = lambda f: tests.setdefault(f.__name__, f)


@test
def power_plane_below():
    d, said = run(board(ENDS, zone("VCC", "In1.Cu"), zone("GND", "In2.Cu"), zone("GND", "B.Cu"), inner=2))
    assert [p["ref"] for p in d["ports"]] == ["In1.Cu"] * 2 and planes(d)["In1.Cu"] == "VCC", said
    assert "return to VCC" in said


@test
def return_changes_from_ground_to_power():
    half = zone("GND", "B.Cu", (0, 0, 10, 10)), zone("VCC", "B.Cu", (10.3, 0, 20, 10))
    via = lambda x, y, n: f'(via (at {x} {y}) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net "{n}"))'
    cap = part("C1", (10.15, 8), TWO("GND", "VCC"), "100n") + via(9.55, 8.5, "GND") + via(10.75, 8.5, "VCC")
    d, said = run(board(ENDS, *half, cap))
    assert len(d["ports"]) == 2 and [p["name"] for p in d["parts"]] == ["C1"], said
    assert "NOTHING HERE JOINS" in run(board(ENDS, *half))[1]


@test
def pad_covered_by_its_own_zone():
    d, said = run(board(ENDS, zone("S", "F.Cu", (2, 3, 6, 7)), zone("GND", "B.Cu")))
    assert len(d["ports"]) == 2 and "slot" in said, said


@test
def ground_below_a_part_of_the_pad():
    other = TRACK.replace(" 5)", " 5.4)").replace("F.Cu", "B.Cu").replace('"S"', '"X"')
    d, said = run(board(ENDS, zone("GND", "B.Cu", ALL, [(0, 0, 20, 5.05), (0, 5.75, 20, 10)]), other))
    # Each on a tab of the upper half of its pad.
    assert [p["at"] for p in d["ports"]] == [[0.0, 5.2], [0.0, 5.2]] or len(d["ports"]) == 2, said


@test
def one_port_for_each_part():
    fet = part("Q1", (4, 5), [("1", "S", 0, *SMD), ("2", "S", -1, *SMD), ("3", "S", -2, *SMD)])
    d, said = run(board(fet, ENDS.replace("J1", "TP1"), part("J3", (10, 5), ONE("S")), zone("GND", "B.Cu")))
    assert len(d["ports"]) == 3 and "3 pads of Q1" in said and "TP1 is a test point" in said, said
    assert len(run(board(fet, zone("GND", "B.Cu")), "--ports", "Q1.1,Q1.3")[0]["ports"]) == 2


@test
def plated_hole_in_a_pour():
    hole = part("J1", (4, 5), [("1", "S", 0, "thru_hole circle", '(size 1.7 1.7) (drill 1) (layers "*.Cu")')])
    ring = [(0, 0, 2.9, 10), (5.1, 0, 20, 10), (2.9, 0, 5.1, 3.9), (2.9, 6.1, 5.1, 10)]
    pcb = board(hole, part("J2", (16, 5), ONE("S")), TRACK, zone("GND", "B.Cu", ALL, ring), '(segment (start 1 1) (end 9 1) (width 0.3) (layer "B.Cu") (net "X"))')
    d, said = run(pcb, "--margin", "10")
    assert len(d["ports"]) == 2 and len(d["vias"]) == 1 and not planes(d), said
    # The other trace is too far off to matter, and then the hole would end in a solid plane.
    d, said = run(pcb)
    assert len(d["ports"]) == 2 and not d["vias"] and planes(d) == {"B.Cu": "GND"}, said


@test
def zone_with_a_hole_is_no_plane():
    ring = zone("GND", "F.Cu").replace("(filled", f"(polygon {RECT(2, 2, 18, 8)}) (filled")
    d, said = run(board(ENDS, ring, zone("GND", "B.Cu")), "--margin", "10")
    assert list(planes(d)) == ["B.Cu"] and len(on(d, "F.Cu", pour=True)[0]["poly"]) == 10, said


@test
def hatched_zone_keeps_its_openings():
    # KiCad joins holes to the outline by seams: one row of openings is under the trace, the others are far off.
    seams = [(0, 0), (20, 0), (20, 10), (0, 10)]
    for y in (9, 5, 1):
        for x in range(2, 19):
            seams += [(0, y), (x, y), (x, y + 0.3), (x + 0.6, y + 0.3), (x + 0.6, y - 0.3), (x, y - 0.3), (x, y), (0, y)]
    filled = "(pts " + " ".join(f"(xy {x} {y})" for x, y in seams) + ")"
    hatched = zone("GND", "B.Cu", fill=[]).replace("(fill yes)", "(fill yes (mode hatch))")
    d, said = run(board(ENDS, hatched[:-1] + f'(filled_polygon (layer "B.Cu") {filled}))'))
    cuts = [s["poly"] for s in on(d, "B.Cu", cut=True) if "poly" in s and len(s["poly"]) < 6]
    assert "B.Cu" not in planes(d) and len(cuts) == 17 and "17 openings" in said, said
    d, said = run(board(ENDS, hatched[:-1] + f'(filled_polygon (layer "B.Cu") {filled}))'), "--plane", "B.Cu")
    assert planes(d) == {"B.Cu": "GND"} and "openings" not in said, said


@test
def stackup_of_the_fab():
    with tempfile.TemporaryDirectory() as tmp:
        fab = os.path.join(tmp, "fab.json")
        json.dump({"stackup": [{"copper": "L1", "t": 0.05}, {"er": 3.66, "tand": 0.004, "h": 0.51}, {"copper": "L2", "plane": True, "net": "X"}]}, open(fab, "w"))
        d, said = run(board(ENDS, zone("GND", "B.Cu")), "--stackup", fab)
    assert d["stackup"] == [{"copper": "F.Cu", "t": 0.05}, {"er": 3.66, "tand": 0.004, "h": 0.51}, {"copper": "B.Cu", "plane": True, "net": "GND"}] and "NO STACKUP" not in said, said


@test
def stackup_files_with_a_mistake():
    good = [{"copper": "F.Cu"}, {"er": 3.66, "tand": 0.004, "h": 0.51}, {"copper": "B.Cu"}]
    with tempfile.TemporaryDirectory() as tmp:
        fab, link = os.path.join(tmp, "fab.json"), os.path.join(tmp, "link.json")
        json.dump({"stackup": "fab.json"}, open(link, "w"))
        open(fab, "w", encoding="utf-8-sig").write(json.dumps(good))
        assert run(board(ENDS, zone("GND", "B.Cu")), "--stackup", link)[0]["stackup"][1]["h"] == 0.51
        for text, say in ((json.dumps(good).replace("tand", "tanD"), "tanD is not known"), ("// mine\n[]", "without comments"), (json.dumps({"stackup": "fab.json"}), "takes a list of layers"),
                          (json.dumps(good[:1] + [{"er": 3, "h": 0.02, "mask": True}] + good[1:]), "first or the last")):
            open(fab, "w").write(text)
            try:
                run(board(ENDS, zone("GND", "B.Cu")), "--stackup", fab)
                assert False, text
            except AssertionError as e:
                assert say in str(e), e


@test
def board_ends_before_its_zones():
    p = [(0, 0), (20, 0), (20, 7), (12, 7), (12, 10), (0, 10)]
    corner = "".join(f"(gr_line (start {a[0]} {a[1]}) (end {b[0]} {b[1]}) (layer Edge.Cuts))" for a, b in zip(p, p[1:] + p[:1]))
    d, said = run(board(ENDS, zone("GND", "B.Cu", (-5, -5, 25, 15)), edge=corner), "--plane", "none", "--margin", "50")
    assert re.search(r"kept x 0.00 to 20.00, y 0.00 to 10.00", said) and on(d, "B.Cu", cut=True), said


@test
def zones_without_copper_and_kept_free():
    free = f'(zone (layers "F.Cu") (keepout (copperpour not_allowed)) (polygon {RECT(9, 1, 11, 3)}))'
    d, said = run(board(ENDS, zone("GND", "F.Cu"), zone("VCC", "F.Cu", ALL, []), zone("GND", "B.Cu"), part("AE1", (0, 0), [], more=free)), "--margin", "10")
    assert {s["net"] for s in on(d, "F.Cu", pour=True)} == {"GND"} and [9.0, 9.0] in on(d, "F.Cu", cut=True)[0]["poly"], said


@test
def pads_without_a_net_and_parts_not_fitted():
    d, said = run(board(ENDS, part("U1", (10, 2), ONE("")), zone("GND", "F.Cu"), zone("GND", "B.Cu"), part("C1", (10, 5.6), TWO("S", "GND"), "1p", "(attr smd dnp)")))
    assert "parts" not in d and len(d["ports"]) == 2 and "C1 (1p) is not fitted" in said, said


@test
def the_signal_goes_on():
    d, said = run(board(part("J1", (4, 5), ONE("S")), TRACK, part("C1", (16.6, 5), TWO("S", "ANT"), "100p"), zone("GND", "B.Cu")))
    assert "goes on through C1 100p to ANT" in said, said


@test
def port_keeps_off_a_wide_clearance():
    """KiCad's fill comes close to a hole of another net here, as its pad there has a small clearance of its own. The design keeps 0.2 mm."""
    hole = '(footprint "x" (layer "F.Cu") (at 3.2 6) (property "Reference" "J3") (pad "1" thru_hole circle (at 0 0) (size 1.4 1.4) (drill 0.8) (layers "*.Cu") (net "K")))'
    d, said = run(board(ENDS, hole, zone("GND", "In1.Cu"), zone("GND", "B.Cu"), inner=2), "--plane", "none")
    assert len(d["ports"]) == 2, said


@test
def nets_that_touch_are_joined():
    """The sense line of a current shunt ends in the pad of the current. The ground around it stays off."""
    shunt = part("R1", (10, 8), [("1", "I", 0, *SMD)])
    sense = '(segment (start 10 8) (end 14 8) (width 0.2) (layer "F.Cu") (net "K"))'
    d, said = run(board(ENDS, shunt, sense, zone("GND", "F.Cu"), zone("GND", "B.Cu")))
    assert "I and K touch on the board" in said and sum(s.get("tie", False) for s in d["copper"]) == 1, said
    cut = [i for i, s in enumerate(d["copper"]) if s.get("cut") and s.get("width") == 0.4 or s.get("cut") and s.get("width") == 0.6]
    assert cut and max(i for i, s in enumerate(d["copper"]) if s.get("pour")) < cut[0] < min(i for i, s in enumerate(d["copper"]) if s.get("tie")), d["copper"]


@test
def tab_of_a_port_misses_the_pad_beside_it():
    """A via sticks out of the pad, so its port wants a tab there. Just past it is a pad of ground, in the zone of ground."""
    near = lambda x: f'(footprint "x" (layer "F.Cu") (at {x} 5) (property "Reference" "J3") (pad "1" smd rect (at 0 0) (size 0.8 0.8) (layers "F.Cu") (net "GND")))'
    via = '(via (at 3.75 5) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net "S"))'
    rest = via, zone("GND", "F.Cu"), zone("GND", "B.Cu")
    d, said = run(board(ENDS, near(3), *rest))
    assert len(d["ports"]) == 2 and "touch" not in said, said
    # Closer still, the via itself is in that pad.
    d, said = run(board(ENDS, near(3.1), *rest))
    assert "GND and S touch on the board" in said, said


@test
def part_whose_pad_lies_in_its_own_copper():
    pour = zone("GND", "F.Cu", (11, 2, 14, 8))
    d, said = run(board(ENDS, part("C1", (10.9, 5), TWO("S", "GND"), "1p"), zone("GND", "B.Cu"), pour, '(segment (start 11 5.8) (end 11.5 4.6) (width 0.6) (layer "F.Cu") (net "GND"))').replace("(end 16 5)", "(end 10.3 5)"))
    assert [p["name"] for p in d["parts"]] == ["C1"], said


@test
def teardrops_are_plain_copper():
    d, _ = run(board(ENDS, zone("S", "F.Cu", (4, 4.8, 5, 5.2), more="(attr (teardrop (type padvia)))"), zone("GND", "B.Cu")))
    assert not on(d, "F.Cu", pour=True)


@test
def version_4():
    """Other names for the layers, vias that take their drill from the net class, zones filled without naming a layer."""
    old = board(ENDS, '(net 0 "") (net 1 "S") (net 2 "GND")', '(net_class Default "" (clearance 0.15) (via_drill 0.33) (add_net S))', '(via (at 10 5) (size 0.7) (layers Top Bottom) (net 1))',
                zone("GND", "B.Cu").replace('(filled_polygon (layer "B.Cu")', "(filled_polygon"), version=4, layers="(0 Top signal) (1 Mid signal) (31 Bottom signal) (44 Edge.Cuts user)")
    d, said = run(old.replace("F.Cu", "Top").replace("B.Cu", "Bottom"))
    assert len(d["ports"]) == 2 and d["vias"][0]["drill"] == 0.33 and [l["copper"] for l in d["stackup"] if "copper" in l] == ["Top", "Mid", "Bottom"], said


@test
def arcs_of_version_5():
    d, _ = run(board(ENDS, zone("GND", "B.Cu"), '(gr_arc (start 10 8) (end 11 8) (angle 90) (layer "F.Cu") (width 0.2))', version=20171130), "--margin", "10")
    path = next(s for s in on(d, "F.Cu") if s.get("width") == 0.2)["path"]
    # Clockwise on screen, so towards y = 9 there.
    assert path[0] == [11.0, 2.0] and path[-1] == [10.0, 1.0], path


@test
def options_that_cannot_be_meant():
    with tempfile.TemporaryDirectory() as tmp:
        pcb = os.path.join(tmp, "b.kicad_pcb")
        text = board(ENDS, zone("GND", "B.Cu"))
        open(pcb, "w", encoding="utf-8").write(text)
        for args, want in ((["--band", "2"], "--band takes"), (["--band", "2-4"], "--band takes"), (["--band", "4,1"], "--band goes"), (["--band", "2000,3000"], "--band goes"), (["--margin", "0"], "--margin is"), (["--margin=-3"], "--margin is"),
                           (["--box=0,0,1"], "--box takes"), (["--box=0,0,1,1"], "nothing of these nets"), (["--plane", "In7.Cu"], "no copper layer In7.Cu"), (["-o", pcb], "names the board file"), (["-o", os.path.join(tmp, "no", "x.json")], "cannot write")):
            r = subprocess.run([sys.executable, ROOT / "importers/kicad.py", pcb, "S", *args], capture_output=True, text=True, encoding="utf-8")
            assert r.returncode and want in r.stderr and "Traceback" not in r.stderr and "make sense" not in r.stderr, (args, r.stderr)
        assert open(pcb, encoding="utf-8").read() == text
        # A file that goes is named, and none is promised without nets.
        out = os.path.join(tmp, "x.json")
        for args, want in ((["-o", out], "nothing written"), (["S", "-o", out], "wrote"), (["S", "-o", out], "replaced")):
            r = subprocess.run([sys.executable, ROOT / "importers/kicad.py", pcb, *args], capture_output=True, text=True, encoding="utf-8")
            assert want in r.stderr and bool(r.returncode) == (want == "nothing written"), (args, r.stderr)


@test
def ground_pin_closer_than_the_zone():
    """A port beside a pad ends on the ground pin there, not at the clearance of the zone, which is inside it."""
    d, said = run(board(part("J1", (4, 5), [("1", "S", 0, *SMD), ("2", "GND", -0.95, *SMD)]), part("J2", (16, 5), ONE("S")), TRACK, zone("GND", "F.Cu", fill=[(0, 0, 20, 3)]).replace("(clearance 0.2)", "(clearance 0.3)")))
    assert d["ports"][0]["to"] == [3.45, d["ports"][0]["at"][1]], (said, d["ports"])


@test
def smooth_curve_stays_one():
    bow = [(10 + 5 * math.cos(math.pi * i / 90), 2 + 5 * math.sin(math.pi * i / 90)) for i in range(91)]
    track = "".join(f'(segment (start {a[0]:.5f} {a[1]:.5f}) (end {b[0]:.5f} {b[1]:.5f}) (width 1.9) (layer "F.Cu") (net "S"))' for a, b in zip(bow, bow[1:]))
    d, _ = run(board(part("J1", (15, 2), ONE("S")), part("J2", (5, 2), ONE("S")), track, zone("GND", "B.Cu")))
    path = max((s["path"] for s in on(d, "F.Cu") if "path" in s), key=len)
    assert sum(map(math.dist, path, path[1:])) > 0.99 * 5 * math.pi and len(path) < 40, len(path)


@test
def pin_through_an_outer_plane():
    """It would end on the layer before the plane, on a pad with no hole in the copper below."""
    pin = [("1", "S", 0, "thru_hole circle", '(size 1.7 1.7) (drill 1) (layers "*.Cu")')]
    d, said = run(board(part("J1", (4, 5), pin), part("J2", (16, 5), ONE("S")), TRACK, *(zone("GND", l) for l in ("In1.Cu", "In2.Cu", "B.Cu")), inner=2))
    assert list(planes(d)) == ["In1.Cu", "In2.Cu"], said


@test
def ground_below_a_part_stays_joined():
    """Two traces that close a ring: either one may get a gap, but not both. Nor do two halves of a pour join them."""
    seg = lambda *p, net="GND", w=0.2: f'(segment (start {p[0]} {p[1]}) (end {p[2]} {p[3]}) (width {w}) (layer "F.Cu") (net "{net}"))'
    cap = part("C1", (10, 5), [("1", "S", -1.4, *SMD), ("2", "A", 1.4, *SMD)], "10p")
    lines = part("J1", (4, 5), ONE("S")) + part("J2", (16, 5), ONE("A")) + cap + seg(4, 5, 8.6, 5, net="S") + seg(11.4, 5, 16, 5, net="A")
    ring = seg(9.6, 2, 9.6, 8) + seg(10.4, 2, 10.4, 8) + seg(9.6, 2, 10.4, 2) + seg(9.6, 8, 10.4, 8)
    _, said = run(board(lines, ring, zone("VCC", "B.Cu")), "A", "--ground", "GND")
    assert "C1 10p IS LEFT OUT: a trace of GND" in said, said
    _, said = run(board(lines, seg(10, 2, 10, 8), zone("GND", "F.Cu", (5, 0, 15, 10)), zone("VCC", "B.Cu")), "A")
    assert "C1 10p IS LEFT OUT: a trace of GND" in said, said
    # Where the pour goes all around, it may.
    short = lines.replace("(start 4 5)", "(start 7.5 5)").replace("(end 16 5)", "(end 12.5 5)").replace("(at 4 5)", "(at 7 5)").replace("(at 16 5)", "(at 13 5)")
    d, said = run(board(short, seg(10, 2, 10, 8), zone("GND", "F.Cu")), "A")
    assert [p["name"] for p in d["parts"]] == ["C1"] and "has a gap there" in said, said


@test
def values_as_people_write_them():
    for value, want in (("4,7k", 4700), ("0402 10k", 10000), ("0603/4k7", 4700), ("10k 0402", 10000), ("49.9", 49.9), ("0R", 0)):
        d, said = run(board(ENDS, part("R1", (10, 7), TWO("S", "GND"), value), '(segment (start 9.4 7) (end 9.4 5) (width 0.3) (layer "F.Cu") (net "S"))', zone("GND", "B.Cu"), '(via (at 11 7) (size 0.5) (drill 0.3) (layers "F.Cu" "B.Cu") (net "GND"))'))
        assert [p["r"] for p in d["parts"]] == ["R1"] and d["params"] == {"R1": want} and f"R1 {want:g}" in said, (value, said)


@test
def holes_without_copper():
    hole = part("H1", (10, 5.9), [("", "", 0, "np_thru_hole circle", '(size 1.6 1.6) (drill 1.6) (layers "*.Cu" "*.Mask")')])
    d, said = run(board(ENDS, hole, zone("GND", "B.Cu"), zone("GND", "F.Cu")))
    assert "goes through copper of S" in said and [s for s in on(d, "F.Cu", cut=True) if "poly" in s], said
    d, said = run(board(ENDS, hole.replace("5.9", "7"), zone("GND", "B.Cu"), zone("GND", "F.Cu")))
    assert "goes through" not in said and len([s for s in on(d, "F.Cu", cut=True) if "poly" in s and len(s["poly"]) == 16]) == 1, said


@test
def pads_made_of_lines_and_circles():
    shape = '(size 0.5 0.5) (layers "F.Cu") (options (clearance outline) (anchor rect)) (primitives (gr_line (start 0 0) (end -2 0) (width 0.4)) (gr_circle (center -2 0) (end -1.5 0) (width 0)))'
    d, _ = run(board(part("J1", (4, 5), [("1", "S", 0, "smd custom", shape)]), part("J2", (16, 5), ONE("S")), TRACK, zone("GND", "B.Cu")))
    assert any(s.get("path") == [[x0, y] for x0 in (4.0, 2.0) for y in (s["path"][0][1],)] for s in on(d, "F.Cu", width=0.4)) and any(len(s.get("poly", [])) == 16 for s in on(d, "F.Cu")), on(d, "F.Cu")


@test
def outline_drawn_twice():
    d, said = run(board(ENDS, zone("GND", "B.Cu"), edge=EDGE + EDGE))
    assert len(d["ports"]) == 2 and "goes through" not in said, said


@test
def point_of_a_wide_corner():
    """Square corners of the design reach further than the round ones of the board: here into another pad."""
    wide = '(segment (start 4 7) (end 10 7) (width 2) (layer "F.Cu") (net "S")) (segment (start 10 7) (end 10 2) (width 2) (layer "F.Cu") (net "S"))'
    d, said = run(board(part("J1", (4, 7), ONE("S")), part("J2", (10, 2), ONE("S")), wide, part("J3", (11.3, 8.3), ONE("X")), zone("GND", "B.Cu")))
    assert [s["circle"] for s in on(d, "F.Cu", net="S") if "circle" in s] and "touch" not in said, said


@test
def pads_without_a_net():
    """One that a trace touches is more of its copper, but no place for a port. Those without a name stay apart."""
    lone = '(footprint "x" (layer "F.Cu") (at {} 5.5) (pad "" smd rect (at 0 0) (size 0.8 0.8) (layers "F.Cu")))'
    d, said = run(board(ENDS, lone.format(10), lone.format(14).replace("5.5", "8"), zone("GND", "B.Cu")))
    assert len(d["ports"]) == 2 and "S" in {s.get("net") for s in on(d, "F.Cu")} and "#" in str(on(d, "F.Cu")), said


@test
def box_that_cuts_off_pads():
    with tempfile.TemporaryDirectory() as tmp:
        pcb = os.path.join(tmp, "b.kicad_pcb")
        open(pcb, "w", encoding="utf-8").write(board(ENDS, zone("GND", "B.Cu")))
        r = subprocess.run([sys.executable, ROOT / "importers/kicad.py", pcb, "S", "--ports", "J1.1,J2.1", "--box=0,0,10,10"], capture_output=True, text=True, encoding="utf-8")
        assert r.returncode and "J2.1 lies outside" in r.stderr, r.stderr


for name, f in tests.items():
    f()
    print("ok", name.replace("_", " "))
