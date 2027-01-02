#!/usr/bin/env python3
"""Small boards with one odd thing each, as tscircuit writes or wrote them: what the importer makes of them.
Usage: tests/tscircuit/odd.py [yaems binary]"""
import json, math, os, pathlib, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
BIN = sys.argv[1] if len(sys.argv) > 1 else ROOT / "target/release/yaems"
TOOL = ROOT / "importers/tscircuit.py"
P = lambda x, y, **k: {"x": x, "y": y, **k}


def board(*items, layers=2, **more):
    """20 x 10 mm around the origin."""
    flat = [x for i in items for x in (i if isinstance(i, list) else [i])]
    return [{"type": "pcb_board", "pcb_board_id": "b", "center": P(0, 0), "width": 20, "height": 10, "thickness": 0.37 if layers == 2 else 1.6, "num_layers": layers, "material": "fr4", **more}] + flat


def net(name, **more):
    return {"type": "source_net", "source_net_id": "net_" + name, "name": name, "member_source_group_ids": [], "is_ground": name == "GND", "subcircuit_connectivity_map_key": "key_" + name, **more}


NETS = [net("S"), net("GND")]
RECT = dict(shape="rect", width=0.8, height=0.8)


def part(ref, pads, ftype="simple_chip", fit=True, group=None, id=None, **value):
    """`pads`: net, x, y and the shape of each."""
    i = id or ref
    out = [{"type": "source_component", "source_component_id": "c_" + i, "ftype": ftype, "name": ref, "source_group_id": group, **value},
           {"type": "pcb_component", "pcb_component_id": "pc_" + i, "source_component_id": "c_" + i, "center": P(0, 0), "width": 1, "height": 1, "layer": "top", "rotation": 0, "do_not_place": not fit}]
    for k, (n, x, y, shape) in enumerate(pads, 1):
        kind = "pcb_plated_hole" if "hole_diameter" in shape or "hole_width" in shape else "pcb_smtpad"
        out += [{"type": "source_port", "source_port_id": f"s_{i}_{k}", "source_component_id": "c_" + i, "name": f"pin{k}", "pin_number": k, "port_hints": [f"pin{k}", str(k)]},
                {"type": "pcb_port", "pcb_port_id": f"p_{i}_{k}", "source_port_id": f"s_{i}_{k}", "pcb_component_id": "pc_" + i, "x": x, "y": y, "layers": ["top"]},
                {"type": kind, kind + "_id": f"pad_{i}_{k}", "pcb_port_id": f"p_{i}_{k}", "pcb_component_id": "pc_" + i, "layer": "top", "layers": ["top", "bottom"], "x": x, "y": y, **shape}]
        if n:
            out.append({"type": "source_trace", "source_trace_id": f"t_{i}_{k}", "connected_source_port_ids": [f"s_{i}_{k}"], "connected_source_net_ids": ["net_" + n]})
    return out


def trace(n, *points, width=0.3, layer="top", **more):
    return {"type": "pcb_trace", "pcb_trace_id": f"tr{points}", "source_trace_id": None, "connection_name": "net_" + n, "route": [p if isinstance(p, dict) else dict(P(*p), route_type="wire", width=width, layer=layer) for p in points], **more}


def pour(n, layer, box=(-10, -5, 10, 5), gaps=(), **more):
    x0, y0, x1, y1 = box
    return {"type": "pcb_copper_pour", "pcb_copper_pour_id": "pour", "shape": "brep", "layer": layer, "source_net_id": "net_" + n, "brep_shape": {"outer_ring": {"vertices": [P(x0, y0), P(x0, y1), P(x1, y1), P(x1, y0)]}, "inner_rings": [{"vertices": g} for g in gaps]}, **more}


SQUARE = lambda x, y, r: [P(x - r, y - r), P(x + r, y - r), P(x + r, y + r), P(x - r, y + r)]
ROUND = lambda x, y, r: [P(x, y - r, bulge=1), P(x, y + r, bulge=1)]
ENDS = part("J1", [("S", -6, 0, RECT)]) + part("J2", [("S", 6, 0, RECT)]) + [trace("S", (-6, 0), (6, 0))]
BOTTOM = pour("GND", "bottom")


def convert(items, *args, nets=("S",)):
    with tempfile.TemporaryDirectory() as tmp:
        src, out = os.path.join(tmp, "b.circuit.json"), os.path.join(tmp, "b.json")
        json.dump(items, open(src, "w", encoding="utf-8"))
        r = subprocess.run([sys.executable, TOOL, src, *nets, "-o", out, *args], capture_output=True, text=True, encoding="utf-8")
        return r.returncode, r.stderr, json.load(open(out, encoding="utf-8")) if r.returncode == 0 else None


def run(items, *args, nets=("S",)):
    code, said, d = convert(items, *args, nets=nets)
    assert code == 0, said
    with tempfile.TemporaryDirectory() as tmp:
        c = subprocess.run([BIN, "simulate"], input=json.dumps({"design": d, "from_ghz": 1, "to_ghz": 1, "fidelity": "sketch"}), capture_output=True, text=True, encoding="utf-8", env={**os.environ, "YAEMS_CACHE": tmp})
    assert c.returncode == 0, c.stdout + c.stderr + said
    return d, said


def planes(d):
    return {l["copper"]: l["net"] for l in d["stackup"] if l.get("plane")}


def on(d, layer, **has):
    return [s for s in d["copper"] if layer in s["layer"] and all(s.get(k) == v for k, v in has.items())]


def area(p):
    return abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(p, p[1:] + p[:1]))) / 2


def near(p, q, by=2e-3):
    return all(abs(a - b) < by for a, b in zip(p, q))


WIDE = ("--margin", "50", "--plane", "none")  # The whole board, its corner at (-10, -5).
tests = {}
test = lambda f: tests.setdefault(f.__name__, f)


@test
def plain_board():
    d, said = run(board(NETS, ENDS, BOTTOM))
    assert planes(d) == {"bottom": "GND"} and len(d["ports"]) == 2 and "ground is GND" in said, said
    assert d["stackup"][1]["h"] == 0.3 and "NO STACKUP" in said, d["stackup"]
    assert len(on(d, "top", width=0.3)) == 1


@test
def pads_of_every_shape():
    """Turned anticlockwise, where y points up; circles and ends of pills become half an octagon, 5% larger than round."""
    shapes = [(dict(shape="rotated_rect", width=2, height=0.5, ccw_rotation=90), 1.0), (dict(shape="circle", radius=0.5), math.pi / 4), (dict(shape="pill", width=2, height=0.6, radius=0.3), 1.4 * 0.6 + math.pi * 0.09),
              (dict(shape="rotated_pill", width=2, height=0.6, radius=0.3, ccw_rotation=30), 1.4 * 0.6 + math.pi * 0.09), (dict(shape="circle", outer_diameter=1, hole_diameter=0.5), math.pi / 4),
              (dict(shape="pill", outer_width=2, outer_height=0.8, hole_width=1.4, hole_height=0.4, ccw_rotation=0), 1.2 * 0.8 + math.pi * 0.16), (dict(shape="rect", width=1, height=1, rect_border_radius=0.3), 1 - 0.09 * (4 - math.pi))]
    for shape, want in shapes:
        d, said = run(board(NETS, ENDS, BOTTOM, part("U1", [("S", 0, 0, shape), ("GND", 4, 3, RECT)])), *WIDE)
        got = [s["poly"] for s in on(d, "top", net="S") if "poly" in s and near([(max(p[i] for p in s["poly"]) + min(p[i] for p in s["poly"])) / 2 for i in (0, 1)], (10, 5))]
        assert len(got) == 1 and -0.02 < area(got[0]) / want - 1 < 0.06, (shape, got, want)
        if shape.get("ccw_rotation") == 90:
            assert max(p[1] for p in got[0]) == 6, got
        if shape.get("ccw_rotation") == 30:
            # Its far end is up on the right.
            assert max(got[0], key=lambda p: p[0])[1] > 5, got


@test
def pads_with_the_hole_off_the_middle():
    d, _ = run(board(NETS, ENDS, BOTTOM, part("U1", [("S", 0, 0, dict(shape="circular_hole_with_rect_pad", hole_shape="circle", pad_shape="rect", hole_diameter=0.5, rect_pad_width=2, rect_pad_height=1, hole_offset_x=0.6, hole_offset_y=0.2, rect_ccw_rotation=0))])), *WIDE)
    v = d["vias"][0]
    # Its ring stays on the pad, which ends 0.3 mm from the middle of the hole.
    assert v["at"] == [10.6, 5.2] and v["drill"] == 0.5 and v["pad"] <= 0.6, v
    d, _ = run(board(NETS, ENDS, BOTTOM, part("U1", [("S", 0, 0, dict(shape="hole_with_polygon_pad", hole_shape="circle", hole_diameter=0.5, pad_outline=[P(-1, -1), P(2, -1), P(2, 1), P(-1, 1)], hole_offset_x=1, hole_offset_y=0, ccw_rotation=90))])), *WIDE)
    assert near(d["vias"][0]["at"], (10, 6)) and any(near(p, (9, 7)) for s in on(d, "top", net="S") if "poly" in s for p in s["poly"]), d


@test
def polygon_pads():
    # One that is a rectangle in truth, and one that is not.
    d, said = run(board(NETS, part("J1", [("S", -6, 0, dict(shape="polygon", points=[P(-7, -1), P(-5, -1), P(-5, 1), P(-7, 1)]))]), part("J2", [("S", 6, 0, dict(shape="polygon", points=[P(5, -1), P(8, 0), P(5, 1)]))]), trace("S", (-6, 0), (6, 0)), BOTTOM), *WIDE)
    assert len(d["ports"]) == 2 and d["ports"][0]["at"][0] == 3, said
    assert sorted(round(area(s["poly"]), 2) for s in on(d, "top", net="S") if "poly" in s)[-2:] == [3, 4], d


@test
def gaps_of_a_pour_stay_as_they_are():
    gaps = [SQUARE(-6, 0, 0.9), SQUARE(6, 0, 0.9), [P(-5.1, -0.45), P(5.1, -0.45), P(5.1, 0.45), P(-5.1, 0.45)]]
    d, said = run(board(NETS, ENDS, BOTTOM, pour("GND", "top", gaps=gaps)), *WIDE)
    i = d["copper"].index(on(d, "top", pour=True)[0])
    assert [s.get("cut") for s in d["copper"][i + 1:i + 4]] == [True] * 3 and len(d["copper"][i + 3]["poly"]) == 4, d["copper"]
    # The smallest of them was 0.3 mm here, and none is made wider.
    assert d["copper"][i]["clear"] == 0.2, d["copper"][i]
    tight = [SQUARE(-6, 0, 0.5), SQUARE(6, 0, 0.5), [P(-5.5, -0.25), P(5.5, -0.25), P(5.5, 0.25), P(-5.5, 0.25)]]
    assert on(run(board(NETS, ENDS, BOTTOM, pour("GND", "top", gaps=tight)), *WIDE)[0], "top", pour=True)[0]["clear"] == 0.09


@test
def hatched_pour_keeps_its_openings_near_the_net():
    gaps = [SQUARE(-8 + i, y, 0.3) for i in range(17) for y in (-4, 0, 4)]
    d, said = run(board(NETS, ENDS, pour("GND", "bottom", gaps=gaps)))
    assert not planes(d) and len(on(d, "bottom", cut=True)) == 17 and "17 openings" in said, said
    assert planes(run(board(NETS, ENDS, pour("GND", "bottom", gaps=gaps)), "--plane", "bottom")[0]) == {"bottom": "GND"}


@test
def port_beside_its_pad():
    """Nothing below, so it returns to the pour around the pad, where the gap ends."""
    gaps = [SQUARE(-6, 0, 0.55), SQUARE(6, 0, 0.55), [P(-5.5, -0.3), P(5.5, -0.3), P(5.5, 0.3), P(-5.5, 0.3)]]
    d, said = run(board(NETS, ENDS, pour("GND", "top", gaps=gaps)), *WIDE)
    assert [near(p["to"], (3.45 if k == 0 else 16.55, 5), 0.01) for k, p in enumerate(d["ports"])] == [True, True], (d["ports"], said)


@test
def round_gaps_and_arcs():
    _, _, d = convert(board(NETS, ENDS, pour("GND", "bottom", gaps=[ROUND(0, 3, 0.5)]), {"type": "pcb_hole", "pcb_hole_id": "h", "hole_shape": "circle", "hole_diameter": 0.6, "x": 0, "y": 3}), *WIDE)
    assert [10, 8, 0.5] in [s.get("circle") for s in on(d, "bottom", cut=True)], d["copper"]
    # A quarter circle for the corner at (6, -1): outwards if it runs anticlockwise, and inwards if not.
    for bulge, want in ((math.tan(math.pi / 8), 1), (-math.tan(math.pi / 8), -1)):
        x = pour("GND", "bottom")
        x["brep_shape"]["outer_ring"]["vertices"] = [P(-10, -5), P(6, -5), P(6, -3, bulge=bulge), P(4, -1), P(-10, -1)]
        poly = on(convert(board(NETS, ENDS, x), *WIDE)[2], "bottom", pour=True)[0]["poly"]
        flat = 16 * 4 - 2
        assert abs(area(poly) - flat - want * (math.pi - 2)) < 0.06, (bulge, area(poly))


@test
def pour_without_gaps():
    """In 2025 pill-shaped pads got none. Rectangles and polygons never have any."""
    d, said = run(board(NETS, ENDS, BOTTOM, pour("GND", "top")), *WIDE)
    assert "covers S in the file, a short circuit" in said and on(d, "top", pour=True)[0]["clear"] == 0.2, said
    d, said = run(board(NETS, ENDS, {"type": "pcb_copper_pour", "pcb_copper_pour_id": "p", "shape": "rect", "layer": "bottom", "source_net_id": "net_GND", "center": P(0, 0), "width": 20, "height": 10}))
    assert planes(d) == {"bottom": "GND"} and "short" not in said, said


@test
def vias_without_a_net():
    via = lambda y, **k: {"type": "pcb_via", "pcb_via_id": "v", "x": 0, "y": y, "hole_diameter": 0.2, "outer_diameter": 0.4, "layers": ["top", "bottom"], **k}
    d, said = run(board(NETS, ENDS, pour("GND", "bottom", gaps=[ROUND(0, 3, 0.2)]), via(3)), *WIDE)
    assert d["vias"][0]["net"] == "GND" and "took GND, which it touches" in said and not on(d, "bottom", cut=True, circle=[10, 8, 0.2]), said
    d, said = run(board(NETS, ENDS, pour("GND", "bottom", gaps=[ROUND(0, 3, 0.4)]), via(3)), *WIDE)
    assert d["vias"][0]["net"] == "(no net)" and "touches nothing" in said, said
    # Any one of these says it.
    for k in (dict(source_net_id="net_GND"), dict(subcircuit_connectivity_map_key="key_GND"), dict(pcb_trace_id="tr")):
        d, said = run(board(NETS, ENDS, BOTTOM, via(3, **k), dict(trace("GND", (0, 3), (1, 3)), pcb_trace_id="tr")), *WIDE)
        assert d["vias"][0]["net"] == "GND" and "no net" not in said, said


@test
def vias_in_a_trace_are_there_twice():
    hop = trace("S", (-6, 0), (0, 0), P(0, 0, route_type="via", from_layer="top", to_layer="bottom"), dict(P(0, 0), route_type="wire", width=0.3, layer="bottom"), dict(P(0, 3), route_type="wire", width=0.3, layer="bottom"))
    d, _ = run(board(NETS, ENDS[:-1], hop, {"type": "pcb_via", "pcb_via_id": "v", "pcb_trace_id": hop["pcb_trace_id"], "x": 0, "y": 0, "hole_diameter": 0.25, "outer_diameter": 0.5, "layers": ["top", "bottom"]}, pour("GND", "bottom", (2, -5, 10, 5)), pour("GND", "bottom", (-10, -5, -2, 5))), *WIDE)
    assert [(v["drill"], v["pad"], v["net"]) for v in d["vias"]] == [(0.25, 0.5, "S")] and len(on(d, "bottom", net="S", width=0.3)) == 1, d


@test
def tapers_and_lost_vias():
    wide = trace("S", dict(P(-6, 0), route_type="wire", width=0.3, layer="top", start_width=0.2, end_width=0.8, width_interpolation_mode="linear"), (6, 0))
    d, _ = run(board(NETS, ENDS[:-1], wide, BOTTOM), *WIDE)
    assert any(abs(area(s["poly"]) - 6) < 1e-2 for s in on(d, "top", net="S") if "poly" in s), d
    _, said, _ = convert(board(NETS, ENDS[:-1], trace("S", (-6, 0), dict(P(0, 0), route_type="wire", width=0.3, layer="bottom"), (6, 0)), BOTTOM))
    assert "from top to bottom without a via near (0.00, 0.00)" in said, said


@test
def lengths_with_units():
    d, _ = run(board(NETS, ENDS[:-1], trace("S", (-6, 0), (6, 0), width="12mil"), BOTTOM))
    assert on(d, "top", width=0.3048), d


@test
def parts_and_their_values():
    two = lambda a, b: [(a, -0.6, 0, RECT), (b, 0.6, 0, RECT)]
    halves = part("J1", [("S", -6, 0, RECT)]) + part("J2", [("T", 6, 0, RECT)]) + [trace("S", (-6, 0), (-0.6, 0)), trace("T", (0.6, 0), (6, 0))]
    for kind, value, want in (("resistor", dict(resistance=4700), {"r": 4700}), ("capacitor", dict(capacitance=2.2e-12), {"c_pf": 2.2}), ("inductor", dict(inductance=2.7e-9), {"l_nh": 2.7}), ("resistor", dict(resistance="1k"), {"r": 1000})):
        # Its name says nothing about it.
        d, said = run(board(NETS, net("T"), halves, part("3.MATCH", two("S", "T"), "simple_" + kind, **value), BOTTOM), nets=("S", "T"))
        (kind, value), = want.items()
        assert len(d["parts"]) == 1 and d["parts"][0][kind] == "_3_MATCH" and d["params"] == {"_3_MATCH": value} and len(d["ports"]) == 2, said
    d, said = run(board(NETS, net("T"), halves, part("R1", two("S", "T"), "simple_resistor", fit=False, resistance=50), BOTTOM), nets=("S", "T"))
    assert "parts" not in d and "R1 (50) is not fitted" in said, said


@test
def value_that_tscircuit_misread():
    c = lambda shown: run(board(NETS, ENDS, part("C1", [("S", 0, 0.5, RECT), ("GND", 0, 2, RECT)], ftype="simple_capacitor", capacitance=4e-12, display_capacitance=shown), BOTTOM))[1]
    assert "Write 4.7pF" in c("4p7") and "Write" not in c("4pF") + c("4p0")


@test
def equal_names_in_two_blocks():
    group = lambda n: {"type": "source_group", "source_group_id": "g" + n, "name": n, "is_subcircuit": True, "subcircuit_id": "sub" + n, "parent_source_group_id": "top"}
    top = {"type": "source_group", "source_group_id": "top", "is_subcircuit": True, "was_automatically_named": True, "subcircuit_id": "subtop"}
    own = lambda n: net("X", source_net_id="net_X" + n, subcircuit_id="sub" + n, subcircuit_connectivity_map_key="key_X" + n)
    b = board(net("GND"), own("A"), own("B"), group("A"), group("B"), top, part("J1", [("XA", -6, 0, RECT)], group="gA", id="one"), part("J1", [("XB", 6, 0, RECT)], group="gB", id="two"), trace("XA", (-6, 0), (-2, 0)), trace("XB", (2, 0), (6, 0)), BOTTOM)
    for name in ("A.X", ".A .J1 > .pin1", "A.J1.1"):
        d, said = run(b, nets=(name,))
        assert "port 1 is A.J1 pad 1 on A.X" in said and len(d["ports"]) == 1, said
    code, said, _ = convert(b, nets=("X",))
    assert code and "say which, A.X or B.X" in said, said


@test
def layers_and_stackup():
    d, said = run(board(NETS, ENDS, pour("GND", "inner1"), pour("GND", "inner2"), BOTTOM, layers=4))
    assert planes(d) == dict.fromkeys(("inner1", "inner2", "bottom"), "GND") and [l["h"] for l in d["stackup"] if "h" in l] == [0.2, 1.06, 0.2], d["stackup"]
    layer = lambda n: {"layer_type": "copper", "layer": n, "thickness": 0.03}
    stack = {"type": "pcb_stackup", "pcb_stackup_id": "s", "pcb_board_id": "b", "layers": [{"layer_type": "soldermask", "thickness": 0.02, "relative_permittivity": 3.3}, layer("top"), {"layer_type": "dielectric", "thickness": 0.5, "relative_permittivity": 3.66, "loss_tangent": 0.004}, layer("bottom")]}
    d, said = run(board(NETS, ENDS, BOTTOM, stack))
    assert "NO STACKUP" not in said and d["stackup"][2] == {"er": 3.66, "tand": 0.004, "h": 0.5} and d["stackup"][0]["mask"], said
    assert "polyimide" in run(board(NETS, ENDS, BOTTOM, material="flex"))[1]


@test
def edge_and_cutouts():
    shape = [P(-10, -5), P(10, -5), P(10, 2), P(2, 2), P(2, 5), P(-10, 5)]
    cut = [{"type": "pcb_cutout", "pcb_cutout_id": "c", "shape": "rect", "center": P(0, -3), "width": 4, "height": 1, "rotation": 90}, {"type": "pcb_cutout", "pcb_cutout_id": "d", "shape": "path", "route": [P(-8, -4), P(-4, -4)], "slot_width": 0.5}]
    d, _ = run(board(NETS, ENDS, BOTTOM, *cut, outline=shape), *WIDE)
    holes = [s["poly"] for s in d["copper"] if s.get("cut") and "poly" in s]
    assert sorted(round(area(p), 2) for p in holes) == [2.25, 4, 24] and any(near(max(p), (10.5, 4)) for p in holes), holes


@test
def box_has_y_up():
    d, said = run(board(NETS, ENDS, BOTTOM), "--box=-10,-2,0,4", "--plane", "none")
    assert "kept x -10.00 to 0.00, y -2.00 to 4.00" in said and "(0, 0) in the design is (-10.00, -2.00)" in said and d["ports"][0]["at"][1] in (1.6, 2, 2.4), said


@test
def errors_of_tscircuit_are_passed_on():
    assert "reports 1 error on this board" in run(board(NETS, ENDS, BOTTOM, {"type": "pcb_trace_error", "message": "no way through"}))[1]


ALONE = lambda x: [s["at"] for s in x["ports"]]
R1 = lambda **k: part("R1", [("S", -0.95, 0, dict(RECT, height=1)), ("T", 0.95, 0, dict(RECT, height=1))], ftype="simple_resistor", resistance=22)
LINE = board(net("S"), net("T"), net("X"), net("GND"), part("J1", [("S", -6, 0, RECT)]), part("J2", [("T", 6, 0, RECT)]), R1(), trace("T", (0.95, 0), (6, 0)), BOTTOM)[1:]


@test
def trace_that_ends_on_the_edge_of_its_pad():
    for a, b in ((-1, 1), (1, -1)):
        d, said = run(board(NETS, part("J1", [("S", 6 * a, 0, RECT)]), part("J2", [("S", 6 * b, 0, RECT)]), trace("S", (5.6 * a, 0), (5.6 * b, 0)), BOTTOM))
        assert sorted(ALONE(d)) == [[3.6, 4.4], [16.4, 4.4]], said


@test
def traces_below_a_part():
    foreign = run(board(LINE, trace("S", (-6, 0), (-0.95, 0)), trace("X", (0, -4), (0, 4))), nets=("S", "T"))
    assert len(foreign[0]["parts"]) == 1 and len(on(foreign[0], "top", net="X", width=0.3)) == 2 and "a trace of X runs below R1" in foreign[1], foreign
    ground = run(board(LINE, trace("S", (-6, 0), (-0.95, 0)), trace("GND", (0, -4), (0, 4))), nets=("S", "T"))
    assert "parts" not in ground[0] and len(ground[0]["ports"]) == 4 and "R1 22 IS LEFT OUT" in ground[1], ground
    via = lambda y: {"type": "pcb_via", "x": 0, "y": y, "outer_diameter": 0.6, "hole_diameter": 0.3, "layers": ["top", "bottom"], "source_net_id": "net_GND"}
    ground = run(board(LINE, trace("S", (-6, 0), (-0.95, 0)), trace("GND", (0, -4), (0, 4)), via(-4), via(4)), nets=("S", "T"))
    assert len(ground[0]["parts"]) == 1 and len(on(ground[0], "top", net="GND", width=0.3)) == 2, ground
    # Its own trace leaves the pad below it: nothing may take it off the pad.
    for w in (0.2, 1.0):
        d, said = run(board(LINE, trace("S", (-0.95, 0), (-0.55 if w > 0.5 else -0.2, 0), (-0.55 if w > 0.5 else -0.2, -2), (-6, -2), (-6, 0), width=w)), nets=("S", "T"))
        with tempfile.TemporaryDirectory() as tmp:
            c = subprocess.run([BIN, "simulate"], input=json.dumps({"design": d, "from_ghz": 0.1, "to_ghz": 0.1, "fidelity": "sketch"}), capture_output=True, text=True, encoding="utf-8", env={**os.environ, "YAEMS_CACHE": tmp}).stdout
        assert "S21: -1.7" in c, c + said


@test
def openings_in_the_ground_below():
    split = [pour("GND", "bottom", (-10, -5, -0.4, 5)), pour("GND", "bottom", (0.4, -5, 10, 5))]
    beside = [pour("GND", "bottom", (-10, -5, 10, 0.2))]
    slot = [pour("GND", "bottom", gaps=[[P(0, 0.3), P(0.6, 0.3), P(0.6, 4), P(0, 4)]])]
    for odd in (split, beside, slot):
        d, said = run(board(NETS, ENDS, odd))
        assert not planes(d), said
    assert planes(run(board(NETS, ENDS, BOTTOM))[0]) == {"bottom": "GND"}


@test
def holes_through_copper():
    d, said = run(board(NETS, ENDS, BOTTOM, {"type": "pcb_hole", "x": 0, "y": 0.4, "hole_shape": "circle", "hole_diameter": 0.7}, {"type": "pcb_cutout", "shape": "circle", "center": P(-6, 0.4), "radius": 0.2}))
    assert len(on(d, "top", cut=True)) == 3 and said.count("goes through copper of S") == 2, (d, said)


@test
def boards_of_a_panel():
    other = [dict(board()[0], pcb_board_id="c", center=P(40, 0), thickness=0.8, material="flex")]
    far = [dict(x, **({"x": x["x"] + 40} if "x" in x else {})) for x in part("J3", [("T", -6, 0, RECT)]) + part("J4", [("T", 6, 0, RECT)])] + [trace("T", (34, 0), (46, 0)), pour("G2", "bottom", (30, -5, 50, 5))]
    both = board(NETS, net("T"), net("G2", is_ground=True), ENDS, BOTTOM, other, far)
    d, said = run(both, nets=("T",))
    assert d["stackup"][1] == {"er": 3.4, "tand": 0.005, "h": 0.73} and planes(d) == {"bottom": "G2"}, said
    d, said = run(both)
    assert d["stackup"][1]["h"] == 0.3 and planes(d) == {"bottom": "GND"}, said


@test
def vias_on_top_of_each_other():
    via = lambda a, b: {"type": "pcb_via", "x": 0, "y": 0, "outer_diameter": 0.6, "hole_diameter": 0.3, "layers": [a, b], "source_net_id": "net_S"}
    d, said = run(board(NETS, ENDS[:-1], trace("S", (-6, 0), (0, 0)), via("top", "inner1"), via("inner1", "inner2"), trace("S", (0, 0), (0, 3), layer="inner2"), BOTTOM, layers=4))
    assert [(v["from"], v["to"]) for v in d["vias"]] == [("top", "inner2")], d


@test
def ground_as_one_large_pad():
    """As people draw the ground of an antenna, here a patch with its feed."""
    shape = lambda w, h, layer="top": dict(shape="rect", width=w, height=h, layer=layer)
    patch = part("ANT", [("S", 2, 0, shape(6, 7)), ("S", -3, 0, shape(5, 0.6)), ("GND", 0, 0, shape(18, 9, "bottom"))])
    d, said = run(board(NETS, patch), "--ports", "ANT.2", "--plane", "none", "--margin", "50")
    (port,), (x, y) = d["ports"], d["ports"][0]["at"]
    assert port["ref"] == "bottom" and "no port" not in said, said
    # At the end of the feed, not on its long side.
    assert near((x, y), (4.5, 5)), port
    # Only the feed has a net. What it touches comes along, all of it.
    some = part("ANT", [(None, 2, 0, shape(6, 7)), ("S", -3, 0, shape(5, 0.6)), ("GND", 0, 0, shape(18, 9, "bottom"))])
    d, said = run(board(NETS, some), "--margin", "0.5")
    assert abs(sum(area(s["poly"]) for s in on(d, "top") if not s.get("cut")) - 45) < 0.1, (said, d["copper"])
    # Patch and feed as one pad: no one can tell where the signal comes in.
    one = dict(shape="polygon", points=[P(-6, -0.3), P(-1, -0.3), P(-1, -3.5), P(5, -3.5), P(5, 3.5), P(-1, 3.5), P(-1, 0.3), P(-6, 0.3)], layer="top")
    d, said = run(board(NETS, part("ANT", [("S", 0, 0, one), ("GND", 0, 0, shape(18, 9, "bottom"))])))
    assert "THIS IS A GUESS" in said, said
    # A trace below a pad is still no ground.
    _, said, d = convert(board(NETS, patch[:-4], trace("GND", (-9, 0), (9, 0), width=2, layer="bottom")), "--ports", "ANT.2", "--plane", "none", "--margin", "50")
    assert d["ports"] == [] and "no port" in said, (d["ports"], said)


@test
def board_without_nets():
    with tempfile.TemporaryDirectory() as tmp:
        src = os.path.join(tmp, "b.circuit.json")
        json.dump(board(part("A1", [(None, 0, 0, RECT)])), open(src, "w", encoding="utf-8"))
        said = subprocess.run([sys.executable, str(TOOL), src], capture_output=True, text=True).stdout
    assert "no nets" in said, said


@test
def printed_copper_gets_no_port():
    filter = part("FL1", [("S", x, 0, dict(shape="rect", width=2.4, height=h)) for x, h in ((-2.4, 1), (0, 4), (2.4, 1))])
    d, said = run(board(NETS, ENDS, filter, BOTTOM))
    assert len(d["ports"]) == 2 and "FL1 is taken for printed copper" in said, said
    assert len(run(board(NETS, ENDS, filter, BOTTOM), "--ports", "J1.1,FL1.2")[0]["ports"]) == 2


@test
def trace_onto_copper_without_a_net():
    # An arm of an antenna, close to the ground on the same side: the sharp bend may not reach that.
    arm = part("ANT1", [(None, 6, 0.5, dict(shape="rect", width=1, height=6))])
    ground = pour("GND", "top", (-10, -5, 2.8, -0.72))
    d, said = run(board(NETS, part("J1", [("S", -6, 0, RECT)]), arm, trace("S", (-6, 0), (2, 0), (2.5, 0.8), (6, 0.8), width=1), BOTTOM, ground))
    assert not any(s.get("tie") for s in d["copper"]) and "not connected" not in json.dumps(d), (d, said)


@test
def stackup_of_another_board():
    with tempfile.TemporaryDirectory() as tmp:
        fab = os.path.join(tmp, "fab.json")
        # Names of the fab, or of a KiCad board, are as good; the same ones in another order are not.
        names = lambda *n: json.dump([x for k in n for x in ({"copper": k}, {"er": 4.1, "h": 0.5})][:-1], open(fab, "w"))
        inner = pour("GND", "inner1")
        for n in (("top", "gnd", "pwr", "bot"), ("F.Cu", "In1.Cu", "In2.Cu", "B.Cu")):
            names(*n)
            d = run(board(NETS, ENDS, inner, layers=4), "--stackup", fab)[0]
            assert [l["copper"] for l in d["stackup"] if "copper" in l] == ["top", "inner1", "inner2", "bottom"] and planes(d) == {"inner1": "GND"}, d
        names("top", "inner2", "inner1", "bottom")
        assert convert(board(NETS, ENDS, inner, layers=4), "--stackup", fab)[0] == 1
        for h, odd in ((0.3, False), (1.5, True)):
            json.dump([{"copper": "top"}, {"er": 4.1, "h": h}, {"copper": "bottom"}], open(fab, "w"))
            assert ("THICK" in run(board(NETS, ENDS, BOTTOM), "--stackup", fab)[1]) == odd


@test
def ports_follow_the_nets_and_refuse_parts():
    straight = board(LINE, trace("S", (-6, 0), (-0.95, 0)))
    assert ALONE(run(straight, nets=("T", "S"))[0])[0][0] > 15
    code, said, _ = convert(straight, "--ports", "J1.1,R1.1", nets=("S", "T"))
    assert code == 1 and "R1.1 is an end of R1" in said, said
    d, said = run(straight, "--pads", nets=("S", "T"))
    assert "pad J1.1 on S: at [4.0, " in said, said


@test
def names_as_in_the_code():
    label = [dict(x, name="SIG") if x["type"] == "source_port" else x for x in part("J1", [("S", -6, 0, RECT)])]
    items = board(dict(net("S"), name="RF IN"), net("GND"), label, part("J2", [("S", 6, 0, RECT), (None, 6, 3, RECT)]), trace("S", (-6, 0), (6, 0)), BOTTOM)
    for name in ("RF IN", "net.RF IN", "J1.SIG", "J1.pin1", "J1.1"):
        assert "port 1 is J1 pad SIG on RF IN" in run(items, "--ground", "net.GND", nets=(name,))[1], name
    for name, hint in (("SIG", "J1.SIG"), ("J1.X", "J1.SIG"), ("J2.2", "not connected")):
        code, said, _ = convert(items, nets=(name,))
        assert code == 1 and hint in said, said


@test
def what_is_no_board():
    with tempfile.TemporaryDirectory() as tmp:
        for name, text, want in (("a.tsx", "export default 1", "tsci export a.tsx"), ("b.json", "[]", "no copper"), ("c.json", '{"a": 1}', "not Circuit JSON"), ("d.json", "hello", "Expecting value"), ("e.json", '[{"type": "pcb_trace", "width": NaN}]', "NaN is no number"), ("f.json", '[{"type": "pcb_trace"}, {"type": "pcb_board", "num_layers": 1e9}]', "1000000000 copper layers")):
            f = os.path.join(tmp, name)
            open(f, "w").write(text)
            r = subprocess.run([sys.executable, TOOL, f], capture_output=True, text=True, encoding="utf-8")
            assert r.returncode and want in r.stderr and "Traceback" not in r.stderr and "worth reporting" not in r.stderr, (name, r.stderr)


@test
def stacked_vias_in_any_order():
    import itertools
    steps = [("top", "inner1"), ("inner1", "inner2"), ("inner2", "bottom")]
    via = lambda a, b, n="S": {"type": "pcb_via", "pcb_via_id": a + n, "x": 0, "y": 0, "outer_diameter": 0.5, "hole_diameter": 0.2, "layers": [a, b], "source_net_id": "net_" + n}
    ends = part("J1", [("S", -6, 0, RECT)]) + part("J2", [("S", 6, 0, RECT)]) + [trace("S", (-6, 0), (0, 0)), trace("S", (0, 0), (6, 0), layer="bottom")]
    for order in itertools.permutations(steps):
        d = convert(board(NETS, ends, *(via(*s) for s in order), layers=4))[2]
        assert [(v["net"], v.get("from"), v.get("to")) for v in d["vias"]] == [("S", None, None)], (order, d["vias"])
    # Of two nets one above the other, each keeps its own.
    d = convert(board(NETS, ends, via("top", "inner1"), via("inner2", "bottom", "GND"), layers=4))[2]
    assert sorted((v["net"], v["from"]) for v in d["vias"]) == [("GND", "inner2"), ("S", "top")], d["vias"]


@test
def blocks_of_one_name_in_others():
    """RX.FILT and TX.FILT have the same keys for their nets, which only count within each."""
    group = lambda i, name, up: {"type": "source_group", "source_group_id": i, "subcircuit_id": "s" + i, "is_subcircuit": True, "name": name, "parent_source_group_id": up}
    groups = [group("rx", "RX", "b"), group("tx", "TX", "b"), group("f1", "FILT", "rx"), group("f2", "FILT", "tx"), group("b", None, None)]

    def line(i, name, y, j):
        k = {"subcircuit_id": "s" + i, "subcircuit_connectivity_map_key": "FILT_connectivity_net0"}
        t = dict(trace(name, (-6, y), (6, y)), connection_name=None, **k)
        pads = [dict(x, **k) if x["type"] == "source_port" else x for r, at in ((j, -6), (j + 1, 6)) for x in part(f"J{r}", [(name, at, y, RECT)])]
        return [dict(net(name), **k), t] + [dict(x, subcircuit_id="s" + i) if x["type"] == "source_trace" else x for x in pads]

    d, said = run(board(net("GND"), groups, line("f1", "A", 2, 1), line("f2", "B", -2, 3), BOTTOM), nets=("RX.FILT.A",))
    assert len(d["ports"]) == 2 and {s["net"] for s in on(d, "top") if s.get("net")} == {"A", "B"}, said


@test
def slot_below_a_pad_or_a_wide_trace():
    for copper in ([trace("S", (-6, 0), (-5, 0)), trace("S", (5, 0), (6, 0))] + part("W1", [("S", 0, 0, dict(shape="rect", width=10.2, height=1))]), [trace("S", (-6, 0), (6, 0), width=3)]):
        gap = [P(0.4, -4), P(0.6, -4), P(0.6, -0.9 if len(copper) == 1 else 4), P(0.4, -0.9 if len(copper) == 1 else 4)]
        d, said = run(board(NETS, part("J1", [("S", -6, 0, RECT)]) + part("J2", [("S", 6, 0, RECT)]), copper, pour("GND", "bottom", gaps=[gap])))
        assert not planes(d), said


@test
def box_across_a_part():
    d, said = run(board(LINE, trace("S", (-6, 0), (-0.95, 0)), BOTTOM), "--box=-9,-4,0,4", nets=("S", "T"))
    assert not d.get("parts") and "lies across the edge of --box" in said, said


@test
def stackup_with_a_mistake():
    with tempfile.TemporaryDirectory() as tmp:
        fab = os.path.join(tmp, "fab.json")
        for layer, want in (({"er": 4.1, "h": "0.3mm"}, "layer 2"), ({"er": 4.1, "h": -1}, "layer 2"), ({"er": 0.5, "h": 1}, "layer 2"), (None, "nothing between")):
            json.dump([{"copper": "top"}] + [layer] * bool(layer) + [{"copper": "bottom"}], open(fab, "w"))
            code, said, _ = convert(board(NETS, ENDS, BOTTOM), "--stackup", fab)
            assert code == 1 and want in said, said


for name, f in tests.items():
    f()
    print("ok", name.replace("_", " "))
