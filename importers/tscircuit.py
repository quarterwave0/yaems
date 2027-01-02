#!/usr/bin/env python3
"""Take the part of a tscircuit board around some nets and write it as a YAEMS design.

  tsci export board.tsx -o board.circuit.json
  importers/tscircuit.py board.circuit.json                      list nets and layers
  importers/tscircuit.py board.circuit.json J1.pin1 ANT -o rf.json

Reads the Circuit JSON alone, as `tsci build` leaves it in dist/, too, and never changes it. Needs only
Python 3.8 and kicad.py beside it. A net is named as in the code, ANT or net.ANT, or by any pad on it:
J1.pin1, "J1.1" or ".J1 > .pin1".
Pads of the named nets become ports, except where a resistor, inductor or capacitor joins two of them,
or one to ground: that becomes a part. A layer that ground fills all over the cut-out becomes a solid
plane. Every guess is printed; read them.

  --ports J1.1,U1.RF    put ports on these pads only, in this order
  --margin 4            mm of board to keep around the nets
  --box=x0,y0,x1,y1     keep this instead, in the coordinates of tscircuit (y up)
  --ground GND          name of the ground net, if it is not obvious
  --plane inner1        take this layer for a solid plane; --plane none for no layer
  --band 2,3            GHz, the sweep to put in the design
  --stackup fab.json    take the laminate from here: a list of layers, or any design that has the right one
  --pads                also print where the pads of these nets and of ground are in the design, for `yaems dc`
"""
import difflib, json, math, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # Leave no files beside the scripts.
import kicad
from kicad import UNIT, area, bounds, cut_rect, inside, off, overlap, turn, with_holes

LENGTH = {"": 1, "mm": 1, "cm": 10, "m": 1000, "um": 1e-3, "µm": 1e-3, "in": 25.4, "mil": 0.0254}


def mm(v, default=None):
    """Numbers are mm. Older files keep some lengths as they were typed, such as "0.3mm"."""
    if isinstance(v, str):
        m = re.fullmatch(r"\s*([-+]?[\d.]+(?:e[-+]?\d+)?)\s*([a-zµ]*)\s*", v)
        if not m or m[2] not in LENGTH:
            raise ValueError(f"{v!r} is not a length")
        v = round(float(m[1]) * LENGTH[m[2]], 6)
    if v is None:
        if default is None:
            raise ValueError("a length is missing")
        return default
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        raise ValueError(f"{v!r} is not a length")
    return float(v)


def amount(v):
    """A value in ohm, H or F, or None."""
    if isinstance(v, str):
        m = re.match(r"\s*(\d+(?:\.\d+)?(?:e[-+]?\d+)?)\s*([pnuµμmkKM]?)", v)
        v = float(m[1]) * UNIT[m[2]] if m else None
    return v if isinstance(v, (int, float)) and math.isfinite(v) else None


def short(v, unit):
    """2.7e-9 as 2.7nH."""
    f, p = next(((f, p) for f, p in ((1e6, "M"), (1e3, "k"), (1, ""), (1e-3, "m"), (1e-6, "u"), (1e-9, "n")) if abs(v) >= f * 0.9999), (1e-12, "p"))
    return f"{v / f:.6g}{p if v else ''}{unit}"


# y points up in tscircuit, and down in all of kicad.py.

def at(p):
    return (mm(p["x"]), -mm(p["y"]))


def bow(a, b, bulge, step=20):
    """Points after a along the arc to b. The bulge is the tangent of a quarter of its angle, anticlockwise if positive."""
    if abs(bulge) < 1e-6 or math.dist(a, b) < 1e-9:
        return [b]
    angle, k = -4 * math.atan(bulge), (1 / bulge - bulge) / 4
    c = ((a[0] + b[0]) / 2 + k * (b[1] - a[1]), (a[1] + b[1]) / 2 - k * (b[0] - a[0]))
    n = max(1, math.ceil(abs(math.degrees(angle)) / step))
    cos, sin = (lambda t: math.cos(angle * t / n)), (lambda t: math.sin(angle * t / n))
    x, y = a[0] - c[0], a[1] - c[1]
    return [(c[0] + x * cos(i) - y * sin(i), c[1] + x * sin(i) + y * cos(i)) for i in range(1, n)] + [b]


def thin(pts, by=0.01):
    """Without the points of a closed outline that change it by less than this."""
    if len(pts) < 5:
        return pts
    far = max(range(len(pts)), key=lambda i: math.dist(pts[0], pts[i]))
    keep, todo, ring = {0, far}, [(0, far), (far, len(pts))], pts + pts[:1]
    while todo:
        i, j = todo.pop()
        k = max(range(i + 1, j), key=lambda k: off(ring[k], ring[i], ring[j]), default=i)
        if k > i and off(ring[k], ring[i], ring[j]) > by:
            keep.add(k)
            todo += [(i, k), (k, j)]
    return [pts[i] for i in sorted(keep)] if len(keep) > 2 else pts


def ring(r):
    """An outline of a pour: a circle as such, anything else as its points."""
    v = r["vertices"]
    pts, bulges = [at(p) for p in v], [p.get("bulge") or 0 for p in v]
    if len(v) == 2 and all(abs(abs(b) - 1) < 1e-3 for b in bulges):
        return {"circle": ((pts[0][0] + pts[1][0]) / 2, (pts[0][1] + pts[1][1]) / 2, math.dist(*pts) / 2)}
    out = []
    for i, p in enumerate(pts):
        out += bow(pts[i - 1], p, bulges[i - 1])
    return {"poly": thin(out)}


def points_of(r):
    if "poly" in r:
        return r["poly"]
    x, y, a = r["circle"]
    return [(x + a * math.cos(math.tau * i / 24), y + a * math.sin(math.tau * i / 24)) for i in range(24)]


def rect(x, deg=0):
    c, w, h = at(x["center"]), mm(x["width"]) / 2, mm(x["height"]) / 2
    return [turn(p, deg, c) for p in cut_rect(w, h, 0.655 * mm(x.get("corner_radius"), 0))]


def round_at(c, r):
    return [turn(p, 11.25, c) for p in ((r * math.cos(math.tau * i / 16), r * math.sin(math.tau * i / 16)) for i in range(16))]


class Joined:
    """Names that stand for the same net."""

    def __init__(self):
        self.up = {}

    def root(self, x):
        while self.up.setdefault(x, x) != x:
            self.up[x] = x = self.up[self.up[x]]
        return x

    def join(self, *names):
        names = [n for n in names if n and isinstance(n, str)]
        for n in names[1:]:
            self.up[self.root(n)] = self.root(names[0])


class Board(kicad.Board):
    program, up = "tscircuit", True

    def __init__(self, items):
        self.notes, self.edge_clear = [], 0
        self.tracks, self.vias, self.polys, self.zones, self.keepouts, self.pads, self.fills = [], [], [], [], [], [], []
        self.by = {}
        for x in items:
            self.by.setdefault(x["type"], []).append(x)
        every = lambda *kinds: [x for k in kinds for x in self.by.get(k, [])]
        if not every("pcb_smtpad", "pcb_plated_hole", "pcb_trace"):
            raise SystemExit("there is no copper in this file: export the board with its PCB, `tsci export board.tsx -o board.circuit.json`")
        boards = every("pcb_board")
        if len(boards) > 1:
            self.notes.append(f"{len(boards)} boards in this file, taken together: nets of one name on two of them are kept apart")
        inner = [int(m[1]) for x in every("pcb_trace", "pcb_copper_pour", "pcb_smtpad", "pcb_ground_plane_region") for l in [x.get("layer")] + [p.get("layer") for p in x.get("route", [])] for m in [re.fullmatch(r"inner(\d+)", str(self.name(l)))] if m]
        count = max([int(b.get("num_layers") or 2) for b in boards] + [n + 2 for n in inner], default=2)
        if count == 1 and any(self.name(l) == "bottom" for x in every("pcb_trace", "pcb_smtpad") for l in [x.get("layer")] + [p.get("layer") for p in x.get("route", [])]):
            count = 2
            self.notes.append("a board of one copper layer, but with copper on the bottom, too: taken as two")
        if not 1 <= count <= 32:
            raise ValueError(f"a board of {count} copper layers")
        self.copper = ["top"] + [f"inner{i}" for i in range(1, count - 1)] + ["bottom"] * (count > 1)
        self.clear = 0.2
        self.boards, self.given = boards, every("pcb_stackup")
        self.stack = self.stackup(boards, self.given)
        self.outlines = [[at(p) for p in b["outline"]] if b.get("outline") else rect(b) for b in boards if b.get("outline") or b.get("width") and b.get("height")]
        self.holes = [p for x in every("pcb_cutout") for p in self.cutout(x)]
        self.round_holes = [p for x in every("pcb_hole") for p in self.hole(x)]
        if not self.outlines:
            self.notes.append("the board has no outline, so copper is cut off where it ends")
        self.name_nets(every)
        for x in every("pcb_smtpad", "pcb_plated_hole"):
            self.pad(x)
        for x in every("pcb_via"):
            ends = [self.copper.index(l) for l in map(self.name, x.get("layers") or [x.get("from_layer"), x.get("to_layer")]) if l in self.copper] or [0, count - 1]
            self.via(at(x), mm(x.get("outer_diameter"), 0.6), mm(x.get("hole_diameter"), 0.3), ends, self.net_of(x))
        for x in every("pcb_trace"):
            self.trace(x)
        self.adopt()
        self.pours(every)
        if every("pcb_copper_text"):
            self.notes.append("text in copper is left out")
        self.wrong = [x for x in items if x["type"].endswith("_error")]

    def choose(self, nets):
        """What depends on the nets: which errors matter most, and which board of a panel it is."""
        if self.wrong:
            refs = {p["ref"] for p in self.pads if p["net"] in nets}
            ours = re.compile("|".join(r"(?<![\w.])" + re.escape(w) + r"(?!\w)" for w in sorted(refs | set(nets))) or "$^")
            said = list(dict.fromkeys(str(x.get("message") or x["type"]) for x in self.wrong))
            said.sort(key=lambda m: (not re.search("autorouting", m, re.I), not ours.search(m), not re.search("rout|not connected", m, re.I)))
            self.notes.append(f"tscircuit itself reports {len(self.wrong)} error{'s' if len(self.wrong) > 1 else ''} on this board, which may mean that copper is missing or touches: " + "; ".join(m if len(m) < 200 else m[:200] + "..." for m in said[:3]))
        if len(self.boards) < 2 or len(self.outlines) != len(self.boards):
            return
        spots = [p["at"] for p in self.pads if p["net"] in nets] or [q for t in self.tracks if t["net"] in nets for q in t["pts"]]
        home = {next((i for i, o in enumerate(self.outlines) if inside(o, q)), None) for q in spots} - {None}
        if len(home) != 1:
            if len({(b.get("thickness"), b.get("material"), b.get("num_layers")) for b in self.boards}) > 1:
                self.notes.append("these nets are on several boards that are not built alike: the stackup is that of the first")
            return
        i = home.pop()
        x0, y0, x1, y1 = bounds(self.outlines[i])
        here = lambda q: x0 - 1 < q[0] < x1 + 1 and y0 - 1 < q[1] < y1 + 1
        count = int(self.boards[i].get("num_layers") or 2)
        self.copper = [l for l in self.copper if l in ("top", "bottom") or int(l[5:]) < count - 1] if count > 1 else self.copper
        self.vias = [v for v in self.vias if here(v["at"]) and set(v["ends"]) <= set(self.copper)]
        self.pads = [dict(p, layers=[l for l in p["layers"] if l in self.copper]) for p in self.pads if here(p["at"])]
        self.tracks = [t for t in self.tracks if here(t["pts"][0]) and t["layer"] in self.copper]
        for k in ("polys", "zones", "fills"):
            setattr(self, k, [x for x in getattr(self, k) if here(x["poly"][0]) and x["layer"] in self.copper])
        self.outlines = [self.outlines[i]]
        self.notes[:] = [n for n in self.notes if not n.startswith(("NO STACKUP", f"{len(self.boards)} boards"))] + [f"{len(self.boards)} boards in this file: took only the one that these nets are on"]
        self.stack = self.stackup([self.boards[i]], self.given)

    @staticmethod
    def name(l):
        return l.get("name") if isinstance(l, dict) else l

    # --- The board itself.

    def stackup(self, boards, given):
        for s in given[:1]:
            out = []
            for l in s["layers"]:
                curve = (l.get("dielectric_characteristics") or [{}])[0]
                er, tand = (l.get(k) or curve.get(k) for k in ("relative_permittivity", "loss_tangent"))
                if l["layer_type"] == "copper":
                    out.append({"copper": self.name(l["layer"]), "t": mm(l["thickness"])})
                elif l["layer_type"] == "soldermask":
                    out.append({"er": er or 3.5, "tand": tand or 0.02, "h": mm(l.get("thickness"), 0.02), "mask": True})
                else:
                    if not er:
                        self.notes.append("some laminate has no permittivity in the file: took 4.5 and a loss tangent of 0.02")
                    out.append({"er": er or 4.5, "tand": tand if tand is not None else 0.02, "h": mm(l["thickness"])})
            if [l["copper"] for l in out if "copper" in l] == self.copper:
                return out
            self.notes.append("the stackup in the file does not have the copper layers of the board, so it is not used")
        b = boards[0] if boards else {}
        kind = {"flex": (3.4, 0.005, "polyimide"), "fr1": (4.5, 0.035, "FR-1")}.get(b.get("material"), (4.5, 0.02, "FR-4"))
        return self.guess_stack(mm(b.get("thickness"), 1.6), *kind)

    @staticmethod
    def hole(x):
        """A drilled hole without copper, all shapes of which have a round end or a flat one."""
        w = mm(x.get("hole_diameter") or x.get("hole_width"), 0)
        h = mm(x.get("hole_diameter") or x.get("hole_height"), w)
        if not w or not h:
            return []
        if str(x.get("hole_shape")) in ("rect", "square"):
            return [rect(dict(x, center=x, width=w, height=h), x.get("ccw_rotation") or 0)]
        flat = cut_rect(w / 2, h / 2, 0.293 * min(w, h)) if w != h else round_at((0, 0), w / 2)
        return [[turn(q, x.get("ccw_rotation") or 0, at(x)) for q in flat]]

    def cutout(self, x):
        kind = x["shape"]
        if kind == "rect":
            return [rect(x, x.get("rotation") or 0)]
        if kind == "circle":
            return [round_at(at(x["center"]), mm(x["radius"]))]
        if kind == "polygon":
            return [[at(p) for p in x["points"]]]
        if kind != "path":
            self.notes.append(f"a cutout of shape {kind} is left out")
            return []
        if x.get("slot_length") and x.get("space_between_slots"):
            self.notes.append("a dashed slot is taken as cut all along")
        pts, w = [at(p) for p in x["route"]], mm(x["slot_width"]) / 2
        out = []
        for a, b in zip(pts, pts[1:]):
            r = math.dist(a, b)
            if r > 1e-6:
                u = ((b[0] - a[0]) / r, (b[1] - a[1]) / r)
                out.append([(p[0] + s * w * u[0] - t * w * u[1], p[1] + s * w * u[1] + t * w * u[0]) for p, s, t in ((a, -1, -1), (b, 1, -1), (b, 1, 1), (a, -1, 1))])
        return out

    # --- Names. Copper knows its net by one of many ids, all of which may be missing or empty.

    def name_nets(self, every):
        same = self.same = Joined()
        # Keys start with the name of their block, and two blocks of one name inside others have the same keys.
        blocks = [x.get("name") for x in every("source_group") if x.get("is_subcircuit")]
        self.double = {n for n in blocks if n and blocks.count(n) > 1}
        key = self.key
        sources = {x.get("source_net_id") for x in every("source_net")} | {x.get("source_trace_id") for x in every("source_trace")}
        self.ports = {x["pcb_port_id"]: x["source_port_id"] for x in every("pcb_port")}
        for x in every("source_net"):
            same.join(x["source_net_id"], key(x))
        for x in every("source_trace"):
            same.join(x["source_trace_id"], key(x), *x.get("connected_source_port_ids", []), *x.get("connected_source_net_ids", []))
        for x in every("source_port"):
            same.join(x["source_port_id"], key(x))
        for x in every("pcb_port"):
            same.join(x["source_port_id"], x["pcb_port_id"])
        for x in every("pcb_trace"):
            line = x.get("connection_name")
            ends = [p.get(k) for p in x.get("route", []) for k in ("start_pcb_port_id", "end_pcb_port_id")]
            same.join(x.get("pcb_trace_id"), x.get("source_trace_id"), key(x), line if line in sources else None, *(p for p in ends if p in self.ports))
        # Two blocks may each have an R1: then they are A.R1 and B.R1.
        groups = {x["source_group_id"]: x for x in every("source_group")}
        circuits = {x.get("subcircuit_id"): x for x in every("source_group") if x.get("is_subcircuit")}

        def block(x):
            """The names of the blocks that an element is in."""
            out, g = [], groups.get(x.get("source_group_id")) or circuits.get(x.get("subcircuit_id"))
            while g and len(out) < 20:
                out.append("" if g.get("was_automatically_named") else g.get("name") or "")
                g = groups.get(g.get("parent_source_group_id"))
            return [n for n in reversed(out) if n]

        shared = {}

        def unique(what, x, name, used, twice):
            first = full = ".".join(block(x) + [name]) if twice else name
            n = 1
            while full in used:
                n += 1
                full = f"{first}_{n}"
            used.add(full)
            if twice:
                shared.setdefault((what, name), []).append(full)
            return full

        self.parts, used = {}, set()
        names = [x.get("name") or x["source_component_id"] for x in every("source_component")]
        fitted = {x.get("source_component_id"): not x.get("do_not_place") for x in every("pcb_component")}
        for x in every("source_component"):
            name = x.get("name") or x["source_component_id"]
            name = unique("part", x, name, used, names.count(name) > 1)
            value, part = self.value(x, name)
            self.parts[x["source_component_id"]] = dict(ref=name, value=value, part=part, absent=not fitted.get(x["source_component_id"], True))
        self.placed = {x["pcb_component_id"]: x.get("source_component_id") for x in every("pcb_component")}
        # A net is named after its source_net, or else after its first pad.
        self.title, self.alias, members, taken = {}, {}, {}, set()
        pins, labels = {}, [(self.parts.get(x.get("source_component_id"), {}).get("ref"), str(x.get("name") or "")) for x in every("source_port")]
        for x in every("source_port"):
            ref = self.parts.get(x.get("source_component_id"), {}).get("ref")
            if ref:
                words = [str(w) for w in [x.get("pin_number"), x.get("name"), *(x.get("port_hints") or [])] if w not in (None, "")]
                # As labelled in the code, if it is.
                given = str(x.get("name") or "")
                if given and not re.fullmatch(r"(pin)?\d+|left|right|pos|neg|anode|cathode", given) and labels.count((ref, given)) == 1:
                    words = [given] + [w for w in words if w != given]
                pins[x["source_port_id"]] = (ref, words)
                members.setdefault(same.root(x["source_port_id"]), []).append(x["source_port_id"])
        self.pins = pins
        wired = {same.root(i) for x in every("source_net", "source_trace", "pcb_trace") for i in [x.get("source_net_id") if x["type"] == "source_net" else x.get(x["type"] + "_id")] if i}
        self.grounds, twins = set(), {}
        for x in every("source_net"):
            twins.setdefault(x.get("name"), set()).add(same.root(x["source_net_id"]))
        for x in sorted(every("source_net"), key=lambda x: not x.get("is_ground")):
            root, name = same.root(x["source_net_id"]), x.get("name") or x["source_net_id"]
            if root not in self.title:
                self.title[root] = unique("net", x, name, taken, len(twins.get(name, ())) > 1)
            if x.get("is_ground"):
                self.grounds.add(self.title[root])
            for n in (name, ".".join(block(x) + [name])):
                self.alias.setdefault(n, set()).add(self.title[root])
        for (what, name), full in shared.items():
            self.notes.append(f"more than one {what} is called {name}: here they are {', '.join(full[:6])}{' ...' if len(full) > 6 else ''}" + (", and not joined" if what == "net" else ""))
        for root, ids in members.items():
            if root not in self.title:
                ref, words = pins[ids[0]]
                name = f"{ref}.{words[0] if words else '?'}"
                self.title[root] = name if root in wired else f"{name} (not connected)"
        self.pad_alias = {}
        for i, (ref, words) in pins.items():
            for w in words:
                self.alias.setdefault(f"{ref}.{w}", set()).add(self.title[same.root(i)])
                self.pad_alias.setdefault(f"{ref}.{w}", f"{ref}.{words[0]}")

    @staticmethod
    def plain(name):
        """As written in the code: net.GND, .J1 > .pin1 or .A .J1 > .pin1"""
        return ".".join(w.strip(".") for w in re.split(r"[\s>]+", re.sub(r"^\s*net\.", "", name)) if w.strip("."))

    def net_named(self, name):
        whole = re.sub(r"^\s*net\.", "", name).strip()
        name = whole if whole in self.title.values() else self.plain(name)
        if name in self.title.values():
            if name.endswith("(not connected)"):
                raise SystemExit(f"{name}: give it a net in your code to import it")
            return name
        found = sorted(self.alias.get(name, {name}))
        if name not in self.alias:
            pin = name.split(".")[-1].lower()
            close = difflib.get_close_matches(name, sorted(set(self.alias) | set(self.title.values())), 3, 0.8) or sorted(k for k in set(self.alias) | set(self.title.values()) if k.split(".")[-1].lower() == pin) or sorted({f"{r}.{w[0]}" for r, w in self.pins.values() if w and r == name.split(".")[0]}) or [k for k in sorted(self.title.values()) if name.lower() in k.lower() and "(not" not in k]
            raise SystemExit(f"there is no net or pad {name}" + (f"; did you mean {', '.join(close[:12])}?" if close else "; run without nets to list them"))
        if len(found) == 1 and found[0].endswith("(not connected)"):
            raise SystemExit(f"{name} is not connected to anything: give it a net in your code to import it")
        if len(found) > 1:
            raise SystemExit(f"more than one net is called {name}: say which, {' or '.join(found[:8])}")
        return found[0]

    def pad_named(self, name):
        name = self.plain(name)
        return self.pad_alias.get(name, name)

    def key(self, x):
        k = x.get("subcircuit_connectivity_map_key")
        if not k or k.split("_connectivity_")[0] not in self.double:
            return k
        return f"{k} of {x['subcircuit_id']}" if x.get("subcircuit_id") else None

    def net_of(self, x):
        for i in [self.key(x)] + [x.get(k) for k in ("source_net_id", "source_trace_id", "pcb_trace_id", "pcb_port_id")] + list(x.get("pcb_port_ids") or []):
            if i and (name := self.title.get(self.same.root(i))):
                return name
        return ""

    def value(self, x, ref):
        """What a component is called and what it does, if it is a resistor, inductor or capacitor."""
        for kind, unit, key, scale in (("resistance", "", "r", 1), ("inductance", "H", "l_nh", 1e9), ("capacitance", "F", "c_pf", 1e12)):
            if x.get("ftype") == {"r": "simple_resistor", "l_nh": "simple_inductor", "c_pf": "simple_capacitor"}[key]:
                v = amount(x.get(kind))
                if v is None:
                    return x.get("display_" + kind) or "", None
                text = short(v, unit)
                # tscircuit drops what follows the letter in 4p7.
                meant = re.fullmatch(r"(\d+)([a-zA-Zµ])(\d+)", str(x.get("display_" + kind) or "").strip())
                if meant and not math.isclose(amount(f"{meant[1]}.{meant[3]}{meant[2]}") or v, v):
                    self.notes.append(f"{ref} is {text} in this file, but {meant[0]} in the code: tscircuit drops what follows the letter. Write {meant[1]}.{meant[3]}{meant[2]}{unit}, and export again")
                if key == "l_nh" and v >= 0.1:
                    self.notes.append(f"{ref} is an inductor of {v:g} H in this file. tscircuit of 2025 lost the unit there, so that 2.7nH became 2.7 H: export again with a newer one. {ref} is left out")
                    return text, None
                return text, {key: round(v * scale, 6)} if v > 0 and v < 1 or key == "r" and v >= 0 else None
        return x.get("display_value") or x.get("manufacturer_part_number") or "", None

    # --- Copper.

    def pad(self, x):
        layers = [l for l in map(self.name, [x.get("layer")] if x["type"] == "pcb_smtpad" else x.get("layers") or self.copper) if l in self.copper]
        if not layers:
            return
        shape, turned, drill, hole = x["shape"], x.get("ccw_rotation") or 0, None, None
        g = lambda k, d=None: mm(x.get(k), d)
        poly = None
        if x["type"] == "pcb_plated_hole":
            layers = self.copper[:]
            drill = g("hole_diameter", 0) or min(g("hole_width"), g("hole_height"))
            hole = (g("hole_offset_x", 0), -g("hole_offset_y", 0))
            if shape == "circle":
                size, cut = [g("outer_diameter")] * 2, 0.293
            elif shape in ("oval", "pill"):
                size, cut = [g("outer_width"), g("outer_height")], 0.293
            elif x.get("pad_outline"):
                hole = turn(hole, turned)
                poly = [turn(at(p), turned, at(x)) for p in x["pad_outline"]]
            elif x.get("rect_pad_width") is not None:
                turned = x.get("rect_ccw_rotation") or 0
                size, cut = [g("rect_pad_width"), g("rect_pad_height")], None
            else:
                raise ValueError(f"a plated hole of unknown shape {shape}")
        elif shape == "circle":
            size, cut = [2 * g("radius")] * 2, 0.293
        elif shape in ("pill", "rotated_pill"):
            size, cut = [g("width"), g("height")], 0.293
        elif shape in ("rect", "rotated_rect"):
            size, cut = [g("width"), g("height")], None
        elif shape == "polygon":
            poly = [at(p) for p in x["points"]]
        else:
            raise ValueError(f"a pad of unknown shape {shape}")
        here = self.parts.get(self.placed.get(x.get("pcb_component_id")))
        ref, words = self.pins.get(self.ports.get(x.get("pcb_port_id")), (None, None))
        net = self.net_of(x)
        here = here or dict(ref=x[x["type"] + "_id"], value="", part=None, absent=False)
        number = (words or [str(w) for w in x.get("port_hints") or []] or ["1"])[0]
        p = dict(here, number=number, net=net or f"{here['ref']}.{number} (not connected)", layers=layers, drill=drill)
        if poly:
            centre, turned, size = self.anchor(poly, at(x) if drill else None, hole)
            cut = 0
            if size is None:
                raise ValueError(f"pad {here['ref']}.{number} has no area")
            square = [turn(q, turned, centre) for q in cut_rect(size[0] / 2, size[1] / 2, 0)]
            if abs(abs(area(square)) - abs(area(poly))) > 1e-3 * abs(area(poly)):
                self.polys += [dict(layer=l, net=p["net"], tie=False, poly=thin(poly)) for l in layers]
        else:
            centre = at(x)
            # A straight cut that removes as much as the rounding does.
            cut = cut * min(size) if cut else 0.655 * (g("rect_border_radius", 0) or g("corner_radius", 0))
        spot = (centre[0], centre[1]) if poly or not drill else (centre[0] + hole[0], centre[1] + hole[1])
        p.update(at=spot, size=size, on=lambda q, c=centre, a=turned: turn(q, a, c))
        p["poly"] = [p["on"](q) for q in cut_rect(size[0] / 2, size[1] / 2, min(cut, 0.293 * min(size)))]
        if drill:
            # The hole may be off the middle, and its ring has to stay on the pad.
            around = poly or p["poly"]
            p["ring"] = 2 * min(off(spot, a, b) for a, b in zip(around, around[1:] + around[:1])) if shape != "circle" else size[0]
        if poly:
            p["span"] = max(bounds(poly)[2] - bounds(poly)[0], bounds(poly)[3] - bounds(poly)[1])
        self.pads.append(p)

    @staticmethod
    def anchor(poly, centre, hole):
        """A rectangle inside a pad of any shape, which ports and parts hold on to: all of it, if it is one."""
        sides = [(b[0] - a[0], b[1] - a[1]) for a, b in zip(poly, poly[1:] + poly[:1])]
        if len(poly) == 4 and not centre:
            a, b = (math.hypot(*s) for s in sides[:2])
            if a and b and all(abs(u[0] * v[0] + u[1] * v[1]) < 1e-3 * a * b for u, v in zip(sides, sides[1:] + sides[:1])):
                mid = (sum(p[0] for p in poly) / 4, sum(p[1] for p in poly) / 4)
                return mid, -math.degrees(math.atan2(sides[0][1], sides[0][0])), [a, b]
        room = lambda q: min(off(q, a, b) for a, b in zip(poly, poly[1:] + poly[:1])) if inside(poly, q) else 0
        if centre:
            best = (centre[0] + hole[0], centre[1] + hole[1])
        else:
            x0, y0, x1, y1 = bounds(poly)
            best = max(((x0 + (x1 - x0) * i / 24, y0 + (y1 - y0) * j / 24) for i in range(1, 24) for j in range(1, 24)), key=room)
        a = room(best) * math.sqrt(2)
        return best, 0, [a, a] if a > 1e-3 else None

    def via(self, spot, pad, drill, ends, net):
        i, j, net = min(ends), max(ends), net or "(no net)"
        # The same one again, or one that goes on where another ends, which makes one barrel of both.
        while True:
            for v in self.vias:
                k, l = (self.copper.index(e) for e in v["ends"])
                if math.dist(spot, v["at"]) < 0.01 and i <= l and j >= k and (v["net"] == net or "(no net)" in (v["net"], net)):
                    break
            else:
                break
            self.vias.remove(v)
            pad = v["pad"] if k <= i and j <= l else pad if i <= k and l <= j else max(pad, v["pad"])
            spot, drill, i, j, net = v["at"], v["drill"], min(i, k), max(j, l), net if v["net"] == "(no net)" else v["net"]
        self.vias.append(dict(at=spot, pad=pad, drill=drill, ends=[self.copper[i], self.copper[j]], net=net))

    def trace(self, x):
        net, now = self.net_of(x), None

        def line(layer, a, b, w0, w1):
            """One stretch, as a part of the line before it if it can be."""
            nonlocal now
            # The router leaves steps of a millionth of a mm.
            if layer not in self.copper or math.dist(a, b) < 1e-3:
                return
            if abs(w0 - w1) > 1e-6:
                r = math.dist(a, b)
                n = ((a[1] - b[1]) / r / 2, (b[0] - a[0]) / r / 2)
                self.polys.append(dict(layer=layer, net=net, tie=False, poly=[(p[0] + s * n[0], p[1] + s * n[1]) for p, s in ((a, w0), (b, w1), (b, -w1), (a, -w0))]))
                now = None
            elif now and now["layer"] == layer and now["width"] == w0 and math.dist(now["pts"][-1], a) < 1e-3:
                u, v = now["pts"][-2:]
                if off(v, u, b) < 1e-4:
                    now["pts"].pop()
                now["pts"].append(b)
            else:
                now = dict(layer=layer, net=net, pts=[a, b], width=w0)
                self.tracks.append(now)

        route = x.get("route") or []
        first = lambda p: at(p["start"]) if p["route_type"] == "through_pad" else at(p)
        for i, p in enumerate(route):
            kind, after = p["route_type"], route[i + 1] if i + 1 < len(route) else None
            if kind == "via":
                ends = [self.copper.index(l) for l in (self.name(p.get("from_layer")), self.name(p.get("to_layer"))) if l in self.copper]
                self.via(at(p), mm(p.get("outer_diameter"), 0.6), mm(p.get("hole_diameter"), 0.3), ends if len(ends) == 2 else [0, len(self.copper) - 1], net)
            elif kind == "through_pad" and self.name(p.get("start_layer")) == self.name(p.get("end_layer")):
                line(self.name(p["start_layer"]), at(p["start"]), at(p["end"]), mm(p["width"]), mm(p["width"]))
            if not after:
                break
            a, b = at(p["end"]) if kind == "through_pad" else at(p), first(after)
            by = p if kind == "wire" else after if after["route_type"] == "wire" else None
            if by is None:
                continue
            layer, w = self.name(by["layer"]), mm(by["width"])
            if kind == "wire" and p.get("start_width") is not None and p.get("end_width") is not None:
                w0, w1 = mm(p["start_width"]), mm(p["end_width"])
                # A quadratic one is flat at its start.
                bend = (lambda t: t * t) if p.get("width_interpolation_mode") == "quadratic" else (lambda t: t)
                n = 8 if bend(0.5) < 0.5 else 1
                for k in range(n):
                    s, t = k / n, (k + 1) / n
                    line(layer, *((a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f) for f in (s, t)), w0 + (w1 - w0) * bend(s), w0 + (w1 - w0) * bend(t))
            else:
                line(layer, a, b, w, mm(after["width"]) if x.get("route_thickness_mode") == "interpolated" and kind == after["route_type"] == "wire" else w)
            if kind == after["route_type"] == "wire" and self.name(after["layer"]) != layer and math.dist(a, b) > 1e-6:
                self.notes.append(f"a trace on {net or 'no net'} goes from {layer} to {self.name(after['layer'])} without a via near ({b[0]:.2f}, {-b[1]:.2f}): that is how the file has it")

    def pours(self, every):
        """Most come as tscircuit filled them, with all gaps cut out; those keep exactly that shape."""
        todo = []
        for x in every("pcb_copper_pour"):
            layer = self.name(x["layer"])
            if x["shape"] == "brep":
                b = x["brep_shape"]
                todo.append((layer, self.net_of(x), points_of(ring(b["outer_ring"])), [ring(r) for r in b.get("inner_rings") or []]))
            elif x["shape"] == "rect":
                todo.append((layer, self.net_of(x), rect(x, x.get("rotation") or 0), None))
            elif x["shape"] == "polygon":
                todo.append((layer, self.net_of(x), [at(p) for p in x["points"]], None))
            else:
                self.notes.append(f"a pour of shape {x['shape']} is left out")
        planes = {x["pcb_ground_plane_id"]: x for x in every("pcb_ground_plane")}
        for x in every("pcb_ground_plane_region"):
            todo.append((self.name(x["layer"]), self.net_of(planes.get(x["pcb_ground_plane_id"], {})), [at(p) for p in x["points"]], None))
        todo = [t for t in todo if t[0] in self.copper and abs(area(t[2])) > 1e-4]
        self.lone_vias(todo)
        # What the gaps are for: a gap around nothing was meant as such, and a plane has none.
        whole = lambda p: (p["at"], p["net"], p["poly"] + p["poly"][:1], 0)
        drilled = [whole(p) for p in self.pads if p["drill"]] + [(v["at"], v["net"], [v["at"]] * 2, v["pad"] / 2) for v in self.vias]
        drilled += [(at(x), "", None, 0) for x in every("pcb_hole")] + [((sum(p[0] for p in h) / len(h), sum(p[1] for p in h) / len(h)), "", None, 0) for h in self.holes]
        # Larger ones first, as a smaller one may lie in a gap of theirs.
        for layer, net, outer, gaps in sorted(todo, key=lambda t: -abs(area(t[2]))):
            net = net or "(no net)"
            if gaps is None:
                self.zones.append(dict(layer=layer, net=net, poly=outer, clear=self.clear, priority=0, holes=[]))
                self.fills.append(dict(layer=layer, net=net, poly=outer))
                continue
            things = drilled + [whole(p) for p in self.pads if layer in p["layers"] and not p["drill"]] + [(q, t["net"], [q] * 2, t["width"] / 2) for t in self.tracks if t["layer"] == layer for q in t["pts"]]
            things.sort(key=lambda t: t[0][0])
            kept, empty, apart = [], [], self.clear
            for g in gaps:
                pts = points_of(g)
                x0, y0, x1, y1 = bounds(pts)
                held = [t for t in things if x0 <= t[0][0] <= x1 and y0 <= t[0][1] <= y1 and inside(pts, t[0])]
                if not held:
                    empty.append(g)
                # In 2025 a via on the net of the pour got a gap of no width.
                elif not ("circle" in g and all(n == net and half and abs(half - g["circle"][2]) < 0.02 for _, n, _, half in held)):
                    kept.append(g)
                    apart = min([apart] + [self.gap(pts, line, half) for _, n, line, half in held if line and n and n != net])
            hatch = [points_of(g) for g in empty] if len(empty) > 24 else []
            kept += [] if hatch else empty
            # In 2025 there were no gaps around some pads, which would short them.
            fill = with_holes(outer, [points_of(g) for g in kept])
            along = [(q, t["net"]) for t in self.tracks if t["layer"] == layer and t["net"] and t["net"] != net for u, v in zip(t["pts"], t["pts"][1:]) for k in range(1, 8) for q in [(u[0] + (v[0] - u[0]) * k / 8, u[1] + (v[1] - u[1]) * k / 8)]]
            short = [n for q, n, *_ in things + along if n and n != net and inside(fill, q)]
            if short:
                self.notes.append(f"the pour on {net} on {layer} covers {', '.join(sorted(set(short))[:4])} in the file, a short circuit as it stands: kept {self.clear} mm off here. Fix that before you order the board")
            self.zones.append(dict(layer=layer, net=net, poly=outer, clear=self.clear if short or apart >= self.clear else round(max(0.05, apart - 0.01), 3), priority=0, holes=[] if hatch else [points_of(g) for g in empty], gaps=kept, hatch=hatch))
            self.fills.append(dict(layer=layer, net=net, poly=fill))

    @staticmethod
    def gap(edge, line, half):
        edges, lines = list(zip(edge, edge[1:] + edge[:1])), list(zip(line, line[1:]))
        return min([off(p, a, b) for p in edge for a, b in lines] + [off(p, a, b) for p in line for a, b in edges]) - half

    def lone_vias(self, pours):
        """Before 2026 a via placed by hand did not say on which net it is: it is on that of the copper it meets."""
        for v in self.vias:
            if v["net"] != "(no net)":
                continue
            i, j = (self.copper.index(l) for l in v["ends"])
            on, r = self.copper[i:j + 1], v["pad"] / 2 + 0.01
            box = (v["at"][0] - r, v["at"][1] - r, v["at"][0] + r, v["at"][1] + r)
            near = lambda pts: any(off(v["at"], a, b) < r for a, b in zip(pts, pts[1:] + pts[:1]))
            nets = {t["net"] for t in self.tracks if t["layer"] in on and any(off(v["at"], a, b) < r + t["width"] / 2 - 0.01 for a, b in zip(t["pts"], t["pts"][1:]))}
            nets |= {p["net"] for p in self.pads if set(p["layers"]) & set(on) and overlap(bounds(p["poly"]), box) and (inside(p["poly"], v["at"]) or near(p["poly"]))}
            if not nets - {""}:
                for layer, net, outer, gaps in pours:
                    if layer in on and overlap(bounds(outer), box) and inside(outer, v["at"]):
                        rings = [points_of(g) for g in gaps or []]
                        if gaps is not None and (any(near(g) for g in rings) or not any(inside(g, v["at"]) for g in rings)):
                            nets.add(net)
            nets -= {""}
            if len(nets) == 1:
                v["net"] = nets.pop()
                self.notes.append(f"the via at ({v['at'][0]:.2f}, {-v['at'][1]:.2f}) has no net in the file: took {v['net']}, which it touches")
            else:
                self.notes.append(f"the via at ({v['at'][0]:.2f}, {-v['at'][1]:.2f}) has no net in the file, and touches " + (" and ".join(sorted(nets)) or "nothing"))


def never(word):
    raise ValueError(f"{word} is no number")


def read(path):
    if re.search(r"\.[jt]sx?$", path):
        raise SystemExit(f"{path} is code. Export the board first: tsci export {os.path.basename(path)} -o board.circuit.json")
    if path.endswith(".kicad_pcb"):
        raise SystemExit(f"{path} is a board of KiCad: use kicad.py")
    with open(path, encoding="utf-8-sig") as f:
        d = json.load(f, parse_constant=never)
    if isinstance(d, dict):
        d = d.get("circuit_json") or d.get("circuitJson")
    if not isinstance(d, list) or not all(isinstance(x, dict) and isinstance(x.get("type"), str) for x in d):
        raise ValueError("this is not Circuit JSON, a list of elements with a type each")
    return Board(d)


if __name__ == "__main__":
    kicad.run(__doc__, read, "tscircuit")
