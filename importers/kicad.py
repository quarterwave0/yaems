#!/usr/bin/env python3
"""Take the part of a KiCad board around some nets and write it as a YAEMS design.

  importers/kicad.py board.kicad_pcb                      list nets and layers
  importers/kicad.py board.kicad_pcb RF_IN ANT -o rf.json

Reads the board file alone: KiCad is not needed, and the board is never changed. Needs only Python 3.8.
Pads of the named nets become ports, except where a resistor, inductor or capacitor joins two of them,
or one to ground: that becomes a part. A layer that ground fills all over the cut-out becomes a solid
plane. Nets that touch on the board, as at a sense resistor or a closed jumper, are joined in the design.
Every guess is printed; read them.

  --ports J1.2,U1.29    put ports on these pads only, in this order
  --margin 4            mm of board to keep around the nets
  --box=x0,y0,x1,y1     keep this instead, in the coordinates KiCad shows (y down)
  --ground GND          name of the ground net, if it is not obvious
  --plane In1.Cu        take this layer for a solid plane; --plane none for no layer
  --band 2,3            GHz, the sweep to put in the design
  --stackup fab.json    take the laminate from here: a list of layers, or any design that has the right one
  --pads                also print where the pads of these nets and of ground are in the design, for `yaems dc`
"""
import argparse, json, math, os, re, sys

ROUND = 4


# --- The file: nested lists of words.

def parse(text):
    stack, now = [], []
    for m in re.finditer(r'"((?:[^"\\]|\\.)*)"|([()])|([^\s()"]+)', text):
        quoted, paren, word = m.groups()
        if paren == "(":
            stack.append(now)
            now = []
        elif paren == ")":
            if not stack:
                raise ValueError("unbalanced brackets")
            stack[-1].append(now)
            now = stack.pop()
        else:
            now.append(re.sub(r"\\(.)", r"\1", quoted) if quoted is not None else word)
    if stack or not now or not isinstance(now[0], list) or now[0][:1] != ["kicad_pcb"]:
        raise ValueError("this is not a KiCad board file")
    return now[0]


def all_of(e, *names):
    return [x for x in e if isinstance(x, list) and x and x[0] in names]


def one(e, name):
    return next(iter(all_of(e, name)), None)


def nums(e, name, default=None):
    x = one(e, name)
    if x is None:
        return default
    out = [float(v) for v in x[1:] if isinstance(v, str) and re.fullmatch(r"[-+]?[\d.]+(e[-+]?\d+)?", v)]
    if not all(map(math.isfinite, out)):
        raise ValueError(f"a number in ({name} ...) is too large")
    return out


def num(e, name, default=None):
    v = nums(e, name)
    return v[0] if v else default


# --- Geometry, still with y down.

def turn(p, deg, at=(0, 0)):
    """KiCad turns anticlockwise on screen, where y points down."""
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return (at[0] + p[0] * c + p[1] * s, at[1] - p[0] * s + p[1] * c)


def arc(x, step=20):
    """Points along an arc: through start, mid and end, or as before version 6: centre, start and angle."""
    a, m, b = (tuple(nums(x, k) or ()) for k in ("start", "mid", "end"))
    if not m:
        r, t, span = math.dist(a, b), math.atan2(b[1] - a[1], b[0] - a[0]), math.radians(num(x, "angle", 0))
        b, m = ((a[0] + r * math.cos(t + f * span), a[1] + r * math.sin(t + f * span)) for f in (1, 0.5))
        a = tuple(nums(x, "end"))
    d = 2 * (a[0] * (m[1] - b[1]) + m[0] * (b[1] - a[1]) + b[0] * (a[1] - m[1]))
    if abs(d) < 1e-9:
        return [a, b]
    q = [p[0] ** 2 + p[1] ** 2 for p in (a, m, b)]
    c = ((q[0] * (m[1] - b[1]) + q[1] * (b[1] - a[1]) + q[2] * (a[1] - m[1])) / d, (q[0] * (b[0] - m[0]) + q[1] * (a[0] - b[0]) + q[2] * (m[0] - a[0])) / d)
    r = math.dist(a, c)
    t = [math.atan2(p[1] - c[1], p[0] - c[0]) for p in (a, m, b)]
    span, mid = (t[2] - t[0]) % math.tau, (t[1] - t[0]) % math.tau
    if mid > span:
        span -= math.tau
    n = max(1, math.ceil(abs(math.degrees(span)) / step))
    return [a] + [(c[0] + r * math.cos(t[0] + span * i / n), c[1] + r * math.sin(t[0] + span * i / n)) for i in range(1, n)] + [b]


def inside(poly, p):
    odd = False
    for a, b in zip(poly, poly[1:] + poly[:1]):
        if (a[1] > p[1]) != (b[1] > p[1]) and p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]):
            odd = not odd
    return odd


def bounds(poly):
    return min(p[0] for p in poly), min(p[1] for p in poly), max(p[0] for p in poly), max(p[1] for p in poly)


def overlap(a, b):
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


def clip_poly(poly, box):
    for axis, limit, keep in ((0, box[0], 1), (0, box[2], -1), (1, box[1], 1), (1, box[3], -1)):
        out = []
        for a, b in zip(poly, poly[1:] + poly[:1]):
            da, db = keep * (a[axis] - limit), keep * (b[axis] - limit)
            if da >= 0:
                out.append(a)
            if (da > 0 > db) or (da < 0 < db):
                t = da / (da - db)
                out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
        poly = out
        if not poly:
            return []
    return poly if abs(area(poly)) > 1e-4 else []


def area(poly):
    return sum(u[0] * v[1] - v[0] * u[1] for u, v in zip(poly, poly[1:] + poly[:1])) / 2


def rings_in(poly):
    """The holes of a filled shape, which KiCad joins to the outside by seams of no width."""
    path, seen, out = [], {}, []
    for p in poly:
        key = (round(p[0], 6), round(p[1], 6))
        if key in seen:
            loop = path[seen[key]:]
            del path[seen[key]:]
            for q in loop:
                seen.pop((round(q[0], 6), round(q[1], 6)), None)
            if len(loop) > 2 and abs(area(loop)) > 1e-4:
                out.append(loop)
        seen[key] = len(path)
        path.append(p)
    return [r for r in out if area(r) * area(poly) < 0]


def with_holes(poly, holes):
    """One outline that runs to each hole and back, around it the other way."""
    for h in holes:
        i, j = min(((i, j) for i in range(len(poly)) for j in range(len(h))), key=lambda k: math.dist(poly[k[0]], h[k[1]]))
        h = h[j:] + h[: j + 1]
        poly = poly[: i + 1] + (h[::-1] if area(h) * area(poly) > 0 else h) + poly[i:]
    return poly


def loops(runs):
    """Closed outlines from lines and arcs in any order."""
    out, runs = [], [list(r) for r in runs if len(r) > 1]
    while runs:
        now = runs.pop()
        while math.dist(now[0], now[-1]) > 0.01 or len(now) < 3:
            d, i, back = min(((math.dist(now[-1], r[-s]), i, s) for i, r in enumerate(runs) for s in (0, 1)), default=(9, 0, 0))
            if d > 0.1:
                break
            r = runs.pop(i)
            now += r[::-1][1:] if back else r[1:]
        else:
            out.append(now[:-1])
    return out


def off(p, a, b):
    """Distance of a point from a line."""
    d = (b[0] - a[0], b[1] - a[1])
    t = ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / (d[0] ** 2 + d[1] ** 2 or 1)
    t = min(1, max(0, t))
    return math.hypot(p[0] - a[0] - t * d[0], p[1] - a[1] - t * d[1])


def clip_line(a, b, box):
    t0, t1 = 0.0, 1.0
    for axis in (0, 1):
        d = b[axis] - a[axis]
        for limit, sign in ((box[axis], -1), (box[axis + 2], 1)):
            room = sign * (limit - a[axis])
            if abs(d) < 1e-12:
                if room < 0:
                    return None
            elif sign * d > 0:
                t1 = min(t1, room / (sign * d))
            else:
                t0 = max(t0, room / (sign * d))
    if t1 - t0 < 1e-9:
        return None
    return tuple((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])) for t in (t0, t1))


def cut_line(pts, box):
    """The stretches of a line of many points that lie in the box."""
    out = [[]]
    for p, q in zip(pts, pts[1:]):
        c = clip_line(p, q, box)
        if c and math.dist(*c) > 1e-3:
            if out[-1] and math.dist(out[-1][-1], c[0]) < 1e-6:
                out[-1].append(c[1])
            else:
                out.append(list(c))
    return out[1:]


# --- Shapes of a finished design.

def line_of(s):
    """Points of a shape, half its width, and whether it is filled."""
    if "circle" in s:
        return [s["circle"][:2]] * 2, s["circle"][2], False
    return (s["path"], s["width"] / 2, False) if "path" in s else (s["poly"] + s["poly"][:1], 0, True)


def covers(s, p):
    pts, half, full = line_of(s)
    return full and inside(pts[:-1], p) or half > 0 and any(off(p, u, v) < half for u, v in zip(pts, pts[1:]))


def spread(s, d=0.0):
    x0, y0, x1, y1 = bounds(line_of(s)[0])
    d += line_of(s)[1]
    return x0 - d, y0 - d, x1 + d, y1 + d


def gap(s, q):
    """From a shape to a point."""
    pts, half, full = line_of(s)
    return 0 if covers(s, q) else min(off(q, u, v) for u, v in zip(pts, pts[1:])) - half


def touch(s, t, gap=0.01):
    """Do two shapes meet? Less than 0.01 mm between them can not be made, and corners may stick out by that."""
    if not overlap(spread(s, gap), spread(t)):
        return False
    (p, a, _), (q, b, _) = line_of(s), line_of(t)
    if covers(s, q[0]) or covers(t, p[0]):
        return True
    side = lambda u, v, w: (v[0] - u[0]) * (w[1] - u[1]) - (v[1] - u[1]) * (w[0] - u[0])
    near = lambda pts, box: [(u, v) for u, v in zip(pts, pts[1:]) if overlap(bounds([u, v]), box)]
    ends = near(q, spread(s, b + gap))
    for u, v in near(p, spread(t, a + gap)):
        for w, x in ends:
            if side(u, v, w) * side(u, v, x) < 0 and side(w, x, u) * side(w, x, v) < 0 or min(off(u, w, x), off(v, w, x), off(w, u, v), off(x, u, v)) < a + b + gap:
                return True
    return False


def joined(b, mine):
    """Pads and shapes without a net that touch copper of these nets, or each other: `join` makes them one with it,
    such as an antenna of several pads of which only the feed has a net."""
    flat = lambda x: [(l, {"poly": x["poly"]}) for l in x.get("layers") or [x["layer"]]]
    left = [(x, flat(x)) for x in b.pads + b.polys if x["net"].endswith("(not connected)")]
    todo = left and [s for x in filter(mine, b.pads + b.polys) for s in flat(x)] + [(t["layer"], {"path": t["pts"], "width": t["width"]}) for t in filter(mine, b.tracks)]
    found = []
    while todo and left:
        l, s = todo.pop()
        hit = [w for w in left if any(k == l and overlap(spread(t, 0.02), spread(s, 0.02)) and touch(s, t) for k, t in w[1])]
        left = [w for w in left if not any(w is h for h in hit)]
        found += [x for x, _ in hit]
        todo += [t for _, f in hit for t in f]
    return found


def broad(s):
    """Whether a shape could be the ground of a port, as when it is drawn as one large pad."""
    x0, y0, x1, y1 = spread(s)
    return "poly" in s and min(x1 - x0, y1 - y0) >= 5 and abs(area(s["poly"])) > 12


def copper_at(copper, vias, planes, order, area, ground=False):
    """Function of a layer and a point near an area: the net of the finished design there, and whether it is a pour
    or plane, or with `ground` a shape that is large enough to serve as one. Not what KiCad filled last, as that keeps other distances and leaves out loose pieces."""
    found = {}

    def shapes(l):
        on = [s for s in copper if l in (s["layer"] if isinstance(s["layer"], list) else [s["layer"]])]
        i = order.index(l)
        through = [v for v in vias if order.index(v.get("from", order[0])) <= i <= order.index(v.get("to", order[-1]))]
        on += [dict(net=v.get("net"), circle=v["at"] + [v["pad"] / 2]) for v in through]
        return [(spread(s, 1), s) for s in on if s.get("pour") or overlap(spread(s, 1), area)]

    def at(l, q):
        if l in planes:
            return planes[l], True
        if l not in found:
            found[l] = shapes(l)
        now, close = None, [s for r, s in found[l] if r[0] < q[0] < r[2] and r[1] < q[1] < r[3]]
        for s in close:
            if s.get("pour") and covers(s, q):
                # A little more than its clearance, as round holes become corners.
                now = None if any(not t.get("cut") and not t.get("pour") and not t.get("tie") and t.get("net") != s["net"] and gap(t, q) < s["clear"] + 0.05 for t in close) else (s["net"], True)
            elif not s.get("pour") and covers(s, q):
                now = None if s.get("cut") else (s.get("net"), ground and broad(s))
        return now

    return at


def join(copper, vias, pads, notes):
    """Nets that touch on the board are joined there on purpose, as at a sense resistor or a closed jumper.
    One of the two shapes becomes a tie. Pours of other nets keep no distance from ties, so there they are cut."""
    pours = [s for s in copper if s.get("pour")]
    solid = [s for s in copper if s.get("net") and not s.get("cut") and not s.get("pour")]
    # Only what a hole can hit on the layers where it has a pad for sure.
    holes = [dict(layer=l, net=v["net"], circle=v["at"] + [v["pad"] / 2]) for v in vias if v.get("net") for l in {v.get("from"), v.get("to")} - {None} or {s["layer"] for s in solid}]
    cuts, seen = [], set()
    rows = sorted(((spread(s, 0.01), s, k < len(solid)) for k, s in enumerate(solid + holes)), key=lambda r: r[0][0])
    # A pad that belongs to no net is simply more of the copper it touches.
    loose = lambda x: x["net"].endswith("(not connected)")
    pairs = []
    for i, (r, s, _) in enumerate(rows):
        for q, t, _ in rows[i + 1:]:
            if q[0] > r[2]:
                break
            if r[1] < q[3] and q[1] < r[3] and (loose(s) or loose(t)) and s["layer"] == t["layer"] and s["net"] != t["net"] and touch(s, t):
                pairs += [(s, t), (t, s)]
    while found := next(((s["net"], t["net"]) for s, t in pairs if loose(s) and not loose(t)), None):
        for x in copper + vias + holes + pads:
            if x.get("net") == found[0]:
                x.update(net=found[1], **({"loose": True} if "ref" in x else {}))
    for i, (r, s, own) in enumerate(rows):
        for q, t, other in rows[i + 1:]:
            if q[0] > r[2]:
                break
            if s["layer"] != t["layer"] or s["net"] == t["net"] or s.get("tie") or t.get("tie") or not (own or other) or not overlap(r, q) or not touch(s, t):
                continue
            # The smaller one, unless it lies in a pour of its own net, too: the cut would take it off that.
            ways = []
            for x in sorted((x for x, ok in ((s, own), (t, other)) if ok), key=lambda x: math.dist(spread(x)[:2], spread(x)[2:])):
                by = [p for p in pours if p["layer"] == x["layer"] and touch(p, x, p["clear"])]
                # Corners of a wide trace reach further than its edges do.
                more = [p for p in pours if p["layer"] == x["layer"] and p["net"] != x["net"] and not any(p is q for q in by) and touch(p, x, p["clear"] + line_of(x)[1] + 0.1)]
                foreign = [p["clear"] for p in by + more if p["net"] != x["net"]]
                by += more
                ways.append((0 < len(foreign) < len(by), len(ways), x, foreign))
            mixed, _, x, foreign = min(ways)
            x["tie"] = True
            if foreign and not mixed:
                pts, half, full = line_of(x)
                far = half + max(foreign)
                cuts.append({"layer": x["layer"], "cut": True, **({"circle": pts[0] + [round(far, ROUND)]} if "circle" in x else {"path": pts, "width": round(2 * far, ROUND)})})
                cuts += [{"layer": x["layer"], "cut": True, "poly": x["poly"]}] if full else []
            if (pair := tuple(sorted((s["net"], t["net"])))) not in seen:
                seen.add(pair)
                at = line_of(x)[0][0]
                notes.append(f"{pair[0]} and {pair[1]} touch on the board, near ({at[0]:.2f}, {at[1]:.2f}) of the design, so they are joined there")
    # Before all copper but the pours.
    k = next((i for i, s in enumerate(copper) if not s.get("cut") and not s.get("pour")), len(copper))
    copper[k:k] = cuts


# --- What a board holds.

class Board:
    program, up = "KiCad", False  # Whose coordinates the user gives and sees, and whether y points up in them.
    grounds = ()  # Nets known to be ground, whatever their name.

    # Drilled holes without copper, where the board file gives them apart from pads.
    round_holes = []

    def choose(self, nets):
        """Called with the nets that are wanted, before anything is taken from the board."""

    def net_named(self, name):
        return name

    def pad_named(self, name):
        return name

    def __init__(self, e, rules):
        self.notes = []
        # Up to version 4 copper layers could have any name. The bottom one is number 31, or 2 since version 9.
        self.copper = [x[1] for x in sorted(one(e, "layers")[1:], key=lambda x: 99 if x[1] == "B.Cu" else int(x[0])) if x[1].endswith(".Cu") or int(x[0]) < 32 and x[2] in ("signal", "power", "mixed", "jumper")]
        self.names = {x[1]: x[2] if len(x) > 2 else "" for x in all_of(e, "net")}
        self.stack = self.stackup(e)
        # Net classes are in the board file up to version 5, and in the project file since.
        classes = all_of(e, "net_class")
        drills = {n[1]: num(c, "via_drill") for c in classes for n in all_of(c, "add_net")}
        self.clear = next((num(c, "clearance") for c in classes if c[1] == "Default"), rules["clearance"])
        self.tracks, self.vias, self.polys, self.zones, self.keepouts, self.pads, self.fills, edges = [], [], [], [], [], [], [], []
        self.round_holes, self.lone = [], {}
        self.edges, self.filled = edges, any(one(z, "filled_polygon") for z in all_of(e, "zone"))
        for x in all_of(e, "segment", "arc"):
            pts = arc(x) if x[0] == "arc" else [tuple(nums(x, "start")), tuple(nums(x, "end"))]
            self.tracks.append(dict(layer=one(x, "layer")[1], net=self.net(x), pts=pts, width=num(x, "width")))
        for x in all_of(e, "via"):
            ends = one(x, "layers")[1:3]
            net = self.net(x)
            self.vias.append(dict(at=tuple(nums(x, "at")[:2]), pad=num(x, "size"), drill=num(x, "drill") or drills.get(net) or num(x, "size") / 2, ends=ends, net=net or "(no net)"))
        for x in all_of(e, "zone"):
            self.zone(x)
        for x in all_of(e, "gr_poly", "gr_rect", "gr_circle", "gr_line", "gr_arc", "gr_curve"):
            self.graphic(x, self.net(x), lambda p: p)
        for f in all_of(e, "footprint", "module"):
            self.footprint(f)
        if any((one(x, "layer") or ["", ""])[1] in self.copper for x in all_of(e, "gr_text")):
            self.notes.append("text in copper is left out")
        # The edge of the board, and the holes milled in it.
        rings = loops(edges)
        # One that is drawn twice would be a hole as large as the board.
        like = lambda r: [round(v, 1) for v in (*bounds(r), abs(area(r)))]
        rings = [r for i, r in enumerate(rings) if all(max(abs(u - v) for u, v in zip(like(r), like(o))) > 0.15 for o in rings[:i])]
        around = lambda r: sum(inside(o, r[0]) for o in rings if o is not r)
        self.outlines, self.holes = [r for r in rings if around(r) % 2 == 0], [r for r in rings if around(r) % 2]
        self.edge_clear = rules["min_copper_edge_clearance"]
        if not self.outlines:
            self.notes.append("found no closed board outline on Edge.Cuts, so copper is cut off where zones and tracks end")
        self.adopt()

    def adopt(self):
        """Drawn copper has no net of its own before version 8: it is on that of the pads it covers."""
        for x in self.polys + self.tracks:
            if not x["net"]:
                x["net"] = next((p["net"] for p in self.pads if x["layer"] in p["layers"] and any(inside(p["poly"], q) for q in x.get("pts", x.get("poly"))) or "poly" in x and x["layer"] in p["layers"] and inside(x["poly"], p["at"])), "")

    def net(self, x):
        n = one(x, "net")
        if n is None:
            return ""
        # A number and maybe a name, or since version 10 the name alone.
        return n[2] if len(n) > 2 else self.names.get(n[1], n[1] if not n[1].isdigit() else "")

    def layers(self, x):
        out = []
        for l in (one(x, "layers") or one(x, "layer") or [""])[1:]:
            out += self.copper if l == "*.Cu" else [self.copper[0], self.copper[-1]] if l == "F&B.Cu" else [l] if l in self.copper else []
        return out

    def stackup(self, e):
        s = one(one(e, "setup") or [], "stackup")
        out = []
        for l in all_of(s or [], "layer"):
            kind = (one(l, "type") or ["", ""])[1].lower()
            if l[1] in self.copper:
                out.append({"copper": l[1], "t": num(l, "thickness", 0.035)})
            elif "solder mask" in kind:
                out.append({"er": num(l, "epsilon_r", 3.5), "tand": num(l, "loss_tangent", 0.02), "h": num(l, "thickness", 0.02), "mask": True})
            elif num(l, "thickness") and "paste" not in kind and "silk" not in kind:
                # Sheets pressed together follow each other after the word addsublayer.
                parts, now = [], []
                for x in l[1:]:
                    if x == "addsublayer":
                        parts.append(now)
                        now = []
                    else:
                        now.append(x)
                for p in parts + [now]:
                    if num(p, "thickness"):
                        if num(p, "epsilon_r") is None:
                            self.notes.append("some laminate has no permittivity in the board file: took 4.5 and a loss tangent of 0.02")
                        out.append({"er": num(p, "epsilon_r", 4.5), "tand": num(p, "loss_tangent", 0.02), "h": num(p, "thickness")})
        if [l["copper"] for l in out if "copper" in l] == self.copper and sum("er" in l and "mask" not in l for l in out) >= len(self.copper) - 1:
            return out
        return self.guess_stack(num(one(e, "general") or [], "thickness", 1.6))

    def guess_stack(self, t, er=4.5, tand=0.02, what="FR-4"):
        """As most makers build it: thin sheets outside, and every other one a core that fills up the rest."""
        n = max(1, len(self.copper) - 1)
        thin = 0 if n < 2 else min(0.2, t / 2 / (n - n // 2))
        core = (t - 0.035 * (n + 1) - thin * (n - n // 2)) / max(1, n // 2) if n > 1 else t - 0.07
        h = [round(core if n < 2 or i % 2 else thin, 4) for i in range(n)]
        self.notes.append(f"NO STACKUP in the board file: guessed {what} (er {er}) of {', '.join(map(str, h))} mm between the copper layers, {t} mm in all. Impedances depend on it: give the real one with --stackup")
        out = []
        for i, l in enumerate(self.copper):
            out += [{"copper": l, "t": 0.035}] + ([{"er": er, "tand": tand, "h": h[i]}] if i < n else [])
        return out

    def zone(self, x):
        rings = [self.points(one(p, "pts")) for p in all_of(x, "polygon")]
        if not rings:
            return
        poly = with_holes(rings[0], rings[1:])
        keep = one(x, "keepout")
        if keep is not None:
            if (one(keep, "copperpour") or ["", ""])[1] == "not_allowed":
                self.keepouts += [dict(layer=l, poly=poly) for l in self.layers(x)]
            return
        name = one(x, "net_name")
        net = self.net(x) or (name[1] if name and len(name) > 1 else "") or "(no net)"
        clear = max(num(one(x, "connect_pads") or [], "clearance", 0), self.clear)
        # What KiCad last filled, holes and all: only used to see where copper really is.
        fills = {}
        for f in all_of(x, "filled_polygon"):
            for l in self.layers(f) or self.layers(x):
                fills.setdefault(l, []).append(self.points(one(f, "pts")))
        for l in self.layers(x):
            if self.filled and l not in fills:
                continue
            # Before version 8 a plug-in made these, with a priority of its own.
            if one(one(x, "attr") or [], "teardrop") or num(x, "priority") == 16962:
                self.polys += [dict(layer=l, net=net, tie=False, poly=f) for f in fills.get(l, [poly])]
                continue
            self.fills += [dict(layer=l, net=net, poly=f) for f in fills.get(l, [poly])]
            hatched = (one(one(x, "fill") or [], "mode") or ["", ""])[1] == "hatch"
            self.zones.append(dict(layer=l, net=net, poly=poly, clear=clear, priority=int(num(x, "priority", 0)), holes=rings[1:], hatch=[r for f in fills.get(l, []) for r in rings_in(f)] if hatched else []))
            if hatched and l not in fills:
                self.notes.append(f"the hatched zone on {net} on {l} is not filled in this file, so it is taken as solid copper. Close above hatched copper a trace has a higher impedance, by 20% and more: fill the zones in KiCad and save")

    def points(self, pts):
        out = []
        for p in pts[1:]:
            if p[0] == "xy":
                out.append((float(p[1]), float(p[2])))
            elif p[0] == "arc":
                out += arc(p)
        return out

    def graphic(self, x, net, place, tie=False, layers=None):
        """Something drawn. What makes up a pad has no layer of its own, and is full if no line goes around it."""
        kind, width = x[0].split("_")[1], num(one(x, "stroke") or x, "width", 0) or 0
        filled = (one(x, "fill") or ["", "yes" if layers and (x[0] == "gr_poly" or not width) else "no"])[1] in ("yes", "solid")
        for l in layers or (["Edge.Cuts"] if one(x, "layer")[1:] == ["Edge.Cuts"] else self.layers(x)):
            base = dict(layer=l, net=net, tie=tie)
            if kind == "line":
                pts = [tuple(nums(x, "start")), tuple(nums(x, "end"))]
            elif kind == "arc":
                pts = arc(x)
            elif kind == "rect":
                (x0, y0), (x1, y1) = nums(x, "start"), nums(x, "end")
                pts = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
            elif kind == "circle":
                c, e = nums(x, "center"), nums(x, "end")
                r = math.dist(c, e)
                pts = [(c[0] + r * math.cos(math.tau * i / 16), c[1] + r * math.sin(math.tau * i / 16)) for i in range(16)]
            else:
                pts = self.points(one(x, "pts"))
                if kind == "curve":
                    pts = [tuple(sum(w * p[k] for w, p in zip(((1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3), pts)) for k in (0, 1)) for t in (i / 8 for i in range(9))]
            pts = [place(p) for p in pts]
            if l == "Edge.Cuts":
                self.edges.append(pts if kind in ("line", "arc", "curve") else pts + pts[:1])
            elif kind in ("line", "arc", "curve") or not filled:
                if width > 0:
                    self.tracks.append({**base, "pts": pts if kind in ("line", "arc", "curve") else pts + pts[:1], "width": width})
            else:
                self.polys.append({**base, "poly": pts})

    def footprint(self, f):
        at = nums(f, "at")
        x, y, deg = at[0], at[1], at[2] if len(at) > 2 else 0
        place = lambda p: turn(p, deg, (x, y))
        prop = {p[1]: p[2] for p in all_of(f, "property") if len(p) > 2 and isinstance(p[2], str)}
        text = {t[1]: t[2] for t in all_of(f, "fp_text") if len(t) > 2}
        ref, value = prop.get("Reference", text.get("reference", "?")), prop.get("Value", text.get("value", ""))
        # Not fitted, by its flag or by what its value says.
        absent = "dnp" in (one(f, "attr") or []) or bool(re.search(r"\b(dnp|dnf|dni|n/?c|not (fitted|placed|populated))\b", value, re.I))
        first = len(self.pads)
        for p in all_of(f, "pad"):
            layers = self.layers(p)
            if p[2] == "np_thru_hole" and (d := nums(p, "drill")):
                pos, (w, h) = nums(p, "at"), (d * 2)[:2]
                spot, r = place(pos[:2]), min(w, h) / 2
                # Two half circles, apart if it is a slot.
                ring = [(max(0, w / 2 - r) * s + r * math.cos(math.radians(t)), max(0, h / 2 - r) * u + r * math.sin(math.radians(t))) for s, u, turn_ in ((1, 1, 0), (-1, 1, 90), (-1, -1, 180), (1, -1, 270)) for t in (turn_ + 11.25, turn_ + 33.75, turn_ + 56.25, turn_ + 78.75)]
                self.round_holes.append([turn(q, pos[2] if len(pos) > 2 else 0, spot) for q in ring])
            if p[2] == "np_thru_hole" or not layers:
                continue
            pos = nums(p, "at")
            angle = pos[2] if len(pos) > 2 else 0
            size = nums(p, "size")
            size = size if len(size) > 1 else size * 2
            centre = place(pos[:2])
            drill = [v for v in (one(p, "drill") or [])[1:] if isinstance(v, str) and v != "oval"]
            off = nums(one(p, "drill") or [], "offset") or [0, 0]
            on = lambda q, c=centre, a=angle, o=off: turn((q[0] + o[0], q[1] + o[1]), a, c)
            pad = dict(ref=ref, value=value, part=element(ref, value), absent=absent, number=p[1], net=self.net(p) or self.loose(f, ref, p[1]), at=centre, on=on, size=size, layers=layers, drill=float(drill[0]) if p[2] == "thru_hole" and drill else None)
            pad["poly"] = [on(q) for q in self.pad_shape(p, size)]
            self.pads.append(pad)
            for g in all_of(one(p, "primitives") or [], "gr_poly", "gr_rect", "gr_circle", "gr_line", "gr_arc", "gr_curve"):
                self.graphic(g, pad["net"], on, layers=layers)
        # Copper drawn in a footprint, such as a printed antenna, belongs to its first pad.
        net = next((p["net"] for p in self.pads[first:] if p["net"]), "")
        for g in all_of(f, "fp_poly", "fp_rect", "fp_circle", "fp_line", "fp_arc", "fp_curve"):
            self.graphic(g, net, place, tie=True)
        # Such as the area below a connector that has to stay free. In coordinates of the board.
        for z in all_of(f, "zone"):
            self.zone(z)

    def loose(self, f, ref, number):
        """A name for a pad without a net: its own, but for others of the same number on this part."""
        name, n = f"{ref or '?'}.{number or '?'}", 1
        while self.lone.setdefault((name, n), f) is not f:
            n += 1
        return f"{name}{f' #{n}' if n > 1 else ''} (not connected)"

    @staticmethod
    def pad_shape(p, size):
        w, h = size[0] / 2, size[1] / 2
        cut = {"circle": 0.293 * 2 * w, "oval": 0.293 * 2 * min(w, h)}.get(p[3], 0)
        if p[3] == "roundrect":
            # A straight cut that removes as much as the rounding does.
            cut = 0.655 * num(p, "roundrect_rratio", 0.25) * 2 * min(w, h)
        if p[3] == "circle":
            h = w
        if p[3] == "custom" and "circle" in str(one(p, "options")):
            cut, h = 0.293 * 2 * w, w
        return cut_rect(w, h, cut)


def cut_rect(w, h, cut):
    """A rectangle of twice this size, without its corners."""
    if cut < 0.02:
        return [(-w, -h), (w, -h), (w, h), (-w, h)]
    return [(-w + cut, -h), (w - cut, -h), (w, -h + cut), (w, h - cut), (w - cut, h), (-w + cut, h), (-w, h - cut), (-w, -h + cut)]


def chains(tracks):
    """Join tracks of one width that follow each other, so that bends get proper corners."""
    key = lambda t, p: (t["layer"], t["net"], round(p[0], 3), round(p[1], 3))
    ends = {}
    for i, t in enumerate(tracks):
        for p in (t["pts"][0], t["pts"][-1]):
            ends.setdefault(key(t, p), []).append(i)
    left, out, joints = set(range(len(tracks))), [], []
    for i in range(len(tracks)):
        if i not in left:
            continue
        left.discard(i)
        t = {**tracks[i], "pts": list(tracks[i]["pts"])}
        for side in (-1, 0):
            while True:
                near = ends[key(t, t["pts"][side])]
                j = next((k for k in near if k in left and tracks[k]["width"] == t["width"]), None)
                if len(near) != 2 or j is None:
                    break
                left.discard(j)
                more = tracks[j]["pts"]
                more = more if key(t, more[0]) == key(t, t["pts"][side]) else more[::-1]
                # One that turns back on itself is two traces, as at a pad that both leave the same way.
                (a, b), (c, d) = (t["pts"][-2:] if side else t["pts"][1::-1]), more[:2]
                if (b[0] - a[0]) * (d[0] - c[0]) + (b[1] - a[1]) * (d[1] - c[1]) < -0.9 * math.dist(a, b) * math.dist(c, d):
                    left.add(j)
                    break
                t["pts"] = t["pts"] + more[1:] if side else more[:0:-1] + t["pts"]
        out.append(t)
    # Where widths change at an angle, square ends would leave a notch.
    for (layer, net, x, y), who in ends.items():
        if len({tracks[i]["width"] for i in who}) > 1:
            joints.append(dict(layer=layer, net=net, at=(x, y), width=min(tracks[i]["width"] for i in who)))
    return out, joints


UNIT = {"p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6, "μ": 1e-6, "m": 1e-3, "k": 1e3, "K": 1e3, "M": 1e6, "R": 1, "": 1}


def element(ref, value):
    """What a part is, from its reference and value: 2.7nH, 100p, 4k7, 0R, 49.9."""
    kind = re.match(r"[A-Za-z]*", ref)[0].upper()
    if kind not in ("R", "L", "C", "FB"):
        return None
    # A decimal comma, and the size of the part before its value.
    value = re.sub(r"^\s*(01005|0201|0402|0603|0805|1206|1210|1812|2010|2512)(?=\D*$|[\s_/,;:-]+[\d.])[\s_/,;:-]*", "", value)
    value = re.sub(r"^(\s*\d+),(\d)", r"\1.\2", value)
    m = re.match(r"\s*(\d+(?:\.\d+)?|\.\d+)\s*([pnuµμmkKMR]?)(\d*)", value)
    if not m or kind == "FB":
        return None
    v = float(m[1] + ("." + m[3] if m[3] else "")) * UNIT[m[2]]
    if kind == "R":
        return {"r": v}
    if v <= 0 or v > 1:
        return None
    return {"l_nh": round(v * 1e9, 6)} if kind == "L" else {"c_pf": round(v * 1e12, 6)}


def side(pad, towards):
    """Middle of the pad edge that faces a direction."""
    w, h = pad["size"][0] / 2, pad["size"][1] / 2
    c = pad["on"]((0, 0))
    return max((pad["on"](q) for q in ((w, 0), (-w, 0), (0, h), (0, -h))), key=lambda q: ((q[0] - c[0]) * towards[0] + (q[1] - c[1]) * towards[1]) / (math.dist(q, c) or 1))


def places(b, p, planes, box, drawn):
    """Ways to put a port on a pad, as (cost, net it returns to, port, copper to add or cut for it).
    A port needs an edge that no other copper covers, with one net below its whole width. Where the pad has
    no such edge, a small tab on it or a slot in it makes one, which changes next to nothing."""
    c, net, (w, h) = p["on"]((0, 0)), p["net"], p["size"]
    reach = max(w, h) / 2 + 1
    room = (c[0] - reach, c[1] - reach, c[0] + reach, c[1] + reach)
    hit = lambda q: overlap(bounds(q), room)
    shapes, tracks = {l: [] for l in b.copper}, {l: [] for l in b.copper}
    for kind, xs in (("zone", b.fills), ("pour", b.zones), ("", b.polys)):
        for x in xs:
            # Our own zones fill all they can; of others, only what is there counts.
            if "bounds" not in x:
                x["bounds"] = bounds(x["poly"])
            if (kind != "zone" or x["net"] != net) and (kind != "pour" or x["net"] == net) and overlap(x["bounds"], room):
                shapes[x["layer"]].append((x["net"], kind == "zone", clip_poly(x["poly"], room)))
    for x in b.pads:
        if x is not p and hit(x["poly"]):
            for l in x["layers"]:
                shapes[l].append((x["net"], False, x["poly"]))
    for t in b.tracks:
        for u, v in zip(t["pts"], t["pts"][1:]):
            if hit([u, v]):
                tracks[t["layer"]].append((t["net"], u, v, t["width"] / 2))
    vias = [v for v in b.vias if hit([v["at"]])]
    # Pads show before the zone around them.
    for l in shapes:
        shapes[l].sort(key=lambda s: s[1])

    def at(l, q, grow=0.0):
        """The net at a point of a layer, and whether it is a zone or plane."""
        if l in planes:
            return planes[l], True
        for n, u, v, half in tracks[l]:
            if off(q, u, v) < half + grow:
                return n, False
        for v in vias:
            if math.dist(q, v["at"]) < v["pad"] / 2 + grow and l in v["ends"]:
                return v["net"], False
        return next(((n, wide) for n, wide, poly in shapes[l] if inside(poly, q) or grow and not wide and any(off(q, u, v) < grow for u, v in zip(poly, poly[1:] + poly[:1]))), None)

    under = drawn((c[0] - reach, c[1] - reach, c[0] + reach, c[1] + reach))

    def below(l, qs):
        """The nearest copper above and below, where one net covers all these points."""
        for step in (-1, 1):
            k = b.copper.index(l) + step
            while 0 <= k < len(b.copper):
                seen = {under(b.copper[k], q) for q in qs}
                if seen != {None}:
                    if len(seen) == 1 and seen != {(net, True)} and next(iter(seen))[1]:
                        yield next(iter(seen))[0], b.copper[k], abs(k - b.copper.index(l))
                    break
                k += step

    ends = {l: [(e, f) for t in b.tracks if t["net"] == net and t["layer"] == l for e, f in ((t["pts"][0], t["pts"][1]), (t["pts"][-1], t["pts"][-2])) if inside(p["poly"], e) or any(off(e, u, v) < 0.45 * t["width"] for u, v in zip(p["poly"], p["poly"][1:] + p["poly"][:1]))] for l in p["layers"]}
    # The side away from the traces is best.
    away = [sum(c[i] - f[i] for l in ends for _, f in ends[l]) for i in (0, 1)]
    out = []
    for l in p["layers"]:
        if l in planes:
            continue
        for side in range(4):
            half, wide = p["size"][side % 2] / 2, p["size"][1 - side % 2] / 2
            on = lambda along, across: p["on"](((along, across), (across, along), (-along, across), (across, -along))[side])
            # A via in the pad may stick out of it.
            rim = max([half] + [(v["at"][0] - c[0]) * d[0] + (v["at"][1] - c[1]) * d[1] + v["pad"] / 2 for d in [[on(1, 0)[i] - on(0, 0)[i] for i in (0, 1)]] for v in vias if v["net"] == net and l in v["ends"] and inside(p["poly"], v["at"])])
            line = lambda along, mid, reach: [on(along, mid + reach * (2 * i / n - 1)) for n in [max(4, math.ceil(reach / 0.05))] for i in range(n + 1)]
            d = [on(1, 0)[i] - on(0, 0)[i] for i in (0, 1)]
            cost = -(d[0] * away[0] + d[1] * away[1]) / (math.hypot(*away) or 1) + (0 if ends[l] or not any(away) else 5)
            if not any(away) and wide > 2 * half:
                # A strip without a trace, such as the feed of an antenna, is fed at its end.
                cost += 0.4
            tries = [(cost, half, 0, wide, 0)]
            for reach in (wide / 2, wide / 4):
                if reach >= 0.05:
                    # On a tab, short or past the clearance around a plated hole; or in a slot.
                    tries += [(cost + 0.5 + tab + abs(mid) / wide, half + tab, mid, reach, tab) for tab in [rim - half + 0.05] + [b.clear + 0.4] * bool(p["drill"]) for mid in (0, -wide + reach, wide - reach)]
            if not p["drill"] and half > 0.1:
                tries += [(cost + 3 + abs(k), k * half, 0, min(wide / 2, 0.5), 0) for k in (0, 0.4, -0.4, 0.8, -0.8) if half * (1 - abs(k)) > 0.1]
            for cost, edge, mid, reach, tab in tries:
                q = on(edge, mid)
                slot = not tab and edge < half
                if not (box[0] < q[0] < box[2] and box[1] < q[1] < box[3]):
                    continue
                if slot:
                    if any(math.dist(v["at"], q) < v["pad"] / 2 + 0.6 * reach + 0.1 for v in vias):
                        continue
                    extra = [dict(cut=True, layer=l, poly=[on(edge - a, mid + r * reach) for a, r in ((0, -1), (0, 1), (0.1, 1), (0.1, -1))])]
                else:
                    # Clear of all but zones of other nets just outside, and a tab all along.
                    if any(n[0] == net or not n[1] for x in line(edge + 0.01, mid, reach * 0.95) for n in [at(l, x)] if n) or tab and any(n[0] != net and not n[1] for k in (0, 0.5, 1) for x in line(half + k * tab, mid, reach) for n in [at(l, x, 0.05)] if n):
                        continue
                    extra = [dict(layer=l, net=net, poly=[on(a, mid + r * reach) for a, r in ((half - 0.05, -1), (half - 0.05, 1), (edge, 1), (edge, -1))])] if tab else []
                # Better if there is a little more of the copper below than the port needs.
                for back in (0.15, 0.03):
                    out += [(cost + 0.3 * deep + 0.02 / back, n, dict(at=q, layer=l, ref=ref), extra) for n, ref, deep in below(l, [x for a in (0.02, back) for x in line(edge - a, mid, reach)])]
                if not tab and not slot:
                    for z in b.zones:
                        if z["layer"] != l or z["net"] == net or z["net"].startswith("("):
                            continue
                        # Where the next copper starts. A pad of ground may be closer than the zone around it.
                        far = next((k / 50 for k in range(1, 76) if at(l, on(half + k / 50, 0))), 9)
                        near = far - 0.02
                        for _ in range(12):
                            gap = (near + far) / 2
                            near, far = (near, gap) if at(l, on(half + gap, 0)) else (gap, far)
                        there = at(l, on(half + far + 0.001, 0)) or (None, False)
                        # Zones of tscircuit come cut out; others keep their clearance in the design, and fill all else.
                        gap = 9 if there[0] != z["net"] else (max(far, z["clear"]) if there[1] else far) if "gaps" in z else z["clear"] if there[1] else min(far, z["clear"])
                        if inside(z["poly"], on(half + gap + 0.1, 0)) and all((at(l, on(half + gap + 0.1, a * wide)) or [None])[0] == z["net"] for a in (-0.5, 0, 0.5)) and not any((at(l, on(half + gap * k / 8, a * wide)) or [z["net"]])[0] != z["net"] for k in range(1, 8) for a in (-0.5, 0, 0.5)):
                            out.append((cost + 2, z["net"], dict(at=q, layer=l, to=on(half + gap, 0)), []))
    return out


def seat(b, p, pads, copper, vias, planes, kept, out, notes):
    """Put the ends of a part where its pads face each other and no copper lies between, in the coordinates of
    the design, or say why there is no such place. A part needs an edge to start from, and cannot cross copper."""
    layer, far = p["layer"], math.dist(p["from"], p["to"])
    ends = [out(p[k]) for k in ("from", "to")]
    if layer in planes:
        p.update({"from": ends[0], "to": ends[1]})
        return
    area = bounds(ends + [out(q) for x in pads for q in x["poly"]])
    flat = [s for s in copper if s["layer"] == layer and not s.get("cut") and overlap(spread(s, 0.1), area)]
    solid = [s for s in flat if not s.get("pour")]
    faces = []
    for at, other, pad in zip(ends, reversed(ends), pads):
        c = out(pad["at"])
        r = math.dist(at, c) or 1
        u = ((at[0] - c[0]) / r, (at[1] - c[1]) / r)
        half = min(pad["size"], key=lambda w: -abs(w / 2 - r)) / 2
        on = lambda a, t, at=at, u=u: (at[0] + a * u[0] - t * u[1], at[1] + a * u[1] + t * u[0])
        # Where a via sticks out of the pad, the part starts at the via.
        past = 0
        for v in vias:
            if v.get("net") == pad["net"] and math.dist(v["at"], at) < v["pad"] / 2:
                x, y = v["at"][0] - at[0], v["at"][1] - at[1]
                end = x * u[0] + y * u[1] + math.sqrt(v["pad"] ** 2 / 4 - (x * u[1] - y * u[0]) ** 2)
                past = max(past, end if end < far - 0.05 else 0)
        own = [s for s in flat if s.get("net") == pad["net"]]
        # Stretches of the edge where no copper of the same net goes on, such as a trace that leaves below the part.
        n, runs = 20, []
        for i in range(-n, n + 1):
            t = half * i / n
            # Nor past a corner that is cut off.
            if any(covers(s, on(past + 0.01, t)) for s in own) or not past and not any(covers(s, on(-0.01, t)) for s in own):
                continue
            if runs and runs[-1][1] == i - 1:
                runs[-1][1] = i
            else:
                runs.append([i, i])
        runs = sorted(((j - i) * half / n, (i + j) * half / n / 2) for i, j in runs)
        # Past a trace along the edge, if it ends in an edge of its own.
        if not runs and not past:
            tracks = [s for s in own if "path" in s]
            ways = [next((k / 50 for k in range(1, 150) if not any(covers(s, on(k / 50 + 0.005, t * half)) for s in own)), 9) for t in (-0.8, 0, 0.8)]
            if tracks and max(ways) < far / 2 and max(ways) - min(ways) < 0.03 and all(any(covers(s, on(0.01, t * half)) for s in tracks) for t in (-0.8, 0, 0.8)):
                past, lo, hi = ways[1], ways[1] - 0.03, ways[1] + 0.01
                for _ in range(10):
                    past = (lo + hi) / 2
                    lo, hi = (past, hi) if any(covers(s, on(past, 0)) for s in tracks) else (lo, past)
                runs = [(2 * half, 0)]
        faces.append(dict(on=on, half=half, past=past, own=own, tries=[0] if runs and (past or runs[-1][0] > 1.9 * half) else [t for w, t in reversed(runs) if w > max(0.06, 0.2 * half)]))
    gap = lambda q, w: [s for s in solid if any(covers(s, (q[0] + e * w[1], q[1] - e * w[0])) for e in (-0.005, 0.005))]

    def between(x, y):
        """What solid copper a straight line between the two ends meets, and the line."""
        m, n = faces[0]["on"](faces[0]["past"], x), faces[1]["on"](faces[1]["past"], y)
        r = math.dist(m, n) or 1
        w = ((n[0] - m[0]) / r, (n[1] - m[1]) / r)
        steps = max(4, math.ceil(r / 0.02))
        met = []
        for k in range(1, steps):
            for s in gap((m[0] + (n[0] - m[0]) * k / steps, m[1] + (n[1] - m[1]) * k / steps), w):
                # Its own copper may lie below a part.
                if s.get("net") not in (pads[0]["net"], pads[1]["net"]) and not any(s is t for t in met):
                    met.append(s)
        return met, m, n

    def put(m, n):
        p.update({"from": [round(v, ROUND) for v in m], "to": [round(v, ROUND) for v in n]})

    options = sorted(((abs(x + y), x, y) for x in faces[0]["tries"] for y in faces[1]["tries"]))
    # No slot where the edges are bare. The pad on the other side counts from behind, so its x runs the other way.
    for _, x, y in options:
        met, m, n = between(x, y)
        if not met:
            return put(m, n)
    # A slot past the pad, where copper of its net covers all of the edge, unless that takes the trace off the pad.
    deep, slots = min(0.1, far / 3), []
    for f in faces:
        if not f["tries"]:
            wide = f["half"] + 0.02
            slots.append({"layer": layer, "cut": True, "poly": [[round(v, ROUND) for v in f["on"](f["past"] + a, t)] for a, t in ((0, -wide), (deep, -wide), (deep, wide), (0, wide))]})
    for f, pad in zip(faces, pads):
        if not f["tries"] and severed(f["on"](f["past"] - min(pad["size"]) / 2, 0), f["own"], slots, max(pad["size"])):
            return f"a trace of {pad['net']} as wide as its pad runs on below it, so there is no gap for a part"
    _, x, y = min((abs(x + y), x, y) for x in faces[0]["tries"] or [0] for y in faces[1]["tries"] or [0])
    met, m, n = between(x, y)
    if bad := next((s for s in met if "path" not in s), None):
        return f"copper of {bad.get('net') or 'no net'} lies between its pads, and a part cannot bridge that"
    cut = [(s, split(s, m, n)) for s in met]
    for net in {s.get("net") for s in met} & kept:
        # Pours keep out of the gap that a part bridges.
        bare = {"layer": layer, "cut": True, "path": [m, n], "width": math.dist(m, n)}
        if not still_joined(net, cut, [s for s in copper if s.get("pour")] + [bare] + [s for s in copper if not s.get("pour")], vias, planes, b.copper):
            return f"a trace of {net} runs between its pads, and a part cannot bridge that"
    for s, pieces in cut:
        k = next(i for i, t in enumerate(copper) if t is s)
        copper[k:k + 1] = pieces
        notes.append(f"a trace of {s.get('net') or 'no net'} runs below {p['name']}, which a part cannot bridge: it has a gap there in the design" + (", as it is joined another way, too" if s.get("net") in kept else ""))
    copper.extend(slots)
    put(m, n)


def rounded(copper, vias, order):
    """Traces of the design have pointed corners, and those of the board round ones. Where the point of a wide
    trace would reach other copper, the two legs end at a round piece."""
    out = []
    for s in copper:
        if "path" not in s or s.get("cut") or len(s["path"]) < 3 or s["width"] < 0.3:
            out.append(s)
            continue
        h, now, legs = s["width"] / 2, s["path"][:1], []
        for a, p, c in zip(s["path"], s["path"][1:], s["path"][2:]):
            now.append(p)
            (ax, ay), (cx, cy) = (((q[0] - o[0]) / (math.dist(o, q) or 1), (q[1] - o[1]) / (math.dist(o, q) or 1)) for o, q in ((a, p), (p, c)))
            turn_ = ax * cy - ay * cx
            n1, n2 = ((ay, -ax), (cy, -cx)) if turn_ > 0 else ((-ay, ax), (-cy, cx))
            k = (n1[0] + n2[0]) ** 2 + (n1[1] + n2[1]) ** 2
            if k <= 1 or h * (2 / math.sqrt(k) - 1) < 0.02:
                continue
            tip = (p[0] + 2 * h * (n1[0] + n2[0]) / k, p[1] + 2 * h * (n1[1] + n2[1]) / k)
            point = dict(poly=[[p[0] + h * n1[0], p[1] + h * n1[1]], list(tip), [p[0] + h * n2[0], p[1] + h * n2[1]]])
            others = [t for t in copper if t["layer"] == s["layer"] and not t.get("cut") and not t.get("pour") and t.get("net") != s.get("net")]
            i = order.index(s["layer"])
            others += [dict(circle=v["at"] + [v["pad"] / 2]) for v in vias if v.get("net") != s.get("net") and order.index(v.get("from", order[0])) <= i <= order.index(v.get("to", order[-1]))]
            if any(touch(point, t, 0.02) for t in others):
                legs += [{**s, "path": now}, {**{k: v for k, v in s.items() if k not in ("path", "width")}, "circle": list(p) + [round(h, ROUND)]}]
                now = [p]
        out += legs + [{**s, "path": now + s["path"][-1:]}]
    return out


def split(s, m, n):
    """A trace without the stretch that comes within 0.1 mm of a line."""
    far, out, now = s["width"] / 2 + 0.1, [], []
    clear = lambda q: off(q, m, n) > far
    for a, c in zip(s["path"], s["path"][1:]):
        k = max(1, math.ceil(math.dist(a, c) / 0.02))
        for i in range(k + 1):
            q = [round(a[j] + (c[j] - a[j]) * i / k, ROUND) for j in (0, 1)]
            if clear(q):
                # Corners and both ends of each stretch.
                if len(now) > 1 and now[-1] not in s["path"] and i:
                    now[-1] = q
                elif not now or now[-1] != q:
                    now.append(q)
            elif now:
                out.append(now)
                now = []
    return [{**s, "path": w} for w in out + [now] if len(w) > 1]


def islands(net, layer, copper, vias, planes, order):
    """The pieces that pours of a net make on a layer, as what lies between may divide them. On a grid, which
    takes necks narrower than its step for open."""
    x0, y0, x1, y1 = bounds([q for s in copper if s.get("pour") and s["net"] == net and s["layer"] == layer for q in s["poly"]])
    step = max(0.2, math.sqrt((x1 - x0) * (y1 - y0) / 40000))
    at = copper_at(copper, vias, planes, order, (x0, y0, x1, y1))
    spot = lambda c: (x0 + (c[0] + 0.5) * step, y0 + (c[1] + 0.5) * step)
    cells = {c for i in range(math.ceil((x1 - x0) / step)) for j in range(math.ceil((y1 - y0) / step)) for c in [(i, j)] if (at(layer, spot(c)) or [None])[0] == net}
    out = []
    while cells:
        todo = [cells.pop()]
        now = []
        while todo:
            i, j = todo.pop()
            now.append((i, j))
            for c in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
                if c in cells:
                    cells.discard(c)
                    todo.append(c)
        out.append([spot(c) for c in now])
    return out, step


def still_joined(net, cut, copper, vias, planes, order):
    """Is each trace of a net that got a gap still in one piece, by other copper of the net?"""
    cut = [(s, pieces) for s, pieces in cut if s.get("net") == net]
    left = [t for t in copper if not any(t is s for s, _ in cut)] + [w for _, pieces in cut for w in pieces]
    same = [t for t in left if t.get("net") == net and not t.get("cut") and not t.get("pour")]
    # Pieces of pours follow the shapes, and planes come last.
    lands = [(l, points, step) for l in {t["layer"] for t in left if t.get("pour") and t["net"] == net} for found, step in [islands(net, l, left, vias, planes, order)] for points in found]
    group = list(range(len(same) + len(lands) + 1))

    def root(i):
        while group[i] != i:
            i = group[i]
        return i

    def lie_on(t, layer):
        area = spread(t, 1)
        return [len(same) + k for k, (l, points, step) in enumerate(lands) if l == layer and any(area[0] < q[0] < area[2] and area[1] < q[1] < area[3] and gap(t, q) < 0.8 * step for q in points)]

    for i, t in enumerate(same):
        for j in [j for j in range(i) if same[j]["layer"] == t["layer"] and touch(t, same[j])] + lie_on(t, t["layer"]):
            group[root(i)] = root(j)
    for v in vias:
        if v.get("net") == net:
            ring = dict(circle=v["at"] + [v["pad"] / 2])
            held = [i for i, t in enumerate(same) if touch(t, ring)] + [k for l in {l for l, _, _ in lands} for k in lie_on(ring, l)] + [len(group) - 1] * (net in planes.values())
            for i in held[1:]:
                group[root(i)] = root(held[0])
    return all(len({root(next(i for i, t in enumerate(same) if t is w)) for w in pieces}) == 1 for _, pieces in cut if pieces)


def severed(start, own, slots, size):
    """Does a slot take a good part of the copper around a pad off it? On a grid, as shapes of any kind meet here."""
    n, step = 40, (size + 1.5) / 40
    spot = lambda i, j: (start[0] + i * step, start[1] + j * step)
    full = {(i, j) for i in range(-n, n + 1) for j in range(-n, n + 1) if any(covers(s, spot(i, j)) for s in own)}

    def reached(cells):
        todo, seen = [c for c in ((0, 0),) if c in cells], {(0, 0)}
        while todo:
            i, j = todo.pop()
            for c in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
                if c in cells and c not in seen:
                    seen.add(c)
                    todo.append(c)
        return seen

    left = {c for c in full if not any(inside(s["poly"], spot(*c)) for s in slots)}
    rim = lambda cells: {c for c in cells if max(map(abs, c)) == n}
    before, after = reached(full), reached(left)
    return bool(rim(before)) and not rim(after) or (len(before) - len(after)) * step * step > 0.15 * size * size + 0.1 * size * 2


def convert(b, nets, a):
    notes, sign = b.notes, -1 if b.up else 1
    seen = lambda box: "x {:.2f} to {:.2f}, y {:.2f} to {:.2f}".format(box[0], box[2], *sorted((sign * box[1] + 0.0, sign * box[3] + 0.0)))
    known = {x["net"] for x in b.tracks + b.vias + b.polys + b.zones + b.pads if x["net"] and "(no" not in x["net"]}
    for n in nets:
        if n not in known:
            close = sorted(k for k in known if n.lower() in k.lower())[:8]
            raise SystemExit(f"no copper on net {n!r}" + (f"; did you mean {', '.join(close)}?" if close else "; run without nets to list them"))
    ground = a.ground
    if not ground:
        size = {}
        for f in b.fills:
            size[f["net"]] = size.get(f["net"], 0) + abs(area(f["poly"]))
        some = [n for n in known if n in b.grounds] or [n for n in known if re.search(r"gnd|vss|ground|^/?0v$|^earth", n, re.I)]
        # Blocks and panels have several: the one that these nets meet at some component, if any.
        with_ours = {p["ref"] for p in b.pads if p["net"] in nets}
        met = {p["net"] for p in b.pads if p["ref"] in with_ours}
        ground = max(some, key=lambda n: (n in met and len(some) > 1, size.get(n, 0), n.upper() in ("GND", "/GND")), default=None)
        notes.append(f"ground is {ground}" + (f", and not {', '.join(sorted(set(some) - {ground})[:3])}: --ground takes another" if len(some) > 1 else "") if ground else "found no ground net: name it with --ground")
    elif ground not in known:
        raise SystemExit(f"no copper on net {ground!r}")

    # Parts between the nets, and the pads left for ports.
    ours, by_ref = set(nets), {}
    for p in b.pads:
        by_ref.setdefault(p["ref"], []).append(p)
    parts, used, onward = [], set(), {}

    def part(ref, why=""):
        p, q = by_ref[ref]
        d = (q["at"][0] - p["at"][0], q["at"][1] - p["at"][1])
        parts.append(dict(name=ref, layer=p["layers"][0], **{"from": side(p, d), "to": side(q, (-d[0], -d[1]))}, **p["part"]))
        used.update((id(p), id(q)))
        notes.append(f"{ref} {p['value']} is a part between {p['net']} and {q['net']}{why}")

    plain = lambda pads: len(pads) == 2 and pads[0]["net"] != pads[1]["net"] and pads[0]["part"] and pads[0]["layers"] == pads[1]["layers"] and not pads[0]["drill"]
    for ref, pads in by_ref.items():
        if not any(p["net"] in ours for p in pads):
            continue
        if pads[0]["absent"]:
            notes.append(f"{ref} ({pads[0]['value']}) is not fitted, so it gets no part and no port")
            used.update(map(id, pads))
        elif len(pads) == 2 and pads[0]["net"] != pads[1]["net"] and all(p["net"] in ours | {ground} for p in pads):
            if plain(pads):
                part(ref)
            elif not re.match(r"(J|P|CN|CON|TP|AE|ANT|U|IC)\d*$", ref.split(".")[-1]):
                notes.append(f"{ref} ({pads[0]['value'] or 'no value'}) joins the nets, but is not a plain surface-mount R, L or C with a value, so it is left out")
        elif plain(pads):
            onward.update({f"{ref} {p['value']}": p["net"] for p in pads if p["net"] not in ours})

    mine = lambda x: x["net"] in ours
    # KiCad itself ends at 2147 mm, and beyond that the steps along tracks would take forever.
    far = [p for t in b.tracks for p in t["pts"]] + [p for x in b.pads + b.polys + b.zones for p in x["poly"]] + [v["at"] for v in b.vias]
    if any(abs(c) > 2200 for p in far for c in p):
        raise SystemExit(f"copper at {next(p for p in far if max(map(abs, p)) > 2200)} mm: no board is that large, so the file is damaged")
    if a.box:
        box = [a.box[0], sign * a.box[1], a.box[2], sign * a.box[3]]
        box = [min(box[0], box[2]), min(box[1], box[3]), max(box[0], box[2]), max(box[1], box[3])]
    else:
        pts = [p for t in filter(mine, b.tracks) for p in t["pts"]] + [p for x in filter(mine, b.pads + b.polys) for p in x["poly"]] + [v["at"] for v in filter(mine, b.vias)]
        pts += [p[k] for p in parts for k in ("from", "to")]
        pts += [p for x in joined(b, mine) for p in x["poly"]]
        m = a.margin
        box = [min(p[0] for p in pts) - m, min(p[1] for p in pts) - m, max(p[0] for p in pts) + m, max(p[1] for p in pts) + m]
        # Not past the end of the board.
        edge = [p for r in b.outlines for p in r] or [p for z in b.zones for p in z["poly"]] + [p for t in b.tracks for p in t["pts"]]
        if edge:
            box = [max(box[0], min(p[0] for p in edge)), max(box[1], min(p[1] for p in edge)), min(box[2], max(p[0] for p in edge)), min(box[3], max(p[1] for p in edge))]
            pads = [q for x in [*filter(mine, b.pads + b.polys), *joined(b, mine)] for q in x["poly"]]
            box = [f([v] + [q[i % 2] + s for q in pads]) for i, (v, f, s) in enumerate(zip(box, (min, min, max, max), (-0.1, -0.1, 0.1, 0.1)))]
    if not any(box[0] < p[0] < box[2] and box[1] < p[1] < box[3] for t in filter(mine, b.tracks) for p in t["pts"]) and not any(box[0] < p["at"][0] < box[2] and box[1] < p["at"][1] < box[3] for p in filter(mine, b.pads)):
        raise SystemExit(f"nothing of these nets lies in {seen(box)}; give --box in the coordinates that {b.program} shows")
    for p in parts[:] if a.box else []:
        if not all(box[0] < p[k][0] < box[2] and box[1] < p[k][1] < box[3] for k in ("from", "to")):
            parts.remove(p)
            used.difference_update(map(id, by_ref[p["name"]]))
            notes[:] = [n for n in notes if not n.startswith(f"{p['name']} {by_ref[p['name']][0]['value']} is a part")] + [f"{p['name']} {by_ref[p['name']][0]['value']} lies across the edge of --box, so it is left out"]
    within = lambda p, r=0: box[0] - r < p[0] < box[2] + r and box[1] - r < p[1] < box[3] + r

    # Layers that one net fills wherever they come near the nets. What else is on them further off is dropped.
    reach = a.margin / 2
    steps = [[(p[0] + (q[0] - p[0]) * i / n, p[1] + (q[1] - p[1]) * i / n) for i in range(n + 1)] for t in filter(mine, b.tracks) for p, q in zip(t["pts"], t["pts"][1:]) for n in [math.ceil(math.dist(p, q) / 0.1) or 1]]
    widths = [t["width"] for t in filter(mine, b.tracks) for _ in t["pts"][1:]]
    spots = [bounds(s[k:k + 21]) for s in steps for k in range(0, len(s), 20)] + [bounds(x["poly"]) for x in filter(mine, b.pads + b.polys)] + [v["at"] * 2 for v in filter(mine, b.vias)]
    spots = [(max(x0 - reach, box[0]), max(y0 - reach, box[1]), min(x1 + reach, box[2]), min(y1 + reach, box[3])) for x0, y0, x1, y1 in spots]
    spots = [s for s in set(spots) if s[0] < s[2] and s[1] < s[3]]
    room = bounds([s[:2] for s in spots] + [s[2:] for s in spots])
    near = lambda poly: overlap(bounds(poly), room) and any(overlap(bounds(poly), s) and clip_poly(poly, s) for s in spots)
    crosses = lambda p, q: clip_line(p, q, room) and any(clip_line(p, q, s) for s in spots)

    def filled(l):
        """Is there copper below all of the nets, but for holes around vias?"""
        fills = [(bounds(f["poly"]), f["poly"]) for f in b.fills if f["layer"] == l]
        for s in spots:
            size = abs(sum(area(clip_poly(o, s)) for o in b.outlines)) or (s[2] - s[0]) * (s[3] - s[1])
            if sum(abs(area(clip_poly(f, s))) for r, f in fills if overlap(r, s)) < 0.5 * size:
                return False
        drilled = [(v["at"], v["pad"] / 2) for v in b.vias] + [(p["at"], max(math.dist(p["at"], q) for q in p["poly"])) for p in b.pads if l in p["layers"]] + [(((x0 + x1) / 2, (y0 + y1) / 2), math.dist((x0, y0), (x1, y1)) / 2) for x0, y0, x1, y1 in map(bounds, b.round_holes)]
        drilled = [(q, r + 0.3 + max([z["clear"] for z in b.zones if z["layer"] == l] + [0])) for q, r in drilled if near([(q[0] - r, q[1] - r), (q[0] + r, q[1] - r), (q[0] + r, q[1] + r), (q[0] - r, q[1] + r)])]
        explained = lambda q: any(abs(q[0] - v[0]) < r and math.dist(q, v) < r for v, r in drilled)
        # Pads and other areas, such as a line drawn as one, on a grid.
        for x in filter(mine, b.pads + b.polys):
            if l in x.get("layers", [x.get("layer")]) or not (p := clip_poly(x["poly"], box)):
                continue
            x0, y0, x1, y1 = bounds(p)
            small = [g for r, f in fills if overlap(r, (x0, y0, x1, y1)) for g in [clip_poly(f, (x0, y0, x1, y1))] if g]
            n, m = (max(2, min(80, math.ceil(v / 0.2))) for v in (x1 - x0, y1 - y0))
            if any(inside(p, q) and not any(inside(f, q) for f in small) and not explained(q) for i in range(n) for j in range(m) for q in [(x0 + (x1 - x0) * (i + 0.5) / n, y0 + (y1 - y0) * (j + 0.5) / m)]):
                return False
        for s, w in zip(steps, widths):
            hole = 0
            for k in range(0, len(s), 20):
                part = s[k:k + 21]
                x0, y0, x1, y1 = bounds(part)
                zone = (x0 - w - 0.7, y0 - w - 0.7, x1 + w + 0.7, y1 + w + 0.7)
                small = [g for r, f in fills if overlap(r, zone) for g in [clip_poly(f, zone)] if g]
                bare = lambda q: within(q) and not any(inside(f, q) for f in small) and not explained(q)
                r = math.dist(part[0], part[-1]) or 1
                across = ((part[0][1] - part[-1][1]) / r, (part[-1][0] - part[0][0]) / r)
                n = math.ceil(w / 1.0) if w > 0.5 else 0
                if any(bare(q) for p in part for i in range(-n, n + 1) if i for q in [(p[0] + across[0] * w / 2 * i / n, p[1] + across[1] * w / 2 * i / n)]):
                    return False
                for side in (0, -1, 1):
                    # A gap below a trace forces its return current around; one beside it, less so.
                    gap = 0
                    for p in part:
                        q = (p[0] + side * across[0] * (w / 2 + 0.5), p[1] + side * across[1] * (w / 2 + 0.5))
                        open_ = within(q) and not any(inside(f, q) for f in small)
                        # Even holes side by side are more than the clearance around a via.
                        hole = hole if side else hole + 1 if open_ else 0
                        if hole > 13:
                            return False
                        open_ = open_ and not explained(q)
                        if open_ and side and b.outlines:
                            open_ = any(inside(o, q) and min(off(q, u, v) for u, v in zip(o, o[1:] + o[:1])) > 0.6 for o in b.outlines)
                        gap = gap + 1 if open_ else 0
                        if gap > (4 if side else 0):
                            return False
        return True

    # Openings of hatched copper, where the nets can feel them.
    for z in b.zones:
        if z.get("hatch"):
            held = [q for p in b.pads if z["layer"] in p["layers"] for q in [p["at"]]] + [v["at"] for v in b.vias] + [q for t in b.tracks if t["layer"] == z["layer"] for q in t["pts"]]
            held = [q for q in held if within(q)]
            z["hatch"] = [h for h in z["hatch"] if near(h) and not any(inside(h, q) for q in held)]
            if z["hatch"] and z["layer"] not in (a.plane or []):
                notes.append(f"{z['net']} on {z['layer']} is hatched: its {len(z['hatch'])} openings within {reach:g} mm of these nets are kept, and the rest is taken as solid. --plane {z['layer']} takes all of it as solid, which is quicker, but a trace close above it then shows too low an impedance")
        else:
            z["hatch"] = []
    outlines = [r for r in (clip_poly(o, box) for o in b.outlines) if r]
    planes = {}
    odd = [l for l in a.plane or [] if l not in b.copper and l != "none"]
    if odd:
        raise SystemExit(f"--plane: no copper layer {', '.join(odd)}; there are {', '.join(b.copper)}, or none")
    for l in b.copper:
        if a.plane:
            if l in a.plane:
                planes[l] = ground
            continue
        here = {z["net"] for z in b.zones if z["layer"] == l and near(z["poly"])}
        other = len(here) != 1 or here & ours or any(z["layer"] == l and any(map(near, z["holes"])) for z in b.zones)
        other = other or any(z["layer"] == l and z["hatch"] for z in b.zones)
        other = other or any(t["layer"] == l and t["net"] not in here and any(crosses(p, q) for p, q in zip(t["pts"], t["pts"][1:])) for t in b.tracks)
        other = other or any(x["layer"] == l and x.get("net") not in here and near(x["poly"]) for x in b.keepouts + b.polys)
        other = other or any(l in p["layers"] and p["drill"] is None and p["net"] not in here and near(p["poly"]) for p in b.pads)
        # A pin through an outer plane would end just before it, on a pad with no hole below.
        other = other or len(b.copper) > 2 and l in (b.copper[0], b.copper[-1]) and any(mine(p) and p["drill"] and within(p["at"]) for p in b.pads)
        if not other and filled(l):
            planes[l] = here.pop()
    for l, n in planes.items():
        notes.append(f"{l} is taken for a solid plane without end on {n}" + ("" if a.plane else ", which fills it near these nets; for an antenna near the edge of the board use --plane none"))

    out = lambda p: [round(p[0] - box[0], ROUND) + 0.0, round(box[3] - p[1], ROUND) + 0.0]
    copper, vias, ports = [], [], []
    add = lambda layer, net, **k: copper.append({"layer": layer, **({"net": net} if net else {}), **k}) if layer not in planes else None
    for z in sorted(b.zones, key=lambda z: z["priority"]):
        p = clip_poly(z["poly"], box)
        if p:
            add(z["layer"], z["net"], pour=True, clear=z["clear"], poly=[out(q) for q in p])
            for h in z.get("gaps", []):
                if "circle" in h and within(h["circle"], h["circle"][2]):
                    add(z["layer"], "", cut=True, circle=out(h["circle"]) + [round(h["circle"][2], ROUND)])
                elif "poly" in h and (h := clip_poly(h["poly"], box)):
                    add(z["layer"], "", cut=True, poly=[out(q) for q in h])
            for h in z["hatch"]:
                if h := clip_poly(h, box):
                    add(z["layer"], "", cut=True, poly=[out(q) for q in h])
    for k in b.keepouts:
        p = clip_poly(k["poly"], box)
        if p:
            add(k["layer"], "", cut=True, poly=[out(q) for q in p])
    # What lies outside the board, and in holes milled in it.
    drawn = [l for l in b.copper if l not in planes]
    whole = [(box[0], box[1]), (box[2], box[1]), (box[2], box[3]), (box[0], box[3])]
    for p in [with_holes(whole, outlines)] * (len(outlines) > 0) + [clip_poly(h, box) for h in b.holes]:
        if abs(area(p)) > 1e-3:
            copper.append({"layer": drawn, "cut": True, "poly": [out(q) for q in p]})
    for r in b.outlines + b.holes if b.edge_clear else []:
        for run in cut_line(r + r[:1], box):
            copper.append({"layer": drawn, "cut": True, "path": [out(q) for q in run], "width": 2 * b.edge_clear})
    lines, joints = chains(b.tracks)
    for t in lines:
        # Tiny jogs in wide traces do nothing, but make spikes of their corners.
        pts, w = t["pts"], t["width"]
        t["pts"], over = pts[:1], []
        for q, after in zip(pts[1:], pts[2:]):
            # Measured against what is left of the trace, or a smooth curve would become straight.
            over.append(q)
            last = t["pts"][-1]
            if max(math.dist(q, last), math.dist(q, after)) > w / 4 or any(off(p, last, after) > w / 20 for p in over):
                t["pts"].append(q)
                over = []
        t["pts"].append(pts[-1])
        for run in cut_line(t["pts"], box):
            add(t["layer"], t["net"], path=[out(p) for p in run], width=t["width"], **({"tie": True} if t.get("tie") else {}))
    for j in joints:
        if within(j["at"]) and not any(j["layer"] in p["layers"] and inside(p["poly"], j["at"]) for p in b.pads):
            add(j["layer"], j["net"], circle=out(j["at"]) + [round(j["width"] / 2, ROUND)])
    for x in b.polys:
        p = clip_poly(x["poly"], box)
        if p:
            add(x["layer"], x["net"], poly=[out(q) for q in p], **({"tie": True} if x["tie"] else {}))

    def barrel(net, ends):
        """The layers a hole joins. One that only passes a plane of another net ends before it."""
        i, j = sorted(map(b.copper.index, ends))
        while i < j and planes.get(b.copper[i], net) != net:
            i += 1
        while i < j and planes.get(b.copper[j], net) != net:
            j -= 1
        return b.copper[i], b.copper[j]

    def hole(at, drill, pad, net, ends):
        ends = barrel(net, ends)
        if ends[0] == ends[1]:
            add(ends[0], net, circle=out(at) + [round(pad / 2, ROUND)])
            return
        span = {} if ends == (b.copper[0], b.copper[-1]) else {"from": ends[0], "to": ends[1]}
        vias.append({"at": out(at), "drill": drill, "pad": pad, **span, **({"net": net} if net else {})})

    for p in b.pads:
        poly = clip_poly(p["poly"], box)
        if poly:
            for l in p["layers"]:
                add(l, p["net"], poly=[out(q) for q in poly])
            if p["drill"] and within(p["at"]) and len(b.copper) > 1 and not any(v["at"] == out(p["at"]) for v in vias):
                small = p.get("ring", min(p["size"]))
                hole(p["at"], p["drill"], round(max(small, p["drill"] + 0.05), ROUND), p["net"], (b.copper[0], b.copper[-1]))
    # Holes that go through a trace or a pad.
    solid = [s for s in copper if s.get("net") and not s.get("cut") and not s.get("pour")]
    for h in b.holes + b.round_holes:
        if p := clip_poly(h, box):
            shape = {"layer": drawn, "cut": True, "poly": [out(q) for q in p]}
            hit = sorted({s["net"] for s in solid if touch(s, shape, -0.01)})
            if hit:
                copper.append(shape)
                notes.append(f"a hole or cutout near ({sum(q[0] for q in p) / len(p):.2f}, {sign * sum(q[1] for q in p) / len(p):.2f}) goes through copper of {', '.join(hit[:4])}, which is taken away there")
            elif h in b.round_holes and near(h) and any("gaps" not in z and inside(z["poly"], h[0]) for z in b.zones):
                copper.append(shape)
    # Some boards join pads with vias of next to no drill. They still conduct.
    token = [v for v in b.vias if within(v["at"]) and v["drill"] < 0.05]
    for v in token:
        v["drill"] = round(v["pad"] / 2, ROUND)
    if token:
        notes.append(f"{len(token)} vias have a drill below 0.05 mm: took half their pad instead")
    holes = {tuple(v["at"]) for v in vias}
    for v in b.vias:
        if within(v["at"]) and tuple(out(v["at"])) not in holes:
            hole(v["at"], v["drill"], v["pad"], v["net"], v["ends"])

    copper = rounded(copper, vias, b.copper)
    join(copper, vias, b.pads, notes)
    for p in parts[:]:
        why = seat(b, p, by_ref[p["name"]], copper, vias, planes, ours | {ground}, out, notes)
        if why:
            parts.remove(p)
            used.difference_update(map(id, by_ref[p["name"]]))
            notes[:] = [n for n in notes if not n.startswith(f"{p['name']} {by_ref[p['name']][0]['value']} is a part")]
            notes.append(f"{p['name']} {by_ref[p['name']][0]['value']} IS LEFT OUT: {why}. Its pads get ports instead, where you can connect it in a circuit simulator")

    # A port at the far side of each pad, away from its trace.

    order = lambda p: [nets.index(p["net"]) if p["net"] in nets else len(nets)] + [int(x) if x.isdigit() else x for x in re.split(r"(\d+)", p["ref"] + "." + p["number"])]
    chosen = [b.pad_named(c.strip()) for c in a.ports.split(",")] if a.ports else None
    label = lambda p: f"{p['ref']}.{p['number']}"
    free = [p for p in sorted(b.pads, key=order) if p["net"] in ours - {ground}]
    # Nor where a pad without a net just touches one of them, unless there is no other.
    free = free if chosen else [p for p in free if not p.get("loose")] or free
    if chosen:
        held = {label(p): p for p in free if id(p) in used}
        for c in chosen:
            if c in held:
                p = held[c]
                raise SystemExit(f"--ports: {c} is an end of {p['ref']}, which " + ("is not fitted" if p["absent"] else "is a part between two of these nets, so it can have no port: leave out one of the nets, and the design ends at " + p["ref"]))
        missing = [c for c in chosen if c not in map(label, free)]
        if missing:
            raise SystemExit(f"no pad {', '.join(missing)} on these nets; there are {', '.join(map(label, free))}")
        free = sorted((p for p in free if label(p) in chosen), key=lambda p: chosen.index(label(p)))
    def drawn(room):
        (x0, y1), (x1, y0) = out(room[:2]), out(room[2:])
        # Ground may be drawn as one large pad.
        at = copper_at(done, vias, planes, b.copper, (x0, y0, x1, y1), ground=True)
        return lambda l, q: at(l, out(q))

    done = list(copper)
    # One for each component, as its pads on one net are joined inside.
    ways = {}
    for p in free:
        if id(p) not in used and within(p["at"], 1e-6):
            ways.setdefault(label(p) if chosen else (p["ref"], p["net"]), []).append((p, places(b, p, planes, box, drawn)))
    if lost := [c for c in chosen or [] if c not in ways]:
        raise SystemExit(f"--ports: {', '.join(lost)} lies outside of what is kept, {seen(box)}")
    points = [k for k, w in ways.items() if re.match(r"TP\d", w[0][0]["ref"])]
    if not chosen and 1 < len(ways) - len(points):
        for k in points:
            notes.append(f"{k[0]} is a test point, so it gets no port")
            del ways[k]
    # Printed antennas and the like are pads, too, but nothing gets soldered there.
    whole = lambda ref: bounds([v for q in by_ref[ref] for v in q["poly"]])
    printed = lambda p: not p["drill"] and (any(q.get("span", 0) > 6 for q in by_ref[p["ref"]] if q["net"] == p["net"]) or {q["net"] for q in by_ref[p["ref"]]} == {p["net"]} and max(whole(p["ref"])[2] - whole(p["ref"])[0], whole(p["ref"])[3] - whole(p["ref"])[1]) > 6)
    large = [k for k, w in ways.items() if all(printed(p) for p, _ in w)]
    if not chosen and len(large) < len(ways):
        for k in large:
            w = ways[k]
            notes.append(f"{k[0]} is taken for printed copper, as it is more than 6 mm long: no port there, but --ports {label(w[0][0])} puts one")
            del ways[k]
    for w in [w for w in ways.values() if not any(x[1] for x in w)]:
        notes.append(f"{', '.join(dict.fromkeys(label(p) for p, _ in w[:4]))}: no other copper below or beside it, so no port. If the signal goes in or out there and not just to an antenna, add one by hand where the trace leaves the pad")
    ways = [[(cost, n, i, p, port, extra) for i, (p, tries) in enumerate(w) for cost, n, port, extra in tries] for w in ways.values()]
    # All against one net if possible: ground, or else the plane that is closest.
    best = lambda w, only=None: min((x for x in w if only in (None, x[1])), key=lambda x: (x[0] + (x[1] != ground), x[2]), default=None)
    ways = [w for w in ways if w]
    totals = {n: sum(best(w, n)[0] + (n != ground) for w in ways) for n in {x[1] for w in ways for x in w} if all(best(w, n) for w in ways)}
    only = min(totals, key=totals.get, default=None)
    backs, named = set(), []
    for w in ways:
        _, n, _, p, q, extra = best(w, only)
        backs.add(n)
        copper += [{**x, "poly": [out(v) for v in x["poly"]]} for x in extra]
        named.append(label(p))
        ports.append({"id": len(ports) + 1, "at": out(q["at"]), "layer": q["layer"], **({"ref": q["ref"]} if "ref" in q else {"to": out(q["to"])})})
        more = len({x[2] for x in w})
        notes.append(f"port {len(ports)} is {p['ref']} pad {p['number']} on {p['net']}, against {n} " + (f"on {q['ref']}" if "ref" in q else f"beside it on {q['layer']}")
                     + (f"; {more} pads of {p['ref']} are on this net, --ports takes others" if more > 1 else "")
                     + ("; THIS IS A GUESS, as the pad is large: where the signal really comes in, add a small pad on the same net, or move the port there by hand" if printed(p) and extra and "cut" in extra[0] else "; a slot in the pad makes room for it" if extra and "cut" in extra[0] else "; a small tab on the pad makes room for it" if extra else ""))
    if backs - {ground}:
        notes.append(f"some ports return to {', '.join(sorted(backs - {ground}))}, as that is the nearest copper there")
    if len(backs) > 1:
        # What joins them on the board, too, nearest first.
        at = lambda ref: min(math.dist(out(by_ref[ref][0]["at"]), q["at"]) for q in ports)
        caps = sorted((r for r, pads in by_ref.items() if plain(pads) and not any(q["name"] == r for q in parts) and not pads[0]["absent"] and {p["net"] for p in pads} <= backs and all(within(p["at"], -0.5) for p in pads)), key=at)[:8]
        for r in caps:
            part(r, ", as ports return to both")
            if why := seat(b, parts[-1], by_ref[r], copper, vias, planes, ours | {ground}, out, notes):
                parts.pop()
                notes[-1] = f"{r} {by_ref[r][0]['value']} between {' and '.join(sorted(backs))} is left out: {why}"
        if not caps:
            notes.append("NOTHING HERE JOINS " + " AND ".join(sorted(backs)) + ", to which the ports return: a wider --margin may bring in capacitors that do")
    if not ports:
        notes.append("no ports: these nets have no free pads here. Add ports by hand to simulate; dc needs none")
    if len(ports) > 8:
        notes.append(f"{len(ports)} ports take long and say little: choose some with --ports {','.join(named[:2])}, and a part of the board with --box")

    if not a.box and (a.plane == ["none"] or not planes and len(ports) == 1):
        wide = [f for f in b.fills if f["net"] == ground]
        lost = sum(abs(area(f["poly"])) for f in wide) - sum(abs(area(clip_poly(f["poly"], box))) for f in wide)
        if lost > 0.05 * sum(abs(area(f["poly"])) for f in wide):
            notes.append(f"{ground} goes on beyond what is kept here. If this is an antenna, it uses all of it: take the whole board with --plane none --margin 200")
    if onward:
        notes.append("the signal goes on through " + ", ".join(f"{r} to {n}" for r, n in list(onward.items())[:6]) + ": name such a net, too, to include it")
    stack = [{**l, **({"plane": True, "net": planes[l["copper"]]} if l.get("copper") in planes else {})} for l in b.stack]
    d = {"stackup": stack, "copper": copper, "vias": vias, "ports": ports}
    if parts:
        values = {}
        for p in parts:
            # Its name for its value, so that it can be tuned without changes to the file.
            key, name = next(k for k in ("r", "l_nh", "c_pf") if k in p), re.sub(r"[^A-Za-z0-9_]", "_", p["name"])
            name = "_" + name if name[:1].isdigit() else name
            if name and name not in values:
                values[name], p[key] = p[key], name
        if values:
            d = {"params": values, **d}
            notes.append("values to tune, in ohm, nH and pF: " + ", ".join(f"{k} {v:g}" for k, v in list(values.items())[:8]) + (", ..." if len(values) > 8 else ""))
        d["parts"] = parts
    if a.pads:
        for p in sorted((p for p in b.pads if p["net"] in ours | {ground} and within(p["at"])), key=order):
            notes.append(f"pad {label(p)} on {p['net']}: at {out(p['at'])} on {' and '.join(p['layers'][:1] + p['layers'][1:][-1:])}")
    if a.band:
        d["sweep"] = {"from_ghz": a.band[0], "to_ghz": a.band[1]}
    notes.append(f"kept {seen(box)} of the board; (0, 0) in the design is ({box[0]:.2f}, {sign * box[3] + 0.0:.2f}) there" + ("" if b.up else ", and y points up"))
    return d


def fab_stack(b, path):
    """The laminate that the board is really made of, as the user has it in a file."""
    seen = path
    for _ in range(8):
        try:
            with open(path, encoding="utf-8-sig") as f:
                d = json.load(f)
        except OSError as e:
            raise SystemExit(f"--stackup {seen}: {e}")
        except ValueError as e:
            raise SystemExit(f"--stackup {path} is not a JSON file, in UTF-8 and without comments: {e}")
        if not isinstance(d, dict) or not isinstance(d.get("stackup"), str):
            break
        # A design that itself names a file.
        path = os.path.join(os.path.dirname(path), d["stackup"]) if os.path.isfile(os.path.join(os.path.dirname(path), d["stackup"])) else d["stackup"]
    layers = d.get("stackup") if isinstance(d, dict) else d
    if not isinstance(layers, list) or not all(isinstance(l, dict) and ("copper" in l or "h" in l and "er" in l) for l in layers):
        raise SystemExit(f'--stackup {path}: this takes a list of layers from top to bottom, such as [{{"copper": "{b.copper[0]}"}}, {{"er": 4.2, "tand": 0.015, "h": 0.2}}, {{"copper": "{b.copper[-1]}"}}], or a design with such a "stackup"')
    number = lambda v, least: isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and v >= least
    for i, l in enumerate(layers):
        if "copper" in l and not number(l.get("t", 0), 0) or "copper" not in l and not (number(l["h"], 1e-4) and number(l["er"], 1) and number(l.get("tand", 0), 0)):
            raise SystemExit(f"--stackup {path}: layer {i + 1}, {json.dumps(l)}: " + ("t is the thickness of the copper" if "copper" in l else "h is a thickness above 0, er at least 1, and tand the loss tangent") + ", as plain numbers in mm")
        odd = set(l) - ({"copper", "t", "plane", "net", "rough_um", "sigma"} if "copper" in l else {"er", "h", "tand", "at_ghz", "mask"})
        if odd:
            raise SystemExit(f"--stackup {path}: layer {i + 1}, {json.dumps(l)}: {' and '.join(sorted(odd))} is not known here; copper takes t and rough_um, laminate er, h, tand, at_ghz and mask")
        if l.get("mask") and 0 < i < len(layers) - 1:
            raise SystemExit(f"--stackup {path}: layer {i + 1} is a solder mask, which must be the first or the last layer")
        if i and "copper" in l and "copper" in layers[i - 1]:
            raise SystemExit(f"--stackup {path}: there is nothing between the copper layers {layers[i - 1]['copper']} and {l['copper']}; give the laminate, such as {{\"er\": 4.2, \"tand\": 0.015, \"h\": 0.2}}")
    there = [l["copper"] for l in layers if "copper" in l]
    if len(there) != len(b.copper):
        raise SystemExit(f"--stackup {path} has {len(there)} copper layers, but the board has {len(b.copper)}: {', '.join(b.copper)}")
    # Other names are fine, as the order counts, but not the same ones in another order.
    if any(n in b.copper and n != m for n, m in zip(there, b.copper)):
        raise SystemExit(f"--stackup {path} has the copper layers {', '.join(there)}, but the board has {', '.join(b.copper)}, from top to bottom")
    unit = d.get("units", "mm") if isinstance(d, dict) else "mm"
    scale = {"mm": 1, "mil": 0.0254, "um": 1e-3, "in": 25.4}.get(unit)
    if not scale:
        raise SystemExit(f"--stackup {path}: units is {unit}; use mm, mil, um or in")
    layers = [{k: round(v * scale, 6) if k in ("h", "t") else v for k, v in l.items()} for l in layers]
    thick = lambda ls: sum(l.get("h", l.get("t", 0.035) if "copper" in l else 0) for l in ls)
    if abs(thick(layers) - thick(b.stack)) > 0.1 * thick(b.stack):
        b.notes.append(f"{path} IS {thick(layers):.2f} mm THICK, but the board file says {thick(b.stack):.2f} mm: took {path}. Is it the one for this board?")
    names = iter(b.copper)
    # Which layers are planes is for this board to say.
    b.stack = [{**{k: v for k, v in l.items() if k not in ("plane", "net")}, "copper": next(names)} if "copper" in l else l for l in layers]
    b.notes[:] = [n for n in b.notes if not n.startswith(("NO STACKUP", "some laminate"))] + [f"stackup from {path}"]


def dump(d):
    """One line for each shape, so that people can edit it."""
    body = []
    for k, v in d.items():
        rows = ",\n    ".join(json.dumps(x, ensure_ascii=False) for x in v) if isinstance(v, list) else None
        body.append(f'  "{k}": ' + (f"[\n    {rows}\n  ]" if rows else json.dumps(v)))
    return "{\n" + ",\n".join(body) + "\n}\n"


def rules(path):
    """Clearances of the default net class and of the board edge, kept in the project file."""
    out = {"clearance": 0.2, "min_copper_edge_clearance": 0.0}
    try:
        project = json.load(open(re.sub(r"\.kicad_pcb$", "", path) + ".kicad_pro", encoding="utf-8"))
        out["min_copper_edge_clearance"] = float(project["board"]["design_settings"]["rules"]["min_copper_edge_clearance"])
        out["clearance"] = float(next(c for c in project["net_settings"]["classes"] if c["name"] == "Default")["clearance"])
    except (OSError, ValueError, KeyError, TypeError, StopIteration):
        pass
    return out


def numbers(text, n, what):
    """The numbers of an option, or an end with what it takes."""
    try:
        out = [float(v) for v in text.split(",")]
    except ValueError:
        out = []
    if len(out) != n or not all(map(math.isfinite, out)):
        raise SystemExit(f"{what}, but got {text!r}")
    return out


def options(a):
    """Look at these before the board, which has no part in a wrong one."""
    if not (math.isfinite(a.margin) and a.margin > 0):
        raise SystemExit(f"--margin is the mm of board to keep around the nets, more than 0, but got {a.margin:g}")
    a.box = a.box and numbers(a.box, 4, "--box takes x0,y0,x1,y1 in mm")
    if a.box and (a.box[0] == a.box[2] or a.box[1] == a.box[3]):
        raise SystemExit("--box has no size; it takes two opposite corners, x0,y0,x1,y1")
    a.band = a.band and numbers(a.band, 2, "--band takes two frequencies in GHz, such as 2,3")
    if a.band and not 0.001 <= a.band[0] <= a.band[1] <= 200:
        raise SystemExit(f"--band goes from the lower to the higher frequency in GHz, 0.001 to 200, but got {a.band[0]:g},{a.band[1]:g}")
    if a.out and os.path.exists(a.out) and os.path.exists(a.board) and os.path.samefile(a.out, a.board):
        raise SystemExit("-o names the board file itself, which would be lost; give the design a name of its own")
    if a.out and a.stackup and os.path.exists(a.out) and os.path.exists(a.stackup) and os.path.samefile(a.out, a.stackup):
        raise SystemExit("-o names the stackup file itself, which would be lost; give the design a name of its own")


def read(path):
    return Board(parse(open(path, encoding="utf-8-sig").read()), rules(path))


def main(doc, read):
    p = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("board")
    p.add_argument("nets", nargs="*")
    p.add_argument("-o", "--out")
    p.add_argument("--ports")
    p.add_argument("--margin", type=float, default=4.0)
    p.add_argument("--box")
    p.add_argument("--ground")
    p.add_argument("--plane", action="append")
    p.add_argument("--band")
    p.add_argument("--stackup")
    p.add_argument("--pads", action="store_true")
    a = p.parse_intermixed_args()  # So that nets may come after options, too.
    options(a)
    try:
        b = read(a.board)
    except (OSError, ValueError) as e:
        raise SystemExit(f"{a.board}: {e}")
    if not a.nets:
        size = {}
        for t in b.tracks:
            size[t["net"]] = size.get(t["net"], 0) + sum(math.dist(p, q) for p, q in zip(t["pts"], t["pts"][1:]))
        pads = {}
        for x in b.pads:
            pads.setdefault(x["net"], []).append(f"{x['ref']}.{x['number']}")
        print("layers:", ", ".join(b.copper))
        for n in sorted(n for n in set(size) | set(pads) if n and "(no" not in n):
            print(f"{n}: {size.get(n, 0):.1f} mm of track; pads {', '.join(pads.get(n, ['none'])[:6])}{' ...' if len(pads.get(n, [])) > 6 else ''}")
        if not any(n and "(no" not in n for n in set(size) | set(pads)):
            print(f"no nets: none of the {len(b.pads)} pads is connected to anything. Give the net of the signal and that of the ground a name in the source of the board, and import again")
        if a.out:
            raise SystemExit(f"nothing written to {a.out}: name the nets to import, after the board")
        return
    nets = list(dict.fromkeys(b.net_named(n) for n in a.nets))
    a.ground = a.ground and b.net_named(a.ground)
    b.choose(nets)
    if a.stackup:
        fab_stack(b, a.stackup)
    text = dump(convert(b, nets, a))
    word = "replaced" if a.out and os.path.exists(a.out) else "wrote"
    if a.out:
        try:
            with open(a.out, "w", encoding="utf-8") as f:
                f.write(text)
        except OSError as e:
            raise SystemExit(f"cannot write {a.out}: {e.strerror}")
    else:
        print(text, end="")
    print("\n".join(list(dict.fromkeys(b.notes)) + ([f"{word} {a.out}; next: yaems check {a.out}"] if a.out else [])), file=sys.stderr)


def run(doc, read, program):
    try:
        main(doc, read)
    except (ArithmeticError, AttributeError, LookupError, RecursionError, TypeError, ValueError) as e:
        # A damaged file mostly, or something of KiCad that was not known here.
        at = e.__traceback__
        while at.tb_next:
            at = at.tb_next
        raise SystemExit(f"cannot make sense of this board file: {type(e).__name__} in line {at.tb_lineno} of {os.path.basename(at.tb_frame.f_code.co_filename)}, {e}. If {program} opens the board, this is a fault of the importer worth reporting")


if __name__ == "__main__":
    run(__doc__, read, "KiCad")
