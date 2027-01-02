//! The suite-neutral board description: parse, resolve parameters, validate. All output in mm.
use crate::args;
use crate::expr::{self, Params};
use crate::stack::{Layer, Stack};
use serde::Deserialize;
use serde::de::DeserializeOwned;
use std::collections::BTreeMap;
use std::io::Read;
use serde_json::{Map, Value, json};

pub type P2 = [f64; 2];

pub fn unit_scale(u: Option<&str>) -> Result<f64, String> {
    match u {
        None | Some("mm") => Ok(1.0),
        Some("mil") => Ok(0.0254),
        Some("um") => Ok(1e-3),
        Some("in") => Ok(25.4),
        Some(u) => Err(format!("unknown units \"{u}\"; use mm, mil, um or in")),
    }
}

/// The unit a design is drawn in, for messages about it.
#[derive(Clone, Copy, Debug)]
pub struct Unit {
    /// Its length in mm.
    scale: f64,
    name: &'static str,
}

impl Unit {
    pub fn of(scale: f64) -> Self {
        let name = [(1.0, "mm"), (0.0254, "mil"), (1e-3, "um"), (25.4, "in")].iter().find(|u| u.0 == scale).map_or("mm", |u| u.1);
        Self { scale: if name == "mm" { 1.0 } else { scale }, name }
    }

    /// A number of mm in this unit, as precise as with so many decimals in mm.
    fn number(self, mm: f64, decimals: i32) -> f64 {
        let k = 10f64.powi(decimals + self.scale.log10().ceil() as i32);
        (mm / self.scale * k).round() / k + 0.0
    }

    /// A length with its unit.
    pub fn len(self, mm: f64) -> String {
        format!("{} {}", self.number(mm, 3), self.name)
    }

    /// A small length with its unit.
    pub fn fine(self, mm: f64) -> String {
        format!("{} {}", self.number(mm, 4), self.name)
    }

    /// A place on the board, as it would be typed.
    pub fn at(self, p: P2) -> String {
        format!("({}, {})", self.number(p[0], 3), self.number(p[1], 3))
    }

    /// A length without its unit, not rounded.
    pub fn exact(self, mm: f64) -> f64 {
        mm / self.scale
    }

    /// The same, rounded.
    pub fn bare(self, mm: f64) -> f64 {
        self.number(mm, 3)
    }

    pub fn name(self) -> &'static str {
        self.name
    }
}

/// The scale of a design's lengths. Units that are no string must not pass for mm.
pub fn scale_of(d: &Value) -> Result<f64, String> {
    match d.get("units") {
        Some(u) if !u.is_string() => Err(format!("units is {u}; use \"mm\", \"mil\", \"um\" or \"in\"")),
        u => unit_scale(u.and_then(Value::as_str)),
    }
}

/// No board is larger, mm. Far beyond it numbers lose their digits, and the solver its way.
pub const FAR: f64 = 1e4;

/// Read a design from a file. Agents also send it as JSON text within a string.
pub fn read(path: &str) -> Result<Value, String> {
    const MOST: u64 = 32_000_000;
    if path.trim_start().starts_with(['{', '[']) {
        return crate::args::parse_once(path).map_err(|e| format!("this string is taken as JSON text, but {e}; send the design as an object, or the path to a file"));
    }
    match crate::store::kind(path) {
        Some("design") => return crate::store::get(path),
        Some(k) => return Err(format!("{path} is the handle of a {k}; what goes here is a design (its handle d_..., a file, or the JSON itself)")),
        None => {}
    }
    let mut text = String::new();
    std::fs::File::open(path).and_then(|f| f.take(MOST + 1).read_to_string(&mut text)).map_err(|e| format!("cannot read {}: {e}", clip(&whole(path))))?;
    if text.len() as u64 > MOST {
        return Err(format!("{path} is over {} MB, too large for a design", MOST / 1_000_000));
    }
    let noted = || text.lines().any(|l| l.trim_start().starts_with("//") || l.trim_start().starts_with('#'));
    crate::args::parse_once(&text).map_err(|e| format!("{path}: {e}{}", if noted() { "; JSON has no comments, so take those out" } else { "" }))
}

/// The whole path of a file, as a relative one starts wherever the program was started.
pub fn whole(path: &str) -> String {
    std::path::absolute(path).map_or_else(|_| path.into(), |p| p.display().to_string())
}

/// The start of a text that may be long, to repeat in an error.
pub fn clip(s: &str) -> String {
    if s.chars().count() <= 200 { s.into() } else { s.chars().take(200).chain("...".chars()).collect() }
}

/// So many errors tell the story; the rest only fill an agent's context.
fn some(mut l: Vec<String>, what: &str) -> Vec<String> {
    const MOST: usize = 12;
    let n = l.len();
    if n > MOST + 1 {
        l.truncate(MOST);
        l.push(format!("and {} more {what}", n - MOST));
    }
    l
}

#[derive(Clone, Debug)]
pub enum Outline {
    Path { pts: Vec<P2>, width: f64 },
    Poly(Vec<P2>),
}

#[derive(Clone, Debug)]
pub struct Shape {
    /// Index into the stackup.
    pub layer: usize,
    pub net: Option<String>,
    pub outline: Outline,
    pub cut: bool,
    /// Deliberately joins two nets, like the shorting strip of an inverted-F.
    pub tie: bool,
    /// Set for pours: distance kept from copper on other nets.
    pub pour: Option<f64>,
    /// Place in the list as given; one entry may stand on several layers.
    pub number: usize,
}

#[derive(Clone, Debug)]
pub struct Via {
    pub at: P2,
    /// Upper and lower stackup index.
    pub span: (usize, usize),
    pub drill: f64,
    pub pad: f64,
    /// Clearance from the pad to copper on other nets; None follows the pour's own.
    pub clear: Option<f64>,
    pub net: Option<String>,
    pub tie: bool,
}

#[derive(Clone, Debug)]
pub struct Port {
    pub id: u32,
    pub at: P2,
    pub layer: usize,
    pub back: Return,
    pub z0: f64,
}

#[derive(Clone, Debug)]
pub enum Return {
    Layer(usize),
    Point(P2),
}

#[derive(Clone, Copy, Debug)]
pub enum Element {
    R(f64),
    L { h: f64, q: Option<f64> },
    C { f: f64, q: Option<f64> },
}

#[derive(Clone, Debug)]
pub struct Part {
    pub name: String,
    pub layer: usize,
    pub from: P2,
    pub to: P2,
    pub element: Element,
}

#[derive(Clone, Debug)]
pub struct Design {
    pub stack: Stack,
    pub shapes: Vec<Shape>,
    pub vias: Vec<Via>,
    pub ports: Vec<Port>,
    pub parts: Vec<Part>,
    pub sweep: Option<(f64, f64)>,
    pub unit: Unit,
    /// How far `widen` moved the edges of copper, out or in.
    pub grown: f64,
    /// The copper of each layer as it comes out, where `widen` makes it differ from what is drawn.
    made: BTreeMap<usize, Vec<Op>>,
}

/// What a polygon does to the copper drawn before it.
#[derive(Clone, Debug, PartialEq)]
pub enum Act {
    Add,
    Cut,
    /// Fill, as pour number k of the layer.
    Pour(usize),
    /// Take away what belongs to these pours.
    Clear(Vec<usize>),
}
pub type Op = (Vec<P2>, Act);

/// Whether copper is left at a point, given the operations that cover it.
pub fn copper<'a>(acts: impl Iterator<Item = &'a Act>) -> bool {
    // Nothing, solid copper, or a pour.
    let mut now: Option<Option<usize>> = None;
    for a in acts {
        match a {
            Act::Add => now = Some(None),
            Act::Cut => now = None,
            Act::Pour(k) => now = Some(Some(*k)),
            Act::Clear(of) => {
                if matches!(now, Some(Some(k)) if of.contains(&k)) {
                    now = None;
                }
            }
        }
    }
    now.is_some()
}

/// A number, or an expression over params.
#[derive(Clone, Debug, Deserialize)]
#[serde(from = "Value")]
struct Num(Value);
impl From<Value> for Num {
    fn from(v: Value) -> Self {
        Num(v)
    }
}

#[derive(Deserialize)]
#[serde(untagged)]
enum OneOrMany {
    One(String),
    Many(Vec<String>),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawShape {
    layer: OneOrMany,
    net: Option<String>,
    path: Option<Vec<[Num; 2]>>,
    width: Option<Num>,
    rect: Option<[Num; 4]>,
    circle: Option<[Num; 3]>,
    poly: Option<Vec<[Num; 2]>>,
    #[serde(default)]
    pour: bool,
    clear: Option<Num>,
    #[serde(default)]
    cut: bool,
    #[serde(default)]
    tie: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawVia {
    at: Option<[Num; 2]>,
    along: Option<Vec<[Num; 2]>>,
    pitch: Option<Num>,
    from: Option<String>,
    to: Option<String>,
    drill: Num,
    pad: Option<Num>,
    clear: Option<Num>,
    net: Option<String>,
    #[serde(default)]
    tie: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPort {
    id: u32,
    at: [Num; 2],
    layer: String,
    #[serde(rename = "ref")]
    back: Option<String>,
    to: Option<[Num; 2]>,
    z0: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPart {
    name: Option<String>,
    layer: String,
    from: [Num; 2],
    to: [Num; 2],
    r: Option<Num>,
    l_nh: Option<Num>,
    c_pf: Option<Num>,
    q: Option<Num>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSweep {
    from_ghz: f64,
    to_ghz: f64,
}

struct Ctx {
    params: Params,
    scale: f64,
}

impl Ctx {
    fn raw(&self, n: &Num) -> Result<f64, String> {
        match &n.0 {
            Value::Number(v) => Ok(v.as_f64().unwrap()),
            Value::String(s) => expr::eval(s, &self.params),
            v => Err(format!("expected a number or expression, got {v}")),
        }
    }
    fn len(&self, n: &Num) -> Result<f64, String> {
        let v = self.raw(n)? * self.scale;
        if v.abs() <= FAR { Ok(v) } else { Err(format!("{v:.3e} mm is out of range; lengths are in mm unless units says otherwise, and at most 10 m")) }
    }
    fn size(&self, n: &Num, what: &str) -> Result<f64, String> {
        let v = self.len(n)?;
        if v > 0.0 { Ok(v) } else { Err(format!("{what} must be positive, got {}", v / self.scale)) }
    }
    /// A number that goes by a name of its own, which errors mention.
    fn named(&self, n: &Num, what: &str) -> Result<f64, String> {
        self.raw(n).map_err(|e| format!("{what}: {e}"))
    }
    fn pt(&self, p: &[Num; 2]) -> Result<P2, String> {
        Ok([self.len(&p[0])?, self.len(&p[1])?])
    }
    fn pts(&self, p: &[[Num; 2]]) -> Result<Vec<P2>, String> {
        p.iter().map(|p| self.pt(p)).collect()
    }
}

const FIELDS: [&str; 11] = ["name", "units", "params", "stackup", "copper", "vias", "ports", "parts", "dc", "widen", "sweep"];

pub fn check_band(from: f64, to: f64) -> Result<(), String> {
    if from > 200.0 || to > 200.0 {
        Err(format!("{from} to {to} GHz is beyond the limit of 200 GHz; from_ghz and to_ghz are in GHz, so 2.4 GHz is 2.4"))
    } else if from > to {
        Err(format!("from_ghz ({from}) must not be above to_ghz ({to})"))
    } else if !(from >= 0.001) {
        Err(format!("from_ghz is {from}, but the lowest is 0.001 (1 MHz)"))
    } else {
        Ok(())
    }
}

/// The most vias, shapes and so on of a design.
const MANY: usize = 20_000;

/// Parse each array entry separately so errors name the entry.
fn entries<T: DeserializeOwned, U>(d: &Map<String, Value>, key: &str, mut f: impl FnMut(T) -> Result<Vec<U>, String>) -> Result<Vec<U>, String> {
    let Some(v) = d.get(key) else { return Ok(vec![]) };
    let items = v.as_array().ok_or(format!("{key} must be an array"))?;
    let mut out = vec![];
    for (i, item) in items.iter().enumerate() {
        let raw = args::read::<T>(item).map_err(|e| format!("{key}[{i}]: {e}{}", if e.ends_with("expected a number") && e.contains("got string") { "; expressions over params are for coordinates and sizes only" } else { "" }))?;
        out.extend(f(raw).map_err(|e| format!("{key}[{i}]: {e}"))?);
        // One entry may stand for many, such as a row of vias.
        if out.len() > MANY {
            return Err(format!("over {MANY} {key}, too many for a simulation; keep to the part of the board that matters"));
        }
    }
    Ok(out)
}

impl Design {
    pub fn parse(v: &Value) -> Result<Self, String> {
        let d = v.as_object().ok_or("a design is a JSON object")?;
        if let Some(k) = d.keys().find(|k| !FIELDS.contains(&k.as_str())) {
            return Err(format!("unknown field \"{k}\"; a design has: {}, goals, pairs", FIELDS.join(", ")));
        }
        let scale = scale_of(v)?;
        let mut c = Ctx { params: Params::new(), scale };
        c.params = resolve_params(d.get("params"))?;
        let layers = d.get("stackup").ok_or("a design needs a stackup")?;
        let mut stack = Stack::parse(layers, scale)?;
        // Planes are on GND unless they say otherwise. A board that spells it gnd means the same.
        let nets: Vec<&str> = ["copper", "vias"].iter().filter_map(|k| d.get(*k)?.as_array()).flatten().filter_map(|x| x.get("net")?.as_str()).collect();
        if let Some(own) = nets.iter().find(|n| n.eq_ignore_ascii_case("GND")).filter(|_| !nets.contains(&"GND")) {
            for (l, v) in stack.0.iter_mut().zip(layers.as_array().into_iter().flatten()) {
                if let (Layer::Copper { net, .. }, None) = (l, v.get("net")) {
                    *net = own.to_string();
                }
            }
        }
        let mut number = 0..;
        let shapes = entries(d, "copper", |s: RawShape| {
            let k = number.next().unwrap();
            Ok(shape(&c, &stack, s)?.into_iter().map(|s| Shape { number: k, ..s }).collect())
        })?;
        let mut vias = entries(d, "vias", |v: RawVia| via(&c, &stack, v))?;
        let ports = entries(d, "ports", |p: RawPort| {
            let back = match (&p.back, &p.to) {
                (Some(l), None) => Return::Layer(stack.find(l)?),
                (None, Some(t)) => Return::Point(c.pt(t)?),
                _ => return Err("give ref (the ground layer) or to (a point on the ground copper of the same layer)".into()),
            };
            let z0 = p.z0.unwrap_or(50.0);
            if !(0.1..=10000.0).contains(&z0) {
                return Err("z0 must be 0.1 to 10000 ohm".into());
            }
            Ok(vec![Port { id: p.id, at: c.pt(&p.at)?, layer: stack.find(&p.layer)?, back, z0 }])
        })?;
        for (i, p) in ports.iter().enumerate() {
            if ports[..i].iter().any(|q| q.id == p.id) {
                return Err(format!("ports[{i}]: id {} is used twice", p.id));
            }
        }
        let mut count = 0;
        let parts = entries(d, "parts", |p: RawPart| {
            count += 1;
            let q = p.q.as_ref().map(|q| c.named(q, "q")).transpose()?;
            let element = match (&p.r, &p.l_nh, &p.c_pf) {
                (Some(r), None, None) => Element::R(c.named(r, "r")?),
                (None, Some(l), None) => Element::L { h: c.named(l, "l_nh")? * 1e-9, q },
                (None, None, Some(f)) => Element::C { f: Some(c.named(f, "c_pf")? * 1e-12).filter(|f| *f != 0.0).unwrap_or(NOT_FITTED), q },
                _ => return Err("give exactly one of r (ohm), l_nh, c_pf".into()),
            };
            if matches!(element, Element::R(_)) && q.is_some() {
                return Err("q applies to l_nh and c_pf only; give the loss of a resistor in r".into());
            }
            if matches!(element, Element::R(v) | Element::L { h: v, .. } | Element::C { f: v, .. } if v < 0.0) || q.is_some_and(|q| q < 0.01) {
                return Err("component values must be positive, and q at least 0.01".into());
            }
            // Beyond these, sums in the solver lose the rest of the board.
            if matches!(element, Element::R(v) if v > 1e9) || matches!(element, Element::L { h: v, .. } | Element::C { f: v, .. } if v > 1.0) {
                return Err("component value out of range: at most 1e9 ohm, 1 H or 1 F. Leave the part out for an open circuit".into());
            }
            Ok(vec![Part { name: p.name.unwrap_or_else(|| format!("part {count}")), layer: stack.find(&p.layer)?, from: c.pt(&p.from)?, to: c.pt(&p.to)?, element }])
        })?;
        let sweep: Option<RawSweep> = d.get("sweep").map(args::read).transpose().map_err(|e| format!("sweep: {e}"))?;
        if let Some(s) = &sweep {
            check_band(s.from_ghz, s.to_ghz).map_err(|e| format!("sweep: {e}"))?;
        }
        // Each pour keeps clear of everything on its layer, one by one.
        let pours = shapes.iter().filter(|s| s.pour.is_some()).count();
        if pours * (shapes.len() + vias.len()) > 50 * MANY {
            return Err(format!("{pours} pours next to {} shapes and vias are too many; keep to the part of the board that matters", shapes.len() + vias.len()));
        }
        let mut out = Self { stack, shapes, vias: vec![], ports, parts, sweep: sweep.map(|s| (s.from_ghz * 1e9, s.to_ghz * 1e9)), unit: Unit::of(scale), grown: 0.0, made: BTreeMap::new() };
        // A via without a net takes the net of the copper it lands on.
        for v in &mut vias {
            if v.net.is_none() {
                let on = |pour: bool| out.shapes.iter().find(|s| !s.cut && s.pour.is_some() == pour && s.net.is_some() && (s.layer == v.span.0 || s.layer == v.span.1) && s.contains(v.at));
                v.net = on(false).or_else(|| on(true)).and_then(|s| s.net.clone());
            }
        }
        out.vias = vias;
        let widen = d.get("widen").map_or(Ok(0.0), |v| c.len(&Num(v.clone()))).map_err(|e| format!("widen: {e}"))?;
        if widen != 0.0 {
            out.widen(widen).map_err(|e| format!("with copper {} {} than drawn, {e}", out.unit.len(widen.abs()), if widen > 0.0 { "wider" } else { "narrower" }))?;
        }
        Ok(out)
    }

    /// Move all copper edges by half of `by`: out, so that traces get wider by it and gaps narrower,
    /// or in. Drills stay. Ports and parts go with the edge they sit on.
    fn widen(&mut self, by: f64) -> Result<(), String> {
        let e = by / 2.0;
        self.grown = e;
        for s in &self.shapes {
            if let (Outline::Path { width, .. }, false, None) = (&s.outline, s.cut, s.pour)
                && width + by < 1e-3
            {
                return Err(format!("copper[{}], {} wide, is etched away", s.number, self.unit.len(*width)));
            }
        }
        for v in &self.vias {
            if v.clear.unwrap_or(0.2) - by < 1e-3 {
                return Err(format!("the gap around the via at {} closes", self.unit.at(v.at)));
            }
        }
        // Moved as a whole: shapes that only touch would come apart if each shrank by itself.
        for layer in (0..self.stack.0.len()).filter(|l| matches!(self.stack.0[*l], Layer::Copper { plane: false, .. })) {
            let ops = self.layer_ops(layer);
            if ops.is_empty() {
                continue;
            }
            let was = crate::mesh::outline_to(&ops, &[], 1e-4)?;
            let mut moved = as_ops(&was);
            moved.extend(was.iter().flat_map(|l| rim(l, e)).map(|p| (p, if e > 0.0 { Act::Add } else { Act::Cut })));
            let now = as_ops(&crate::mesh::outline_to(&moved, &[], 1e-4)?);
            if e > 0.0 && let Some((k, p)) = self.closed(layer, &was, &now, e) {
                return Err(format!("a gap beside copper[{k}] closes near {} on {}", self.unit.at(p), self.stack.name(layer)));
            }
            // A point that is on no edge stays, for the usual error.
            let go = |p: &mut P2| {
                if nearest_edge(&ops, *p).is_some_and(|x| x.0 <= 0.01)
                    && let Some((_, q)) = nearest_edge(&now, *p).filter(|x| x.0 < 1.5 * e.abs() + 0.01)
                {
                    *p = q;
                }
            };
            for p in self.ports.iter_mut().filter(|p| p.layer == layer) {
                go(&mut p.at);
                if let Return::Point(t) = &mut p.back {
                    go(t);
                }
            }
            for p in self.parts.iter_mut().filter(|p| p.layer == layer) {
                go(&mut p.from);
                go(&mut p.to);
            }
            self.made.insert(layer, now);
        }
        // The rest of the program asks these what lies where, on which net and how wide.
        for v in &mut self.vias {
            (v.pad, v.clear) = ((v.pad + by).max(1.01 * v.drill), Some(v.clear.unwrap_or(0.2) - by));
        }
        for s in &mut self.shapes {
            let e = if s.cut { -e } else { e };
            s.outline = match &s.outline {
                Outline::Path { pts, width } if width + 2.0 * e > 1e-3 && !s.cut => Outline::Path { pts: stretched(pts, e), width: width + 2.0 * e },
                o => Outline::Poly(offset(&o.polygon(), e)),
            };
            s.pour = s.pour.map(|c| c - by);
        }
        Ok(())
    }

    /// The shortest coil or capacitor on a board that has both.
    pub fn trap(&self) -> Option<f64> {
        let l = self.parts.iter().filter(|p| matches!(p.element, Element::L { .. })).count();
        let c = self.parts.iter().filter(|p| matches!(p.element, Element::C { .. })).count();
        let long = self.parts.iter().filter(|p| !matches!(p.element, Element::R(_))).map(|p| (p.to[0] - p.from[0]).hypot(p.to[1] - p.from[1])).fold(f64::MAX, f64::min);
        (l > 0 && c > 0).then_some(long.max(0.2))
    }

    /// Where a point that was on the edge of copper as drawn went with it, if the edge moved in.
    pub fn drawn_in(&self, layer: usize, p: P2) -> P2 {
        let Some(now) = self.made.get(&layer).filter(|now| self.grown < 0.0 && !copper(now.iter().filter(|o| inside(&o.0, p)).map(|o| &o.1))) else { return p };
        nearest_edge(now, p).filter(|x| x.0 < 0.01 - 1.5 * self.grown).map_or(p, |x| x.1)
    }

    /// Where copper with its edges moved out by `e` fills a gap beside a drawn shape: just beyond the
    /// new edge there is copper too. Slits within pours do not count.
    fn closed(&self, layer: usize, was: &[Vec<P2>], now: &[Op], e: f64) -> Option<(usize, P2)> {
        let solid: Vec<(&Shape, Vec<P2>)> = self.shapes.iter().filter(|s| s.layer == layer && !s.cut && s.pour.is_none()).map(|s| (s, s.outline.polygon())).collect();
        let boxes: Vec<[P2; 2]> = now.iter().map(|o| extent(std::slice::from_ref(&o.0))).collect();
        let filled = |p: P2| copper(now.iter().zip(&boxes).filter(|(o, b)| !apart([p, p], **b, 0.0) && inside(&o.0, p)).map(|(o, _)| &o.1));
        for (a, b) in edges(was) {
            let l = (b[0] - a[0]).hypot(b[1] - a[1]);
            // Near a corner the next side is close anyway.
            if l < 8.0 * e {
                continue;
            }
            let (d, n) = ([(b[0] - a[0]) / l, (b[1] - a[1]) / l], ((l / 0.5).ceil() as usize).clamp(3, 20));
            for i in 0..n {
                let t = 3.0 * e + (l - 6.0 * e) * i as f64 / (n - 1) as f64;
                let at = |out: f64| [a[0] + d[0] * t + d[1] * out, a[1] + d[1] * t - d[0] * out];
                if filled(at(e + 5e-4)) && let Some(s) = solid.iter().find(|s| inside(&s.1, at(-1e-3))) {
                    return Some((s.0.number, at(0.0)));
                }
            }
        }
        None
    }

    /// Without anything on its layers.
    pub fn bare(self) -> Self {
        Self { shapes: vec![], vias: vec![], ports: vec![], parts: vec![], made: BTreeMap::new(), ..self }
    }

    /// Whether a via has a pad on a layer: at its ends, and where there is copper of its net.
    fn has_pad(&self, v: &Via, layer: usize) -> bool {
        layer == v.span.0 || layer == v.span.1 || v.net.is_some() && self.shapes.iter().any(|s| s.layer == layer && !s.cut && s.net == v.net)
    }

    /// Ordered operations giving a layer's copper: pours with their clearances first, then
    /// everything else in the order written.
    pub fn layer_ops(&self, layer: usize) -> Vec<Op> {
        if let Some(o) = self.made.get(&layer) {
            return o.clone();
        }
        let on: Vec<&Shape> = self.shapes.iter().filter(|s| s.layer == layer).collect();
        let vias: Vec<&Via> = self.vias.iter().filter(|v| v.span.0 <= layer && layer <= v.span.1).collect();
        let mut ops = vec![];
        let pours: Vec<(&Shape, f64)> = on.iter().filter_map(|s| Some((*s, s.pour?))).collect();
        for (k, (p, clear)) in pours.iter().enumerate() {
            // Where pours on different nets overlap, the later one wins and keeps its clearance.
            let others: Vec<usize> = (0..k).filter(|j| pours[*j].0.net != p.net).collect();
            if !others.is_empty() {
                ops.extend(p.outline.grown(*clear).into_iter().map(|g| (g, Act::Clear(others.clone()))));
            }
            ops.push((p.outline.polygon(), Act::Pour(k)));
            // Clearances around other copper take from this pour alone, so only those that reach it count.
            let all = extent(&[p.outline.polygon()]);
            let mut keep_off = |g: Vec<P2>| {
                if !apart(extent(std::slice::from_ref(&g)), all, 0.0) {
                    ops.push((g, Act::Clear(vec![k])));
                }
            };
            // Never fill the gap a component bridges.
            for q in self.parts.iter().filter(|q| q.layer == layer) {
                let len = (q.to[0] - q.from[0]).hypot(q.to[1] - q.from[1]);
                if len > 1e-6 {
                    keep_off(strip(&[q.from, q.to], len / 2.0));
                }
            }
            for s in on.iter().filter(|s| !s.cut && !s.tie && s.pour.is_none() && (s.net.is_none() || s.net != p.net)) {
                s.outline.grown(*clear).into_iter().for_each(&mut keep_off);
            }
            for v in vias.iter().filter(|v| !v.tie && (v.net.is_none() || v.net != p.net)) {
                keep_off(circle(v.at, v.pad / 2.0 + v.clear.unwrap_or(*clear)));
            }
        }
        for s in on.iter().filter(|s| s.pour.is_none()) {
            ops.push((s.outline.polygon(), if s.cut { Act::Cut } else { Act::Add }));
        }
        for v in vias.iter().filter(|v| self.has_pad(v, layer)) {
            ops.push((circle(v.at, v.pad / 2.0), Act::Add));
        }
        ops
    }

    /// Things that parse but are probably mistakes. Errors first.
    pub fn problems(&self) -> (Vec<String>, Vec<String>) {
        let (mut errors, mut warnings) = (vec![], vec![]);
        let name = |i: usize| self.stack.copper_names()[self.stack.0[..i].iter().filter(|l| matches!(l, crate::stack::Layer::Copper { .. })).count()].to_owned();
        // Each shape as the outlines left after the cuts drawn later on its layer.
        let cuts: Vec<(usize, &Shape, Vec<Vec<P2>>)> = self.shapes.iter().enumerate().filter(|(_, c)| c.cut).map(|(i, c)| (i, c, vec![c.outline.polygon()])).collect();
        let left = |i: usize, s: &Shape| {
            let whole = vec![s.outline.polygon()];
            let taken: Vec<Op> = cuts.iter().filter(|(j, c, p)| *j > i && c.layer == s.layer && overlap(&whole, p)).map(|(_, _, p)| (p[0].clone(), Act::Cut)).collect();
            if taken.is_empty() {
                return whole;
            }
            let ops: Vec<Op> = whole.into_iter().map(|p| (p, Act::Add)).chain(taken).collect();
            crate::mesh::outline(&ops, &[]).unwrap_or_default()
        };
        let solid: Vec<(usize, &Shape, Vec<Vec<P2>>)> = self.shapes.iter().enumerate().filter(|(_, s)| !s.cut && s.pour.is_none()).map(|(i, s)| (s.number, s, left(i, s))).collect();
        // Most shapes of a board are far from each other, which their extents tell at once.
        let extents: Vec<[P2; 2]> = solid.iter().map(|s| extent(&s.2)).collect();
        for (k, (i, a, pa)) in solid.iter().enumerate() {
            for (l, (j, b, pb)) in solid.iter().enumerate().skip(k + 1) {
                if a.layer != b.layer || a.tie || b.tie || a.net == b.net || apart(extents[k], extents[l], 0.05) {
                    continue;
                }
                let (Some(na), Some(nb)) = (&a.net, &b.net) else { continue };
                let gap = if overlap(pa, pb) { 0.0 } else { spacing(pa, pb) };
                if gap < 1e-4 {
                    errors.push(format!("short: copper[{i}] ({na}) touches copper[{j}] ({nb}) on {}", name(a.layer)));
                } else if gap < 0.05 {
                    warnings.push(format!("copper[{i}] ({na}) and copper[{j}] ({nb}) are only {} apart on {}", self.unit.len(gap), name(a.layer)));
                }
            }
            for v in &self.vias {
                if v.span.0 <= a.layer && a.layer <= v.span.1 && !a.tie && !v.tie
                    && let (Some(na), Some(nv)) = (&a.net, &v.net)
                    && na != nv
                    && overlap(pa, &[circle(v.at, if self.has_pad(v, a.layer) { v.pad } else { v.drill } / 2.0)])
                {
                    errors.push(format!("short: via at {} ({nv}) hits copper[{i}] ({na}) on {}", self.unit.at(v.at), name(a.layer)));
                }
            }
        }
        warnings = some(warnings, "narrow gaps");
        for s in &self.shapes {
            // Large outlines come from other programs, which know the order.
            if let Outline::Poly(p) = &s.outline && p.len() <= 100 && crosses(p) {
                warnings.push(format!("the outline of copper[{}] crosses itself; list the corners in order, going around", s.number));
            }
        }
        for (k, v) in self.vias.iter().enumerate() {
            for w in &self.vias[k + 1..] {
                let apart = (v.at[0] - w.at[0]).hypot(v.at[1] - w.at[1]);
                // Stacked vias share a layer but no height.
                if apart < 0.5 * (v.drill + w.drill) && v.span.0.max(w.span.0) < v.span.1.min(w.span.1) {
                    errors.push(if apart < 1e-3 { format!("there are two vias at {}; remove one", self.unit.at(v.at)) } else { format!("the holes of the vias at {} and {} overlap; move them {} apart or more, or remove one", self.unit.at(v.at), self.unit.at(w.at), self.unit.len(0.5 * (v.drill + w.drill) + 0.2)) });
                    continue;
                }
                let (Some(nv), Some(nw)) = (&v.net, &w.net) else { continue };
                if nv == nw || v.tie || w.tie {
                    continue;
                }
                let r = |v: &Via, l: usize| if self.has_pad(v, l) { v.pad } else { v.drill } / 2.0;
                let copper = |l: &usize| matches!(self.stack.0[*l], crate::stack::Layer::Copper { .. });
                if apart < 0.5 * (v.pad + w.pad) && let Some(l) = (v.span.0.max(w.span.0)..=v.span.1.min(w.span.1)).filter(copper).find(|l| apart < r(v, *l) + r(w, *l)) {
                    errors.push(format!("short: via at {} ({nv}) touches via at {} ({nw}) on {}", self.unit.at(v.at), self.unit.at(w.at), name(l)));
                }
            }
        }
        // Copper without a net joins whatever it touches, also through more of its kind.
        let blank: Vec<_> = solid.iter().filter(|(_, s, _)| s.net.is_none()).collect();
        let mut seen = vec![false; blank.len()];
        for k in 0..blank.len() {
            let (mut todo, mut nets) = (vec![k], vec![]);
            while let Some(k) = todo.pop() {
                if std::mem::replace(&mut seen[k], true) {
                    continue;
                }
                let (_, s, poly) = blank[k];
                todo.extend((0..blank.len()).filter(|j| !seen[*j] && blank[*j].1.layer == s.layer && touch(poly, &blank[*j].2)));
                nets.extend(solid.iter().filter(|(_, o, p)| o.layer == s.layer && !o.tie && !s.tie && touch(poly, p)).filter_map(|o| o.1.net.clone()));
                let end = |v: &Via, l: usize| [circle(v.at, if self.has_pad(v, l) { v.pad } else { v.drill } / 2.0)];
                for v in self.vias.iter().filter(|v| !v.tie && !s.tie && v.span.0 <= s.layer && s.layer <= v.span.1 && touch(poly, &end(v, s.layer))) {
                    nets.extend(v.net.clone());
                    // One without a net carries on to other layers.
                    let on = |o: &Shape, p: &Vec<Vec<P2>>| v.net.is_none() && o.layer != s.layer && v.span.0 <= o.layer && o.layer <= v.span.1 && touch(p, &end(v, o.layer));
                    todo.extend((0..blank.len()).filter(|j| !seen[*j] && on(blank[*j].1, &blank[*j].2)));
                    nets.extend(solid.iter().filter(|(_, o, p)| !o.tie && on(o, p)).filter_map(|o| o.1.net.clone()));
                }
            }
            nets.sort();
            nets.dedup();
            if nets.len() > 1 {
                errors.push(format!("short: copper[{}], which has no net, joins {} on {}; give it a net, or \"tie\": true if this is meant", blank[k].0, nets.join(" and "), name(blank[k].1.layer)));
            }
        }
        for p in &self.parts {
            // Someone typed henries or farads.
            if let Element::L { h: v, .. } | Element::C { f: v, .. } = p.element
                && let (field, unit, scale) = if let Element::L { .. } = p.element { ("l_nh", "nH", 1e9) } else { ("c_pf", "pF", 1e12) }
                && v > 0.0 && v != NOT_FITTED && v * scale < 1e-4
            {
                warnings.push(format!("{}: {field} is {:.1e} {unit}, next to nothing; {field} takes the number of {unit}, so 2.7 {unit} is 2.7", p.name, v * scale));
            }
        }
        for (k, p) in self.parts.iter().enumerate() {
            for q in self.parts[k + 1..].iter().filter(|q| q.layer == p.layer) {
                if room([p.from, p.to], [q.from, q.to]) < 0.08 {
                    errors.push(format!("{} and {} lie on top of each other; place them side by side, at least {} apart", p.name, q.name, self.unit.len(0.1)));
                }
            }
        }
        for (k, p) in self.ports.iter().enumerate() {
            for q in self.ports[k + 1..].iter().filter(|q| q.layer == p.layer && (q.at[0] - p.at[0]).hypot(q.at[1] - p.at[1]) < 0.01) {
                errors.push(format!("ports {} and {} are at the same place, {}; put each at its own trace end", p.id, q.id, self.unit.at(p.at)));
            }
        }
        let mut need_edge: Vec<(String, usize, P2)> = vec![];
        for p in &self.ports {
            need_edge.push((format!("port {}", p.id), p.layer, p.at));
            match p.back {
                Return::Point(t) => need_edge.push((format!("port {} ground point", p.id), p.layer, t)),
                Return::Layer(l) if l == p.layer => errors.push(format!("port {}: ref is the port's own layer; use to for a coplanar ground point", p.id)),
                _ => {}
            }
        }
        for p in &self.parts {
            need_edge.push((format!("{} from", p.name), p.layer, p.from));
            need_edge.push((format!("{} to", p.name), p.layer, p.to));
        }
        let mut ops = std::collections::BTreeMap::new();
        for (what, layer, at) in need_edge {
            match nearest_edge(ops.entry(layer).or_insert_with(|| self.layer_ops(layer)), at) {
                None => errors.push(format!("{what}: no copper on {}", name(layer))),
                Some((d, q)) if d > 0.01 => errors.push(format!("{what} at {} must sit on a copper edge; nearest edge on {} is {} away at {}{}", self.unit.at(at), name(layer), self.unit.len(d), self.unit.at(q), self.swallowed(layer, at))),
                _ => {}
            }
        }
        let bare: Vec<String> = self.vias.iter().filter(|v| v.net.is_none()).map(|v| format!("via at {} has no net, so pours keep clear of it", self.unit.at(v.at))).collect();
        warnings.extend(some(bare, "vias without a net"));
        for layer in 0..self.stack.0.len() {
            let on: Vec<_> = self.shapes.iter().enumerate().filter(|(_, s)| s.layer == layer).collect();
            if on.iter().any(|(_, s)| s.pour.is_some()) {
                warnings.extend(some(on.iter().filter(|(_, s)| !s.cut && !s.tie && s.net.is_none()).map(|(_, s)| format!("copper[{}] has no net, so pours keep clear of it", s.number)).collect(), "shapes without a net"));
            }
            if self.stack.plane_net(layer).is_some() && !on.is_empty() {
                warnings.push(format!("{} is a solid plane, so shapes and cuts drawn on it have no effect. Vias on other nets pass it in clearance holes, which are modelled", name(layer)));
            }
        }
        warnings.extend(self.stack.doubts(self.unit));
        if errors.is_empty() {
            let (wrong, odd) = crate::wiring::look(self);
            errors.extend(wrong);
            warnings.extend(some(odd, "such warnings"));
        }
        (some(errors, "errors"), warnings)
    }

    /// Why there is no copper edge at a point where a shape ends, if another shape covers it.
    fn swallowed(&self, layer: usize, p: P2) -> String {
        let on: Vec<(&Shape, Vec<P2>)> = self.shapes.iter().filter(|s| s.layer == layer && !s.cut).map(|s| (s, s.outline.polygon())).collect();
        let ends: Vec<_> = on.iter().filter(|(_, o)| edge_distance(o, p) < 0.01).map(|(s, _)| &s.net).collect();
        let over = on.iter().find(|(s, o)| ends.contains(&&s.net) && inside(o, p) && edge_distance(o, p) >= 0.01);
        over.map_or(String::new(), |(s, _)| {
            let net = s.net.as_ref().map_or(String::new(), |n| format!(" on the same net ({n})"));
            format!(". A {}{net} covers the end of the copper here, so there is no edge left; end the {0} before this point", if s.pour.is_some() { "pour" } else { "shape" })
        })
    }
}

/// Clean outlines, copper on the left, as copper and holes in it.
fn as_ops(loops: &[Vec<P2>]) -> Vec<Op> {
    let mut l: Vec<(f64, &Vec<P2>)> = loops.iter().map(|l| (area(l), l)).filter(|l| l.0.abs() > 1e-8).collect();
    // What lies within a hole comes after it.
    l.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
    l.into_iter().map(|(a, l)| (l.clone(), if a > 0.0 { Act::Add } else { Act::Cut })).collect()
}

/// The strips between an outline, copper on its left, and the same moved by `e` away from the copper.
/// Corners stay sharp, unless their tip would move by over 4 `e`: those are cut off square at `e`.
fn rim(l: &[P2], e: f64) -> Vec<Vec<P2>> {
    let n = l.len();
    let dir = |i: usize| {
        let (a, b) = (l[i % n], l[(i + 1) % n]);
        let len = (b[0] - a[0]).hypot(b[1] - a[1]);
        [(b[0] - a[0]) / len, (b[1] - a[1]) / len]
    };
    let to = |a: P2, d: P2, l: f64| [a[0] + d[0] * l, a[1] + d[1] * l];
    (0..n).map(|i| {
        let (p, d, q) = (dir(i + n - 1), dir(i), dir(i + 1));
        // Where the strip of the side along `d` ends at a corner with the side along `o`. Strips of both
        // sides share the line from the corner to the first point, so that nothing is left between them.
        let end = |at: P2, o: P2, turn: f64, on: P2| {
            let cos = d[0] * o[0] + d[1] * o[1];
            if turn * e <= 0.0 {
                vec![to(at, [d[1], -d[0]], e)]
            } else if cos > -0.875 {
                vec![to(at, [d[1] + o[1], -d[0] - o[0]], e / (1.0 + cos))]
            } else {
                // Half of the corner's angle has this sine and cosine. The way out leads along `on`.
                let (sin, half) = ((0.5 * (1.0 + cos).max(0.0)).sqrt(), (0.5 * (1.0 - cos)).sqrt());
                let side = [d[1] * e.signum(), -d[0] * e.signum()];
                let out = [side[0] * sin + on[0] * half, side[1] * sin + on[1] * half];
                vec![to(at, out, e.abs()), to(to(at, side, e.abs()), on, e.abs() * (1.0 - sin) / half)]
            }
        };
        let (a, b) = (l[i], l[(i + 1) % n]);
        let turn = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
        let (last, first) = (end(b, q, turn(d, q), d), end(a, p, turn(p, d), [-d[0], -d[1]]));
        [a, b].into_iter().chain(last).chain(first.into_iter().rev()).collect()
    }).collect()
}

/// A path with both ends moved out by `e`.
fn stretched(pts: &[P2], e: f64) -> Vec<P2> {
    let stretch = |a: P2, b: P2| {
        let l = (b[0] - a[0]).hypot(b[1] - a[1]);
        [b[0] + (b[0] - a[0]) * e / l, b[1] + (b[1] - a[1]) * e / l]
    };
    let (mut p, n) = (pts.to_vec(), pts.len());
    p[0] = stretch(pts[1], pts[0]);
    p[n - 1] = stretch(pts[n - 2], pts[n - 1]);
    p
}

/// A simple outline with its sides moved out by `e`, good enough to tell what lies where.
fn offset(p: &[P2], e: f64) -> Vec<P2> {
    let mut p = p.to_vec();
    p.dedup();
    while p.len() > 1 && p[0] == p[p.len() - 1] {
        p.pop();
    }
    let (n, sign) = (p.len(), area(&p).signum());
    let dir = |i: usize| {
        let (a, b) = (p[i % n], p[(i + 1) % n]);
        let l = (b[0] - a[0]).hypot(b[1] - a[1]);
        [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
    };
    (0..n).map(|i| {
        let (a, b) = (dir(i + n - 1), dir(i));
        let k = sign * e / (1.0 + (a[0] * b[0] + a[1] * b[1]).max(-0.5));
        [p[i][0] + (a[1] + b[1]) * k, p[i][1] - (a[0] + b[0]) * k]
    }).collect()
}

/// Closest point on the true copper boundary of a layer.
fn nearest_edge(ops: &[Op], p: P2) -> Option<(f64, P2)> {
    let copper = |q: P2| copper(ops.iter().filter(|(poly, _)| inside(poly, q)).map(|o| &o.1));
    let mut edges: Vec<(f64, P2, P2, P2)> = vec![];
    for (poly, ..) in ops {
        for i in 0..poly.len() {
            let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let l2 = dx * dx + dy * dy;
            if l2 == 0.0 {
                continue;
            }
            let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
            let q = [a[0] + t * dx, a[1] + t * dy];
            let e = 1e-4 / l2.sqrt();
            // At a corner there is copper on neither side of the edge, or on both.
            let t = t.clamp((10.0 * e).min(0.5), 1.0 - (10.0 * e).min(0.5));
            edges.push(((q[0] - p[0]).hypot(q[1] - p[1]), q, [a[0] + t * dx, a[1] + t * dy], [-dy * e, dx * e]));
        }
    }
    edges.sort_by(|a, b| a.0.total_cmp(&b.0));
    // A real edge has copper on one side only.
    edges.into_iter().find(|(_, _, m, e)| copper([m[0] + e[0], m[1] + e[1]]) != copper([m[0] - e[0], m[1] - e[1]])).map(|(d, q, ..)| (d, q))
}

/// What 0 pF becomes, farad: as good as open, yet a number the solver can take.
const NOT_FITTED: f64 = 1e-18;

pub fn resolve_params(v: Option<&Value>) -> Result<Params, String> {
    let mut out = Params::new();
    let Some(v) = v else { return Ok(out) };
    let raw = v.as_object().ok_or("params must map names to numbers or expressions")?;
    if let Some(k) = raw.keys().find(|k| !expr::is_name(k)) {
        return Err(format!("params: \"{k}\" cannot be used in expressions; name it with letters, digits and _ only, not starting with a digit"));
    }
    let mut left: Vec<(&String, &Value)> = raw.iter().collect();
    let value = |v: &Value, p: &Params| match v {
        Value::Number(n) => Ok(n.as_f64().unwrap()),
        Value::String(s) => expr::eval(s, p),
        _ => Err("must be a number or expression".into()),
    };
    // Expressions may use each other in any order.
    while !left.is_empty() {
        let before = left.len();
        left.retain(|(k, v)| value(v, &out).map(|x| out.insert((*k).clone(), x)).is_err());
        if left.len() == before {
            // Any that fails even with the others known is wrong in itself.
            let waits = |e: &String| e.contains("unknown parameter");
            let mut full = out.clone();
            full.extend(left.iter().map(|(k, _)| ((*k).clone(), 1.0)));
            let wrong = left.iter().find_map(|(k, v)| {
                let e = value(v, &out).err().filter(|e| !waits(e)).or_else(|| value(v, &full).err().filter(waits))?;
                Some(format!("params.{k}: {e}"))
            });
            return Err(wrong.unwrap_or_else(|| format!("params: circular definition through {}; give one of them a number", left.iter().map(|l| l.0.as_str()).collect::<Vec<_>>().join(", "))));
        }
    }
    Ok(out)
}

fn shape(c: &Ctx, stack: &Stack, s: RawShape) -> Result<Vec<Shape>, String> {
    let outline = match (&s.path, &s.rect, &s.circle, &s.poly) {
        (Some(p), None, None, None) => {
            let mut pts = c.pts(p)?;
            pts.dedup_by(|a, b| (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-9);
            if pts.len() < 2 {
                return Err("path needs two or more distinct points".into());
            }
            Outline::Path { pts, width: c.size(s.width.as_ref().ok_or("path needs a width")?, "width")? }
        }
        (None, Some(r), None, None) => {
            let v = r.iter().map(|n| c.len(n)).collect::<Result<Vec<_>, _>>()?;
            let (x0, x1, y0, y1) = (v[0].min(v[2]), v[0].max(v[2]), v[1].min(v[3]), v[1].max(v[3]));
            if x1 - x0 < 1e-6 || y1 - y0 < 1e-6 {
                return Err("rect is [x0, y0, x1, y1] and must have area".into());
            }
            Outline::Poly(vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
        }
        (None, None, Some(k), None) => Outline::Poly(circle([c.len(&k[0])?, c.len(&k[1])?], c.size(&k[2], "radius")?)),
        (None, None, None, Some(p)) => {
            let pts = c.pts(p)?;
            if pts.len() < 3 || area(&pts).abs() < 1e-9 {
                return Err("poly needs three or more points and an area; list its corners in order, going around".into());
            }
            Outline::Poly(pts)
        }
        _ => return Err("give exactly one of path (with width), rect, circle, poly".into()),
    };
    if s.width.is_some() && s.path.is_none() {
        return Err("width only applies to path".into());
    }
    if s.clear.is_some() && !s.pour {
        return Err("clear only applies with \"pour\": true".into());
    }
    if s.pour && (s.cut || s.net.is_none()) {
        return Err("a pour needs a net and cannot be a cut".into());
    }
    let pour = if s.pour { Some(s.clear.as_ref().map_or(Ok(0.2), |v| c.size(v, "clear"))?) } else { None };
    let layers = match s.layer {
        OneOrMany::One(l) => vec![l],
        OneOrMany::Many(l) => l,
    };
    if layers.is_empty() {
        return Err("layer is an empty list; name at least one".into());
    }
    if let Some(l) = layers.iter().enumerate().find(|(i, l)| layers[..*i].contains(l)) {
        return Err(format!("layer lists \"{}\" twice", l.1));
    }
    layers.iter().map(|l| Ok(Shape { layer: stack.find(l)?, net: s.net.clone(), outline: outline.clone(), cut: s.cut, tie: s.tie, pour, number: 0 })).collect()
}

fn via(c: &Ctx, stack: &Stack, v: RawVia) -> Result<Vec<Via>, String> {
    let names = stack.copper_names();
    let end = |l: &Option<String>, d: &str| stack.find(l.as_deref().unwrap_or(d));
    let (a, b) = (end(&v.from, names[0])?, end(&v.to, names[names.len() - 1])?);
    if a == b {
        return Err("a via must join two different copper layers".into());
    }
    let drill = c.size(&v.drill, "drill")?;
    let pad = v.pad.as_ref().map_or(Ok(2.0 * drill), |p| c.size(p, "pad"))?;
    if pad <= drill {
        return Err("pad must be larger than drill".into());
    }
    let clear = v.clear.as_ref().map(|p| c.size(p, "clear")).transpose()?;
    let at = match (&v.at, &v.along, &v.pitch) {
        (Some(p), None, None) => vec![c.pt(p)?],
        (None, Some(line), Some(pitch)) => {
            let (line, pitch) = (c.pts(line)?, c.size(pitch, "pitch")?);
            if line.len() < 2 {
                return Err("along needs two or more points".into());
            }
            // Even spacing on each leg, no wider than pitch, corners shared.
            let mut pts = vec![line[0]];
            for w in line.windows(2) {
                let (dx, dy) = (w[1][0] - w[0][0], w[1][1] - w[0][1]);
                let n = (dx.hypot(dy) / pitch - 1e-9).ceil().max(1.0);
                let step = dx.hypot(dy) / n;
                if step < drill {
                    let unit = Unit::of(c.scale);
                    return Err(format!("the holes overlap: they are {} apart and {} wide; make pitch larger than drill, by {} or more", unit.len(step), unit.len(drill), unit.len(0.2)));
                }
                if pts.len() as f64 + n > 10_000.0 {
                    return Err("too many vias; check pitch".into());
                }
                pts.extend((1..=n as usize).map(|i| [w[0][0] + dx * i as f64 / n, w[0][1] + dy * i as f64 / n]));
            }
            pts
        }
        _ => return Err("give at (one via), or along and pitch (a row)".into()),
    };
    Ok(at.into_iter().map(|at| Via { at, span: (a.min(b), a.max(b)), drill, pad, clear, net: v.net.clone(), tie: v.tie }).collect())
}

impl Shape {
    fn contains(&self, p: P2) -> bool {
        inside(&self.outline.polygon(), p)
    }
}

impl Outline {
    pub fn polygon(&self) -> Vec<P2> {
        match self {
            Outline::Poly(p) => p.clone(),
            Outline::Path { pts, width } => strip(pts, width / 2.0),
        }
    }

    /// Polygons whose union covers everything within `c` of the shape.
    fn grown(&self, c: f64) -> Vec<Vec<P2>> {
        match self {
            Outline::Path { pts, width } => {
                let mut out = vec![strip(&stretched(pts, c), width / 2.0 + c)];
                // Where a path turns back, its bevelled corner hardly moves out, so each leg goes on beyond it.
                let (mut from, n) = (0, pts.len());
                let dir = |i: usize| {
                    let (a, b) = (pts[i], pts[i + 1]);
                    let l = (b[0] - a[0]).hypot(b[1] - a[1]);
                    [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
                };
                let mut legs = vec![];
                for i in 1..n.saturating_sub(1) {
                    let (a, b) = (dir(i - 1), dir(i));
                    let half = (0.5 * (1.0 + a[0] * b[0] + a[1] * b[1])).max(0.0).sqrt();
                    if half < 0.5 {
                        legs.push((from, i, c + half * width / 2.0));
                        from = i;
                    }
                }
                if !legs.is_empty() {
                    legs.push((from, n - 1, c + width / 4.0));
                }
                out.extend(legs.into_iter().map(|(a, b, by)| strip(&stretched(&pts[a..=b], by), width / 2.0 + c)));
                // The inner corner of a bend reaches past a leg that is shorter than that, so go around the outline.
                let inner = |i: usize| if i == 0 || i + 1 >= n { 0.0 } else {
                    let (a, b) = (dir(i - 1), dir(i));
                    let (cos, sin) = (a[0] * b[0] + a[1] * b[1], a[0] * b[1] - a[1] * b[0]);
                    if cos < -0.5 { 0.0 } else { width / 2.0 * sin.abs() / (1.0 + cos) }
                };
                if (1..n).any(|i| (pts[i][0] - pts[i - 1][0]).hypot(pts[i][1] - pts[i - 1][1]) < inner(i - 1) + inner(i)) {
                    let p = self.polygon();
                    let sides = (0..p.len()).map(|i| [p[i], p[(i + 1) % p.len()]]).filter(|s| s[0] != s[1]);
                    out.extend(sides.map(|s| strip(&stretched(&s, c), c)));
                }
                out
            }
            // The outline moved out, side by side, with sides that meet at a point: a round pad would
            // else get a hole with teeth. Corners sharper than square keep square ends.
            Outline::Poly(p) => {
                let mut p = p.clone();
                p.dedup_by(|a, b| a == b);
                while p.len() > 1 && p[0] == p[p.len() - 1] {
                    p.pop();
                }
                let (n, sign) = (p.len(), area(&p).signum());
                let to = |a: P2, d: P2, l: f64| [a[0] + d[0] * l, a[1] + d[1] * l];
                let dir = |i: usize| {
                    let (a, b) = (p[i % n], p[(i + 1) % n]);
                    let l = (b[0] - a[0]).hypot(b[1] - a[1]);
                    [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
                };
                let mut out = vec![p.clone()];
                for i in 0..n {
                    let d = dir(i);
                    let up = [d[1] * sign, -d[0] * sign];
                    // Outer, middle and inner end of the strip at a corner, shared with side `o`.
                    let end = |at: P2, o: P2, turn: f64, on: P2| {
                        let (cos, side) = (d[0] * o[0] + d[1] * o[1], to(at, up, c));
                        if turn * sign <= 0.0 {
                            [side, at, to(at, up, -c)]
                        } else if cos > -0.01 {
                            let m = [up[0] + o[1] * sign, up[1] - o[0] * sign];
                            [to(at, m, c / (1.0 + cos)), at, to(at, up, -c)]
                        } else {
                            [side, at, to(at, up, -c)].map(|x| to(x, on, c))
                        }
                    };
                    let (before, after) = (dir(i + n - 1), dir(i + 1));
                    let turn = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
                    let (a, b) = (p[i], p[(i + 1) % n]);
                    let ([s0, s1, s2], [e0, e1, e2]) = (end(a, before, turn(before, d), [-d[0], -d[1]]), end(b, after, turn(d, after), d));
                    out.push(vec![s2, e2, e1, e0, s0, s1]);
                }
                out
            }
        }
    }
}

/// Outline of a constant-width path with square ends and mitred corners.
fn strip(pts: &[P2], h: f64) -> Vec<P2> {
    let normal = |a: P2, b: P2| {
        let l = (b[0] - a[0]).hypot(b[1] - a[1]);
        [-(b[1] - a[1]) / l, (b[0] - a[0]) / l]
    };
    let n = pts.len();
    let (mut left, mut right) = (vec![], vec![]);
    for i in 0..n {
        let n1 = normal(pts[i.saturating_sub(1)], pts[i.max(1)]);
        let n2 = normal(pts[i.min(n - 2)], pts[(i + 1).min(n - 1)]);
        let m = [n1[0] + n2[0], n1[1] + n2[1]];
        let k = m[0] * m[0] + m[1] * m[1];
        // Mitre up to 120 degrees of turn, bevel beyond.
        let offsets: &[P2] = if k > 1.0 { &[[2.0 * m[0] / k, 2.0 * m[1] / k]] } else { &[n1, n2] };
        for o in offsets {
            left.push([pts[i][0] + h * o[0], pts[i][1] + h * o[1]]);
            right.push([pts[i][0] - h * o[0], pts[i][1] - h * o[1]]);
        }
    }
    right.reverse();
    left.extend(right);
    left
}

/// Regular polygon with the area of the circle.
pub fn circle(c: P2, r: f64) -> Vec<P2> {
    const N: usize = 16;
    let a = 2.0 * std::f64::consts::PI / N as f64;
    let r = r * (a / a.sin()).sqrt();
    (0..N).map(|i| [c[0] + r * ((i as f64 + 0.5) * a).cos(), c[1] + r * ((i as f64 + 0.5) * a).sin()]).collect()
}

pub fn area(p: &[P2]) -> f64 {
    (0..p.len()).map(|i| { let q = p[(i + 1) % p.len()]; p[i][0] * q[1] - q[0] * p[i][1] }).sum::<f64>() / 2.0
}

/// Non-zero winding test.
pub fn inside(poly: &[P2], p: P2) -> bool {
    let mut w = 0;
    for i in 0..poly.len() {
        let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
        let side = (b[0] - a[0]) * (p[1] - a[1]) - (p[0] - a[0]) * (b[1] - a[1]);
        if a[1] <= p[1] && b[1] > p[1] && side > 0.0 {
            w += 1;
        } else if a[1] > p[1] && b[1] <= p[1] && side < 0.0 {
            w -= 1;
        }
    }
    w != 0
}

/// The lowest and highest coordinates of an area.
fn extent(a: &[Vec<P2>]) -> [P2; 2] {
    a.iter().flatten().fold([[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]], |[lo, hi], p| [[lo[0].min(p[0]), lo[1].min(p[1])], [hi[0].max(p[0]), hi[1].max(p[1])]])
}

/// Are two extents more than a gap apart?
fn apart(a: [P2; 2], b: [P2; 2], gap: f64) -> bool {
    (0..2).any(|i| a[1][i] + gap < b[0][i] || b[1][i] + gap < a[0][i])
}

/// Do two areas share any ground? Each is a set of outlines, holes included.
fn overlap(a: &[Vec<P2>], b: &[Vec<P2>]) -> bool {
    if apart(extent(a), extent(b), 0.0) {
        return false;
    }
    let side = |p: P2, q: P2, r: P2| (q[0] - p[0]) * (r[1] - p[1]) - (r[0] - p[0]) * (q[1] - p[1]);
    let within = |area: &[Vec<P2>], p: P2| area.iter().filter(|l| inside(l, p)).count() % 2 == 1;
    let eb: Vec<(P2, P2)> = edges(b).collect();
    edges(a).any(|(p, q)| eb.iter().any(|&(r, s)| side(p, q, r) * side(p, q, s) < 0.0 && side(r, s, p) * side(r, s, q) < 0.0))
        || a.iter().any(|l| within(b, l[0]))
        || b.iter().any(|l| within(a, l[0]))
}

/// Whether an outline crosses itself, as when its corners are listed out of order.
fn crosses(p: &[P2]) -> bool {
    let side = |p: P2, q: P2, r: P2| (q[0] - p[0]) * (r[1] - p[1]) - (r[0] - p[0]) * (q[1] - p[1]);
    let e: Vec<(P2, P2)> = (0..p.len()).map(|i| (p[i], p[(i + 1) % p.len()])).collect();
    e.iter().enumerate().any(|(i, &(p, q))| e[i + 1..].iter().any(|&(r, s)| side(p, q, r) * side(p, q, s) < 0.0 && side(r, s, p) * side(r, s, q) < 0.0))
}

fn edges(area: &[Vec<P2>]) -> impl Iterator<Item = (P2, P2)> {
    area.iter().flat_map(|l| (0..l.len()).map(move |i| (l[i], l[(i + 1) % l.len()])))
}

fn touch(a: &[Vec<P2>], b: &[Vec<P2>]) -> bool {
    overlap(a, b) || spacing(a, b) < 1e-4
}

/// How wide the copper bridging a gap from a[0] to a[1] may be next to another such gap, given that
/// a bridge is at most twice as wide as long.
pub fn room(a: [P2; 2], b: [P2; 2]) -> f64 {
    let len = |s: [P2; 2]| (s[1][0] - s[0][0]).hypot(s[1][1] - s[0][1]);
    let wide = |s: [P2; 2]| vec![strip(&s, len(s))];
    let thin = |s: [P2; 2]| vec![strip(&s, 1e-6)];
    if len(a).min(len(b)) < 1e-6 || !touch(&wide(a), &wide(b)) {
        f64::INFINITY
    } else if touch(&thin(a), &thin(b)) {
        0.0
    } else {
        0.8 * spacing(&thin(a), &thin(b))
    }
}

/// Distance from a point to the outline of a shape.
pub fn edge_distance(poly: &[P2], p: P2) -> f64 {
    spacing(&[poly.to_vec()], &[vec![p]])
}

/// Smallest distance between two areas that do not overlap.
fn spacing(a: &[Vec<P2>], b: &[Vec<P2>]) -> f64 {
    let near = |p: P2, area: &[Vec<P2>]| {
        edges(area)
            .map(|(u, v)| {
                let (dx, dy) = (v[0] - u[0], v[1] - u[1]);
                let l2 = dx * dx + dy * dy;
                let t = if l2 > 0.0 { (((p[0] - u[0]) * dx + (p[1] - u[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
                (p[0] - u[0] - t * dx).hypot(p[1] - u[1] - t * dy)
            })
            .fold(f64::INFINITY, f64::min)
    };
    a.iter().flatten().map(|p| near(*p, b)).chain(b.iter().flatten().map(|p| near(*p, a))).fold(f64::INFINITY, f64::min)
}

pub fn check(path: &str, as_json: bool) -> Result<String, String> {
    let given = read(path)?;
    // Or arguments for a tool, with the design inside.
    let mut call = if given.get("copper").is_none() && given.get("design").is_some() { given } else { json!({"design": given}) };
    crate::tools::settle_stackup(&mut call, path)?;
    let from = crate::tools::stackup_file(&call);
    let v = crate::tools::bare(&call["design"])?;
    let d = Design::parse(&v)?;
    if as_json && !d.made.is_empty() {
        return Err("--json gives the copper as drawn; take widen out first".into());
    }
    let (errors, warnings) = d.problems();
    if !errors.is_empty() {
        return Err(errors.join("\n"));
    }
    let coppers: Vec<usize> = (0..d.stack.0.len()).filter(|i| matches!(d.stack.0[*i], crate::stack::Layer::Copper { .. })).collect();
    let names = d.stack.copper_names();
    if as_json {
        let layers: Vec<Value> = coppers
            .iter()
            .zip(&names)
            .map(|(&i, n)| {
                let shapes: Vec<Value> = d.shapes.iter().filter(|s| s.layer == i).map(|s| match &s.outline {
                    Outline::Path { pts, width } if !s.cut => json!({"net": s.net, "path": pts, "width": width}),
                    Outline::Path { .. } => json!({"poly": s.outline.polygon(), "cut": true}),
                    Outline::Poly(p) => json!({"net": s.net, "poly": p, "pour": s.pour, "cut": s.cut}),
                }).collect();
                json!({"name": n, "plane": d.stack.is_plane(i), "shapes": shapes})
            })
            .collect();
        let pos = |i: usize| coppers.iter().position(|c| *c == i);
        let vias: Vec<Value> = d.vias.iter().map(|v| json!({"at": v.at, "drill": v.drill, "pad": v.pad, "net": v.net, "from": pos(v.span.0), "to": pos(v.span.1)})).collect();
        let parts: Vec<Value> = d.parts.iter().map(|p| json!({"name": p.name, "from": p.from, "to": p.to, "layer": pos(p.layer)})).collect();
        return Ok(json!({"layers": layers, "vias": vias, "parts": parts}).to_string());
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in d.shapes.iter().flat_map(|s| s.outline.polygon()) {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let mut out = format!("ok: {} copper layers, {} shapes over {} x {}, {} vias, {} ports, {} parts", names.len(), d.shapes.len(), d.unit.bare((hi[0] - lo[0]).max(0.0)), d.unit.len((hi[1] - lo[1]).max(0.0)), d.vias.len(), d.ports.len(), d.parts.len());
    if let Some(f) = from {
        out += &format!("\nstackup from {f}");
    }
    // What would stop a simulation is a mistake too, and only shows when it is prepared.
    let more = crate::tools::prepare(&call)?;
    if !more.is_empty() {
        out += &format!("\nsimulation: {more}");
    }
    for w in warnings.iter().filter(|w| !more.contains(*w)) {
        out += &format!("\nwarning: {w}");
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base() -> Value {
        json!({"params": {"w": 1.0, "L": "w*20"},
            "stackup": [{"copper":"top"},{"er":4.3,"h":0.2},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","net":"RF","path":[[0,0],["L",0],["L",10]],"width":"w"},
                       {"layer":"top","net":"GND","pour":true,"clear":0.3,"rect":[-5,-5,30,15]}],
            "vias": [{"along":[[0,3],[10,3]],"pitch":2,"drill":0.3,"net":"GND"}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})
    }

    /// The clearance round a pad was once a box for each side, whose corners stuck out like teeth.
    #[test]
    fn clearances_have_no_teeth() {
        for (r, c) in [(0.3, 0.12), (0.1, 0.5)] {
            let grown = Outline::Poly(circle([1.0, 2.0], r)).grown(c);
            for i in 0..720 {
                let (y, x) = (i as f64 * std::f64::consts::PI / 360.0).sin_cos();
                let at = |k: f64| grown.iter().any(|g| inside(g, [1.0 + k * (r + c) * x, 2.0 + k * (r + c) * y]));
                assert!(at(0.97) && !at(1.03), "{i} of 720");
            }
        }
    }

    #[test]
    fn plane_is_on_ground_however_it_is_spelled() {
        let net = |d: &Value| match &Design::parse(d).unwrap().stack.0[2] { Layer::Copper { net, .. } => net.clone(), _ => panic!() };
        let mut d = base();
        assert_eq!(net(&d), "GND");
        d["vias"][0]["net"] = json!("gnd");
        assert_eq!(net(&d), "GND", "both in use: not ours to decide");
        d["copper"][1]["net"] = json!("gnd");
        assert_eq!(net(&d), "gnd");
        d["stackup"][2]["net"] = json!("GND");
        assert_eq!(net(&d), "GND", "said so");
    }

    fn on(d: &Design, p: P2) -> bool {
        copper(d.layer_ops(0).iter().filter(|(poly, _)| inside(poly, p)).map(|o| &o.1))
    }

    #[test]
    fn resolves_geometry_and_pour_clearance() {
        let d = Design::parse(&base()).unwrap();
        assert!(d.problems().0.is_empty(), "{:?}", d.problems().0);
        assert_eq!(d.vias.len(), 6);
        for (p, want) in [([10.0, 0.0], true), ([10.0, 0.7], false), ([10.0, 0.9], true), ([20.4, -0.4], true), ([20.7, -0.7], false), ([-0.2, 0.0], false), ([-0.4, 0.0], true), ([-6.0, 0.0], false)] {
            assert_eq!(on(&d, p), want, "{p:?}");
        }
    }

    /// Clearance around a net is cut from the pours that must keep off it, and from no other.
    #[test]
    fn a_pour_leaves_other_pours_alone() {
        for flip in [false, true] {
            let mut v = base();
            let mut c = vec![json!({"layer":"top","net":"VCC","pour":true,"rect":[5,-5,15,5]}), json!({"layer":"top","net":"GND","pour":true,"rect":[10,-5,30,5]}), json!({"layer":"top","net":"VCC","pour":true,"rect":[0,-5,5,5]})];
            if flip {
                c.reverse();
            }
            c.push(json!({"layer":"top","net":"VCC","path":[[0,0],[8,0]],"width":1}));
            v["copper"] = json!(c);
            v["vias"] = json!([{"at":[7,3],"drill":0.3,"net":"VCC"},{"at":[20,3],"drill":0.3,"net":"GND"}]);
            let d = Design::parse(&v).unwrap();
            for (p, want) in [([4.0, 0.7], true), ([7.5, 3.0], true), ([20.5, 3.0], true), ([5.0, 2.0], true), ([20.0, 0.0], true)] {
                assert_eq!(on(&d, p), want, "{p:?} {flip}");
            }
            // Between the two nets there is a gap, wherever it lies.
            assert!((0..200).any(|i| !on(&d, [8.0 + 0.05 * i as f64, -3.0])));
        }
    }

    #[test]
    fn shorts_are_found() {
        let short = |copper: Value, vias: Value, parts: Value| {
            let mut v = base();
            v["copper"] = json!([{"layer":"top","net":"RF","path":[[0,0],[20,0]],"width":1.0}]);
            v["copper"].as_array_mut().unwrap().extend(copper.as_array().unwrap().iter().cloned());
            v["vias"] = vias;
            v["parts"] = parts;
            Design::parse(&v).unwrap().problems().0
        };
        let via = |y: f64, net: &str| json!({"at":[10,y],"drill":0.3,"pad":0.6,"net":net});
        let bad = |e: Vec<String>, part: &str| assert!(e.iter().any(|e| e.contains(part)), "{part}: {e:?}");
        bad(short(json!([]), json!([via(0.7, "GND")]), json!([])), "short: via");
        bad(short(json!([]), json!([via(0.7, "RF"), via(1.1, "GND")]), json!([])), "touches via");
        bad(short(json!([{"layer":"top","rect":[9,0.3,10,2]},{"layer":"top","net":"GND","rect":[8,1.8,11,3]}]), json!([]), json!([])), "joins GND and RF");
        assert!(short(json!([{"layer":"top","rect":[9,0.3,10,2]}]), json!([via(1.0, "RF"), via(3.0, "GND")]), json!([])).is_empty());
        let gap = json!([{"layer":"top","net":"A","rect":[0,3,1,8]},{"layer":"top","net":"B","rect":[2,3,3,8]}]);
        let part = |y: f64| json!({"layer":"top","from":[1,y],"to":[2,y],"c_pf":0.0});
        bad(short(gap.clone(), json!([]), json!([part(4.0), part(4.05)])), "on top of each other");
        // 0 pF is a part that is not fitted.
        assert!(short(gap, json!([]), json!([part(4.0)])).is_empty());
    }

    fn copper_area(d: &Design) -> f64 {
        crate::mesh::outline_to(&d.layer_ops(0), &[], 1e-4).unwrap().iter().map(|l| area(l)).sum()
    }

    /// A tee, a bend, a pad, shapes that only touch, a slot and a coplanar pour: moved edges must lie
    /// where one would draw them by hand.
    #[test]
    fn moved_edges_are_where_a_hand_puts_them() {
        let draw = |by: f64, widen: f64| {
            let e = by / 2.0;
            json!({"widen": widen, "stackup": [{"copper":"top"},{"er":4.3,"h":0.2},{"copper":"gnd","plane":true}],
                "copper": [{"layer":"top","net":"RF","path":[[-e,0],[10,0],[10,5.0 + e]],"width":0.4 + by},
                    // As drawn it ends just where the next begins. By hand one has to see to it that they still meet.
                    {"layer":"top","net":"RF","path":[[5,0],[5,if by == 0.0 { 3.0 } else { 3.5 }]],"width":0.3 + by},
                    {"layer":"top","net":"RF","rect":[4.0 - e,3.0 - e,6.0 + e,5.0 + e]},
                    {"layer":"top","cut":true,"rect":[4.5 + e,4.0 + e,5.5 - e,4.5 - e]},
                    {"layer":"top","net":"GND","rect":[-e,-2.0 - e,8.0 + e,-0.5 + e]}],
                "vias": [{"at":[2,-1],"drill":0.3,"net":"GND"}],
                "ports": [{"id":1,"at":[-e,0],"layer":"top","ref":"gnd"},{"id":2,"at":[10,5.0 + e],"layer":"top","ref":"gnd"}]})
        };
        for by in [0.05, 0.01, -0.01, -0.05] {
            let (hand, made) = (Design::parse(&draw(by, 0.0)).unwrap(), Design::parse(&draw(0.0, by)).unwrap());
            assert!(made.problems().0.is_empty(), "{:?}", made.problems().0);
            assert!((copper_area(&hand) - copper_area(&made)).abs() < 1e-4, "{by}: {} {}", copper_area(&hand), copper_area(&made));
            for (a, b) in hand.ports.iter().zip(&made.ports) {
                assert!((a.at[0] - b.at[0]).hypot(a.at[1] - b.at[1]) < 2e-4, "{by}: {:?} {:?}", a.at, b.at);
            }
            // The gap to the coplanar ground is 0.3 as drawn, and closes from both sides.
            let gap = (0..4500).filter(|i| !on(&made, [3.0, -0.6 + 1e-4 * *i as f64 + 5e-5])).filter(|i| -0.6 + 1e-4 * *i as f64 <= 0.0).count() as f64 * 1e-4;
            assert!((gap - (0.3 - by)).abs() < 3e-4, "{by}: gap {gap}");
        }
        let same = Design::parse(&draw(0.0, 0.0)).unwrap();
        assert!(same.made.is_empty() && same.ports[0].at == [0.0, 0.0]);
    }

    /// Pours keep their gaps, planes their holes, and a gap that closes is an error with its place.
    #[test]
    fn moved_edges_change_gaps_and_holes() {
        let mut v = base();
        v["vias"].as_array_mut().unwrap().push(json!({"at":[20,5],"drill":0.3,"net":"RF"}));
        v["widen"] = json!(0.1);
        let d = Design::parse(&v).unwrap();
        // Width 1 and a gap of 0.3: the edge is now at 0.55 and the pour starts at 0.75.
        for (y, want) in [(0.54, true), (0.56, false), (0.74, false), (0.76, true)] {
            assert_eq!(on(&d, [10.0, -y]), want, "{y}");
        }
        let hole = |v: &Via| v.pad / 2.0 + v.clear.unwrap();
        assert!((hole(d.vias.last().unwrap()) - (0.3 + 0.2 - 0.05)).abs() < 1e-9 && d.vias[0].drill == 0.3);
        let fails = |by: f64, copper: Value, want: &str| {
            let mut v = base();
            (v["copper"], v["vias"], v["widen"]) = (copper, json!([]), json!(by));
            let e = Design::parse(&v).map(|d| d.problems().0.join("; ")).unwrap_or_else(|e| e);
            if want.is_empty() { assert_eq!(e, "") } else { assert!(e.contains(want), "{want}: {e}") }
        };
        let two = |net: &str| json!([{"layer":"top","net":"RF","path":[[0,0],[20,0]],"width":1.0}, {"layer":"top","net":net,"rect":[0,0.55,20,2]}]);
        fails(0.04, two("X"), "");
        fails(0.06, two("X"), "closes near");
        fails(0.06, two("RF"), "0.06 mm wider than drawn, a gap beside copper[0] closes near");
        fails(-1.0, two("X"), "copper[0], 1 mm wide, is etched away");
        fails(0.3, base()["copper"].clone(), "closes near");
        fails(0.05, base()["copper"].clone(), "");
    }

    #[test]
    fn pad_inside_a_cut_is_not_a_short() {
        let mut v = base();
        v["copper"] = json!([{"layer":"top","net":"GND","rect":[-3,-3,3,3]}, {"layer":"top","cut":true,"circle":[0,0,1]}, {"layer":"top","net":"RF","circle":[0,0,0.5]}]);
        v["vias"] = json!([{"at":[0,0],"drill":0.3,"net":"RF"}]);
        v["ports"] = json!([]);
        assert_eq!(Design::parse(&v).unwrap().problems().0, Vec::<String>::new());
        v["copper"][2]["circle"][2] = json!(1.2);
        assert!(Design::parse(&v).unwrap().problems().0[0].starts_with("short"));
    }

    #[test]
    fn units_and_errors() {
        let mut v = base();
        v["units"] = "mil".into();
        let d = Design::parse(&v).unwrap();
        assert!(matches!(&d.shapes[0].outline, Outline::Path { width, .. } if (width - 0.0254).abs() < 1e-12));
        let fails = |path: &str, val: Value, want: &str| {
            let mut v = base();
            *v.pointer_mut(path).unwrap() = val;
            let e = Design::parse(&v).map(|d| d.problems().0.join("; ")).unwrap_or_else(|e| e);
            assert!(e.contains(want), "{e}");
        };
        fails("/copper/0/width", json!("q"), "copper[0]: in expression \"q\": unknown parameter");
        fails("/copper/0/layer", json!("tpo"), "stackup has: top, gnd");
        fails("/ports/0/at", json!([0, 0.75]), "nearest edge on top is 0.");
        fails("/copper/1", json!({"layer":"top","net":"X","rect":[5,-2,6,2]}), "short: copper[0] (RF) touches copper[1] (X)");
        let mut w = base();
        w["units"] = "mil".into();
        w["ports"][0]["at"] = json!([-100, 0]);
        let e = Design::parse(&w).unwrap().problems().0.join("; ");
        assert!(e.contains("port 1 at (-100, 0) must sit") && e.contains(" is 95 mil away at (-5, 0)"), "{e}");
        // An entry on two layers still counts once.
        fails("/copper", json!([{"layer":["top","gnd"],"net":"A","rect":[0,0,5,5]}, {"layer":"top","net":"B","rect":[4,0,9,5]}]), "short: copper[0] (A) touches copper[1] (B)");
        fails("/copper/1", json!({"layer":"top","net":"X","rect":[5,0.5,6,2]}), "short: copper[0] (RF) touches copper[1] (X)");
        fails("/vias/0", json!({"at":[5,0],"drill":0.3,"net":"GND"}), "short: via at (5, 0)");
        fails("/params/L", json!("L2"), "params.L");
        fails("/params", json!({"w": "L/2", "L": "w*2"}), "circular definition through L, w");
        fails("/params", json!({"w": "L/2", "L": "q*2"}), "params.L: in expression \"q*2\": unknown parameter");
        fails("/params", json!({"w": 1, "L": 20, "w-1": 2}), "\"w-1\" cannot be used");
        fails("/ports/0/id", json!("1"), "ports[0]: id: got string \"1\", expected a whole number");
        fails("/ports/0/at", json!("0,0"), "at: got string \"0,0\", expected [x, y]");
        fails("/vias/0/pitch", json!(0.2), "the holes overlap");
        fails("/vias", json!([{"at":[5,3],"drill":0.3,"net":"GND"},{"at":[5,3],"drill":0.3,"net":"GND"}]), "two vias at (5, 3)");
        fails("/vias", json!([{"at":[5,3],"drill":0.3,"net":"GND"},{"at":[5.2,3],"drill":0.3,"net":"GND"}]), "overlap; move them 0.5 mm apart");
        fails("/ports", json!([{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[0,0],"layer":"top","ref":"gnd"}]), "ports 1 and 2 are at the same place");
        fails("/copper/1/net", json!("RF"), "A pour on the same net (RF) covers the end");
        let with = |k: &str, x: Value| {
            let mut v = base();
            v[k] = x;
            Design::parse(&v).map(|d| d.problems().1.join("; ")).unwrap_or_else(|e| e)
        };
        let has = |e: String, want: &str| assert!(e.contains(want), "{want}: {e}");
        has(with("foo", json!(1)), "sweep, goals, pairs");
        has(with("sweep", json!({"from_ghz":1000,"to_ghz":3000})), "limit of 200 GHz");
        has(with("sweep", json!({"from_ghz":3,"to_ghz":1})), "must not be above");
        let part = |k: &str, x: Value| json!([{"layer":"top","from":[5,0.5],"to":[5,0.8],k:x}]);
        has(with("parts", part("l_nh", json!("2.7nH"))), "parts[0]: l_nh: in expression");
        has(with("parts", part("l_nh", json!(2.7e-9))), "l_nh is 2.7e-9 nH");
        has(with("parts", json!([{"layer":"top","from":[5,0.5],"to":[5,0.8],"r":50,"q":20}])), "q applies to l_nh and c_pf only");
        has(with("stackup", json!([{"copper":"top","t":1.4},{"er":4.3,"h":200},{"copper":"gnd","plane":true}])), "1.4 mm thick; 1 oz copper is 0.035 mm, so check t and units; stackup[1] is 200 mm thick");
        has(with("stackup", json!([{"copper":"top"},{"er":4.3,"h":0.02},{"copper":"gnd","plane":true}])), "more than the 0.02 mm dielectric");
    }

    /// Tips and valleys sharper than a right angle move as a whole. Needles of a few um once stayed
    /// behind there, on which a mesh came out so different that a coupler was 1.7 dB off.
    #[test]
    fn sharp_corners_move_whole() {
        // A saw of 71 degrees, and one of 11, whose tips are cut off square.
        for (deep, tip) in [(0.765, 1), (5.4, 2)] {
            // Wider copper would close the ends of the narrow gaps.
            for by in [-0.05, -0.006, 0.006, 0.05].into_iter().filter(|by| tip == 1 || *by < 0.0) {
                let mut saw: Vec<P2> = (0..9).map(|i| [0.54 * i as f64, if i % 2 == 0 { 0.0 } else { -deep }]).collect();
                saw.extend([[4.32, 3.0], [0.0, 3.0]]);
                let d = Design::parse(&json!({"widen": by, "stackup": [{"copper":"top"},{"er":3.66,"h":0.5},{"copper":"gnd","plane":true}],
                    "copper": [{"layer":"top","poly":saw}], "ports": [{"id":1,"at":[0,1.5],"layer":"top","ref":"gnd"}]})).unwrap();
                let now = &d.made.values().next().unwrap()[0].0;
                let (e, side) = (by / 2.0, (0.54f64 * 0.54 + deep * deep).sqrt());
                // Where each corner of the drawn saw should be: along the bisector, up to where it is cut.
                let far = if tip == 1 { e * side / 0.54 } else { e };
                for c in &saw[1..8] {
                    let want = c[1] - far.abs() * e.signum();
                    let near: Vec<&P2> = now.iter().filter(|p| (p[0] - c[0]).abs() < 0.1).collect();
                    assert!(near.len() <= tip && !near.is_empty(), "{deep} {by} {c:?}: {near:?}");
                    if near.len() == 2 || tip == 1 {
                        assert!(near.iter().all(|p| (p[1] - want).abs() < 2e-3), "{deep} {by} {c:?}: {near:?}, not {want}");
                    }
                }
            }
        }
    }
}
