//! Board stackup: ordered copper and dielectric layers, top to bottom. Lengths in mm.
use crate::materials::{COPPER_SIGMA, Dielectric};
use serde::Deserialize;
use serde_json::Value;

#[derive(Clone, Debug, PartialEq)]
pub enum Layer {
    Copper { name: String, t: f64, plane: bool, net: String, rough_um: f64, sigma: f64 },
    Diel { mat: Dielectric, h: f64, mask: bool },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Stack(pub Vec<Layer>);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Raw {
    copper: Option<String>,
    t: Option<f64>,
    #[serde(default)]
    plane: bool,
    net: Option<String>,
    rough_um: Option<f64>,
    sigma: Option<f64>,
    er: Option<f64>,
    h: Option<f64>,
    tand: Option<f64>,
    at_ghz: Option<f64>,
    #[serde(default)]
    mask: bool,
}

fn within(v: f64, what: &str, (from, to): (f64, f64), is: &str, i: usize) -> Result<f64, String> {
    if (from..=to).contains(&v) { Ok(v) } else { Err(format!("stackup[{i}].{what} is {v}, but must be {from} to {to}: {is}")) }
}

fn thickness(v: f64, what: &str, i: usize) -> Result<f64, String> {
    if v > 0.0 && !(1e-5..=crate::design::FAR).contains(&v) { Err(format!("stackup[{i}].{what} is {v:.3e} mm; check it and units")) } else if v > 0.0 { Ok(v) } else { Err(format!("stackup[{i}].{what} must be a positive number")) }
}

impl Stack {
    /// `scale` converts the design's units to mm.
    pub fn parse(v: &Value, scale: f64) -> Result<Self, String> {
        let items = v.as_array().ok_or("stackup must be an array of layers, top to bottom")?;
        let mut out: Vec<Layer> = vec![];
        for (i, item) in items.iter().enumerate() {
            let r: Raw = crate::args::read(item).map_err(|e| format!("stackup[{i}]: {e}{}", if e.contains("got string") && e.contains("a number") { "; expressions over params are for coordinates and sizes outside the stackup" } else { "" }))?;
            out.push(match (r.copper, r.er) {
                (Some(name), None) => {
                    if r.h.is_some() || r.tand.is_some() || r.mask {
                        return Err(format!("stackup[{i}]: a copper layer takes t, plane, net, rough_um and sigma only"));
                    }
                    if out.iter().any(|l| matches!(l, Layer::Copper { name: n, .. } if *n == name)) {
                        return Err(format!("stackup[{i}]: copper name \"{name}\" is used twice"));
                    }
                    if matches!(out.last(), Some(Layer::Copper { .. })) {
                        return Err(format!("stackup[{i}]: two copper layers need a dielectric between them"));
                    }
                    let rough_um = r.rough_um.unwrap_or(0.0);
                    if !(0.0..=50.0).contains(&rough_um) {
                        return Err(format!("stackup[{i}].rough_um must be 0 to 50 (RMS, micrometres)"));
                    }
                    Layer::Copper {
                        name,
                        t: thickness(r.t.map_or(0.035, |t| t * scale), "t", i)?,
                        plane: r.plane,
                        net: r.net.unwrap_or_else(|| "GND".into()),
                        rough_um,
                        sigma: within(r.sigma.unwrap_or(COPPER_SIGMA), "sigma", (1e3, 1e20), "in S/m; copper has 5.8e7", i)?,
                    }
                }
                (None, Some(er)) => {
                    if r.t.is_some() || r.plane || r.net.is_some() || r.rough_um.is_some() || r.sigma.is_some() {
                        return Err(format!("stackup[{i}]: a dielectric takes er, h, tand, at_ghz and mask only (thickness is h)"));
                    }
                    let h = r.h.ok_or(format!("stackup[{i}]: dielectric needs a thickness h"))?;
                    let tand = r.tand.unwrap_or(0.0);
                    if !(1.0..=1000.0).contains(&er) || !(0.0..1.0).contains(&tand) {
                        return Err(format!("stackup[{i}]: need 1 <= er <= 1000 and 0 <= tand < 1"));
                    }
                    let mat = Dielectric { er, tand, at_ghz: within(r.at_ghz.unwrap_or(1.0), "at_ghz", (1e-6, 200.0), "the frequency in GHz that er and tand are given for", i)? };
                    Layer::Diel { mat, h: thickness(h * scale, "h", i)?, mask: r.mask }
                }
                _ => return Err(format!("stackup[{i}]: give either copper (a layer name) or er (a dielectric)")),
            });
        }
        let s = Self(out);
        if let Some(i) = s.0.iter().enumerate().position(|(i, l)| matches!(l, Layer::Diel { mask: true, .. }) && i != 0 && i + 1 != s.0.len()) {
            return Err(format!("stackup[{i}]: solder mask must be the first or last layer; the list runs from top to bottom, so top mask comes before the top copper"));
        }
        if s.copper_names().is_empty() {
            return Err("stackup needs at least one copper layer, e.g. {\"copper\":\"top\"}".into());
        }
        Ok(s)
    }

    /// Thicknesses that look typed in the wrong unit.
    pub fn doubts(&self, u: crate::design::Unit) -> Vec<String> {
        let h = |i: Option<usize>| i.and_then(|i| self.0.get(i)).and_then(|l| if let Layer::Diel { h, mask: false, .. } = l { Some(*h) } else { None });
        self.0.iter().enumerate().filter_map(|(i, l)| match l {
            Layer::Copper { name, t, .. } => {
                let near = [h(i.checked_sub(1)), h(Some(i + 1))].into_iter().flatten().reduce(f64::min);
                let than = if *t > 0.5 || *t < 0.001 { String::new() } else { format!(", more than the {} dielectric next to it", u.len(near.filter(|h| t > h)?)) };
                Some(format!("copper \"{name}\" is {} thick{than}; 1 oz copper is {}, so check t and units", u.len(*t), u.len(0.035)))
            }
            Layer::Diel { h, .. } => (*h > 20.0).then(|| format!("stackup[{i}] is {} thick; check h and units", u.len(*h))),
        }).collect()
    }

    pub fn copper_names(&self) -> Vec<&str> {
        self.0.iter().filter_map(|l| if let Layer::Copper { name, .. } = l { Some(name.as_str()) } else { None }).collect()
    }

    pub fn find(&self, name: &str) -> Result<usize, String> {
        self.0
            .iter()
            .position(|l| matches!(l, Layer::Copper { name: n, .. } if n == name))
            .ok_or_else(|| format!("no copper layer \"{name}\"; stackup has: {}", self.copper_names().join(", ")))
    }

    pub fn plane_net(&self, i: usize) -> Option<&str> {
        match &self.0[i] {
            Layer::Copper { plane: true, net, .. } => Some(net),
            _ => None,
        }
    }

    pub fn name(&self, i: usize) -> &str {
        if let Layer::Copper { name, .. } = &self.0[i] { name } else { "dielectric" }
    }

    pub fn is_plane(&self, i: usize) -> bool {
        matches!(self.0[i], Layer::Copper { plane: true, .. })
    }
}
