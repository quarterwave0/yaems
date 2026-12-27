//! Arithmetic on named parameters: `+ - * / ( )`, unary minus, numbers, names.
use std::collections::BTreeMap;

pub type Params = BTreeMap<String, f64>;

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
    params: &'a Params,
}

/// Whether an expression can use this name.
pub fn is_name(s: &str) -> bool {
    s.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') && s.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
}

pub fn eval(src: &str, params: &Params) -> Result<f64, String> {
    // Errors repeat it.
    if src.len() > 1000 {
        return Err(format!("an expression of {} characters is too long; use at most 1000, and params for its parts", src.len()));
    }
    let mut p = Parser { s: src.as_bytes(), i: 0, params };
    let v = p.sum(0).map_err(|e| format!("in expression \"{src}\": {e}"))?;
    p.ws();
    if p.i != p.s.len() {
        return Err(format!("in expression \"{src}\": unexpected \"{}\"; write numbers without units, and names with letters, digits and _ only", src.get(p.i..).unwrap_or("")));
    }
    if !v.is_finite() {
        return Err(format!("expression \"{src}\" is not finite"));
    }
    Ok(v)
}

impl Parser<'_> {
    fn ws(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }
    fn peek(&mut self) -> Option<u8> {
        self.ws();
        self.s.get(self.i).copied()
    }
    fn sum(&mut self, depth: usize) -> Result<f64, String> {
        if depth > 64 {
            return Err("nested too deeply".into());
        }
        let mut v = self.product(depth)?;
        while let Some(c @ (b'+' | b'-')) = self.peek() {
            self.i += 1;
            let r = self.product(depth)?;
            v = if c == b'+' { v + r } else { v - r };
        }
        Ok(v)
    }
    fn product(&mut self, depth: usize) -> Result<f64, String> {
        let mut v = self.atom(depth)?;
        while let Some(c @ (b'*' | b'/')) = self.peek() {
            self.i += 1;
            let r = self.atom(depth)?;
            v = if c == b'*' { v * r } else { v / r };
        }
        Ok(v)
    }
    fn atom(&mut self, depth: usize) -> Result<f64, String> {
        let mut sign = 1.0;
        while let Some(c @ (b'+' | b'-')) = self.peek() {
            self.i += 1;
            if c == b'-' {
                sign = -sign;
            }
        }
        let c = self.peek().ok_or("ended too early")?;
        if c == b'(' {
            self.i += 1;
            let v = self.sum(depth + 1)?;
            if self.peek() != Some(b')') {
                return Err("missing )".into());
            }
            self.i += 1;
            return Ok(sign * v);
        }
        let start = self.i;
        if c.is_ascii_digit() || c == b'.' {
            while let Some(&c) = self.s.get(self.i) {
                let exp_sign = (c == b'-' || c == b'+') && matches!(self.s[self.i - 1], b'e' | b'E');
                if c.is_ascii_digit() || c == b'.' || c == b'e' || c == b'E' || exp_sign {
                    self.i += 1;
                } else {
                    break;
                }
            }
            let t = std::str::from_utf8(&self.s[start..self.i]).unwrap();
            return t.parse::<f64>().map(|v| sign * v).map_err(|_| format!("bad number \"{t}\""));
        }
        if c.is_ascii_alphabetic() || c == b'_' {
            while self.s.get(self.i).is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_') {
                self.i += 1;
            }
            let name = std::str::from_utf8(&self.s[start..self.i]).unwrap();
            return self.params.get(name).map(|v| sign * v).ok_or_else(|| {
                let mut known: Vec<_> = self.params.keys().map(String::as_str).take(41).collect();
                if known.len() > 40 {
                    known[40] = "...";
                }
                format!("unknown parameter \"{name}\" (defined: {})", known.join(", "))
            });
        }
        let rest = String::from_utf8_lossy(&self.s[self.i..]);
        Err(format!("unexpected \"{}\"", rest.chars().next().unwrap_or(' ')))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn arithmetic() {
        let p = Params::from([("w".into(), 2.0), ("L1".into(), 10.0)]);
        for (s, v) in [("1+2*3", 7.0), ("-(w-L1)/4", 2.0), ("2e-1*w", 0.4), ("L1 - -w", 12.0), ("1/2/2", 0.25)] {
            assert!((eval(s, &p).unwrap() - v).abs() < 1e-12, "{s}");
        }
        for s in ["", "1+", "q*2", "(1", "1 2", "1/0", "w)"] {
            assert!(eval(s, &p).is_err(), "{s}");
        }
        assert!(eval("2*é", &p).unwrap_err().ends_with("unexpected \"é\""));
        assert!(eval(&"(".repeat(100_000), &p).unwrap_err().len() < 200);
    }
}
