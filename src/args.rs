//! JSON to typed arguments, with errors that name the field and show what belongs there.
use serde::de::{DeserializeOwned, DeserializeSeed, Error, MapAccess, SeqAccess, Visitor};
use serde_json::{Map, Value};
use std::cell::RefCell;

/// What to write for fields whose shape is easy to get wrong.
const SHAPES: [(&str, &str); 6] = [
    ("goals", r#"[{"s": "S11", "max_db": -10}]"#),
    ("pairs", "[[1, 2], [3, 4]]"),
    ("set", r#"{"L": 19} or [{"L": 19}, {"L": 20}]"#),
    ("vary", r#"["L", "w"] or {"L": [18, 22]}"#),
    ("layer", r#""top""#),
    ("pattern", r#"{"at_ghz": 2.4, "drive": [[1, 1, 0], [2, 1, 90]]}"#),
];

/// JSON text to a value, and the first name given twice in one object. Of two, `Value` alone keeps the
/// last without a word, so half the vias of a design could be gone.
pub fn parse(text: &[u8]) -> serde_json::Result<(Value, Option<String>)> {
    let twice = RefCell::new(None);
    let mut d = serde_json::Deserializer::from_slice(text);
    let v = Strict(&twice).deserialize(&mut d)?;
    d.end()?;
    Ok((v, twice.into_inner()))
}

/// The same with names given twice as an error.
pub fn parse_once(text: &str) -> Result<Value, String> {
    // Some editors put a mark at the start of a file.
    let (v, twice) = parse(text.trim_start_matches('\u{feff}').as_bytes()).map_err(|e| e.to_string())?;
    twice.map_or(Ok(v), |k| Err(again(&k)))
}

pub fn again(k: &str) -> String {
    format!("\"{}\" is given twice in the same object, and only one would count; make one of the two", crate::design::clip(k))
}

struct Strict<'a>(&'a RefCell<Option<String>>);

impl<'de> DeserializeSeed<'de> for Strict<'_> {
    type Value = Value;
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> Result<Value, D::Error> {
        d.deserialize_any(self)
    }
}

impl<'de> Visitor<'de> for Strict<'_> {
    type Value = Value;
    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("any valid JSON value")
    }
    fn visit_bool<E>(self, v: bool) -> Result<Value, E> {
        Ok(v.into())
    }
    fn visit_i64<E>(self, v: i64) -> Result<Value, E> {
        Ok(v.into())
    }
    fn visit_u64<E>(self, v: u64) -> Result<Value, E> {
        Ok(v.into())
    }
    fn visit_f64<E>(self, v: f64) -> Result<Value, E> {
        Ok(v.into())
    }
    fn visit_str<E: Error>(self, v: &str) -> Result<Value, E> {
        Ok(v.into())
    }
    fn visit_string<E>(self, v: String) -> Result<Value, E> {
        Ok(v.into())
    }
    fn visit_unit<E>(self) -> Result<Value, E> {
        Ok(Value::Null)
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut a: A) -> Result<Value, A::Error> {
        let mut out = vec![];
        while let Some(v) = a.next_element_seed(Strict(self.0))? {
            out.push(v);
        }
        Ok(out.into())
    }
    fn visit_map<A: MapAccess<'de>>(self, mut a: A) -> Result<Value, A::Error> {
        let mut out = Map::new();
        while let Some(k) = a.next_key::<String>()? {
            let v = a.next_value_seed(Strict(self.0))?;
            if out.contains_key(&k) {
                self.0.borrow_mut().get_or_insert(k.clone());
            }
            out.insert(k, v);
        }
        Ok(out.into())
    }
}

pub fn read<T: DeserializeOwned>(v: &Value) -> Result<T, String> {
    // Serde would also take a list of values in order, and name our structs in errors.
    if !v.is_object() {
        let kind = match v {
            Value::Null => "null",
            Value::Bool(_) => "true or false",
            Value::Number(_) => "a number",
            Value::String(_) => "a string",
            _ => "a list",
        };
        return Err(format!("expected a JSON object, {{\"name\": value, ...}}, but got {kind}"));
    }
    let e = match T::deserialize(v) {
        Ok(t) => return Ok(t),
        Err(e) => e.to_string(),
    };
    // Serde does not say where: it is the field without which the error changes.
    let at = v.as_object().and_then(|o| {
        o.keys().find(|k| {
            let mut o = o.clone();
            o.remove(*k);
            let now = T::deserialize(Value::Object(o)).err().map(|e| e.to_string());
            now.as_ref() != Some(&e) && !(e.starts_with("missing") && now.is_some_and(|n| n.contains(&format!("`{k}`"))))
        })
    });
    Err(match at {
        Some(k) if !e.starts_with(&format!("unknown field `{k}`")) => explain(k, &e),
        _ => plain(&e),
    })
}

/// An error about the value of field `k`.
pub fn explain(k: &str, e: &str) -> String {
    let shape = SHAPES.iter().find(|s| s.0 == k).map_or(String::new(), |s| format!("; write it like {}", s.1));
    let e = if shape.is_empty() { plain(e).replace("an array of length 2", "[x, y]") } else { plain(e) };
    let e = if k == "pairs" { e.replace("a point is [x, y]", "a pair is two ports, [1, 3]") } else { e };
    format!("{k}: {e}{shape}")
}

fn plain(e: &str) -> String {
    if e.starts_with("data did not match") {
        return "cannot make sense of this".into();
    }
    if e.ends_with("expected fewer elements in array") {
        return "a list in it is too long; a point is [x, y]".into();
    }
    if let Some((k, shape)) = SHAPES.iter().find(|s| e == format!("missing field `{}`", s.0)) {
        return format!("missing field `{k}`, such as {shape}");
    }
    e.replace("struct Goal", "an object").replace("invalid type: ", "got ").replace("expected f64", "expected a number").replace("expected u32", "expected a whole number").replace("expected usize", "expected a whole number").replace("a sequence", "a list")
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[derive(serde::Deserialize, Debug)]
    #[serde(deny_unknown_fields)]
    #[allow(dead_code)]
    struct T {
        a: f64,
        goals: Option<Vec<T>>,
        pairs: Option<Vec<[u32; 2]>>,
    }

    #[test]
    fn strict_reads_the_same_and_sees_names_given_twice() {
        let text = r#"{"a": [1, -2, 0.1, 1e300, 18446744073709551615, 1e25, 0.30000000000000004, -0.0], "b": {"c": null, "d": "\u00e9\n", "e": true}}"#;
        assert_eq!(parse(text.as_bytes()).unwrap(), (serde_json::from_str(text).unwrap(), None));
        assert_eq!(parse_once(&format!("\u{feff}{text}")).unwrap(), serde_json::from_str::<Value>(text).unwrap());
        // The same name elsewhere is fine.
        assert!(parse_once(r#"[{"a": 1}, {"a": {"a": 2}}]"#).is_ok());
        assert!(parse_once(r#"{"x": [{"vias": [1], "vias": []}]}"#).unwrap_err().starts_with("\"vias\" is given twice"));
        for bad in ["", "{", "[1,]", "1 2", "{\"a\":NaN}", &"[".repeat(100_000)] {
            assert_eq!(parse(bad.as_bytes()).unwrap_err().to_string(), serde_json::from_str::<Value>(bad).unwrap_err().to_string());
        }
    }

    #[test]
    fn errors_name_the_field() {
        for (v, want) in [
            (json!({"a": "1"}), "a: got string \"1\", expected a number"),
            (json!({"a": 1, "goals": {}}), "goals: got map, expected a list; write it like [{\"s\""),
            (json!({"a": 1, "goals": [{}]}), "goals: missing field `a`"),
            (json!({"a": 1, "pairs": [1, 2]}), "pairs: got integer `1`, expected an array of length 2; write it like [[1, 2]"),
            (json!({"pairs": [[1, 2]]}), "missing field `a`"),
            (json!({"a": 1, "pairs": [[1, 2, 3]]}), "pairs: a list in it is too long"),
            (json!({"a": 1, "b": 1}), "unknown field `b`"),
        ] {
            let e = read::<T>(&v).unwrap_err();
            assert!(e.starts_with(want), "{e}");
        }
    }
}
