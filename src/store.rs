//! Content-addressed store: a handle is a hash of what it names, so handles survive restarts.
use serde_json::Value;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};

/// Entries as text, which takes a tenth of the memory of the parsed value.
#[derive(Default)]
struct Held {
    /// With whether it is on disk too.
    all: HashMap<String, (String, bool)>,
    bytes: usize,
}

static MEMORY: Mutex<Option<Held>> = Mutex::new(None);

impl Held {
    fn put(&mut self, id: &str, text: String, kept: bool) {
        self.bytes += text.len();
        self.bytes -= self.all.insert(id.to_owned(), (text, kept)).map_or(0, |x| x.0.len());
        // A session may last for weeks. First goes what is on disk, then the rest.
        for (most, all) in [(20_000_000, false), (200_000_000, true)] {
            if self.bytes > most {
                self.all.retain(|k, x| k == id || !(x.1 || all));
                self.bytes = self.all.values().map(|x| x.0.len()).sum();
            }
        }
    }
}

fn dir() -> Option<PathBuf> {
    // Set but empty is as good as not set, or files would land in the current folder.
    let var = |k: &str| std::env::var_os(k).filter(|v| !v.is_empty()).map(PathBuf::from);
    if let Some(d) = var("YAEMS_CACHE") {
        return Some(d);
    }
    if cfg!(windows) {
        return var("LOCALAPPDATA").map(|d| d.join("yaems"));
    }
    var("XDG_CACHE_HOME").or_else(|| var("HOME").map(|h| h.join(".cache"))).map(|d| d.join("yaems"))
}

/// Drop the oldest results once they take more than `most` bytes, down to half of that. Designs are
/// small and stay. Touches only files named as `put` names them.
fn prune(most: u64) {
    let Some(list) = dir().and_then(|d| std::fs::read_dir(d).ok()) else { return };
    let list: Vec<_> = list.flatten().collect();
    // Half-written files of a process that was killed.
    for e in list.iter().filter(|e| e.file_name().to_str().and_then(|n| n.strip_suffix(".tmp")?.split('.').next()).is_some_and(|id| ['d', 'f', 'r', 's'].iter().any(|k| is_id(id, *k)))) {
        if e.metadata().and_then(|m| m.modified()).is_ok_and(|t| t.elapsed().is_ok_and(|t| t.as_secs() > 3600)) {
            let _ = std::fs::remove_file(e.path());
        }
    }
    // A result and its patterns share a hash, and go together.
    let mut all: HashMap<String, (std::time::SystemTime, u64, Vec<PathBuf>)> = HashMap::new();
    for (id, at, len, path) in list.iter().filter_map(|e| {
        let name = e.file_name().into_string().ok()?;
        let id = name.strip_suffix(".json")?;
        let m = e.metadata().ok().filter(|m| m.is_file() && (is_id(id, 'r') || is_id(id, 'f')))?;
        Some((id[2..].to_string(), m.modified().ok()?, m.len(), e.path()))
    }) {
        let x = all.entry(id).or_insert((at, 0, vec![]));
        x.0 = x.0.max(at);
        x.1 += len;
        x.2.push(path);
    }
    let mut all: Vec<_> = all.into_values().collect();
    let mut size: u64 = all.iter().map(|x| x.1).sum();
    if size <= most {
        return;
    }
    all.sort();
    for (_, len, paths) in all {
        if size <= most / 2 {
            break;
        }
        if paths.iter().filter(|p| std::fs::remove_file(p).is_ok()).count() == paths.len() {
            size -= len;
        }
    }
}

/// Bytes written since the last look at the size of the cache.
static WRITTEN: AtomicU64 = AtomicU64::new(0);

/// Keep the cache within its limit: call at the start, and now and then. Looks only if this process
/// has not yet, or has written a good part of the limit since.
pub fn tidy() {
    static LOOKED: AtomicBool = AtomicBool::new(false);
    let most = crate::compute::setting("YAEMS_CACHE_MB").and_then(|m| m.parse().ok()).unwrap_or(1000u64).saturating_mul(1_000_000);
    if !LOOKED.swap(true, Relaxed) || WRITTEN.load(Relaxed) > most / 10 {
        WRITTEN.store(0, Relaxed);
        prune(most);
    }
}

/// serde_json maps are sorted, so equal values serialize identically.
fn hash(text: &str) -> u64 {
    text.bytes().fold(0xcbf29ce484222325, |h, b| (h ^ b as u64).wrapping_mul(0x100000001b3))
}

pub fn id(kind: char, v: &Value) -> String {
    let h = hash(&v.to_string());
    format!("{kind}_{:08x}", (h >> 32) as u32 ^ h as u32)
}

/// The handle under which `v` is stored, or would be. Handles are short, so if another thing has the
/// same, this one gets twice the digits.
pub fn name(kind: char, v: &Value) -> String {
    let short = id(kind, v);
    let text = v.to_string();
    if text_of(&short).is_none_or(|t| t == text) { short } else { format!("{kind}_{:016x}", hash(&text)) }
}

pub fn put(kind: char, v: &Value) -> String {
    put_as(name(kind, v), v)
}

/// Store under a handle made from something else, such as the request that produced `v`.
pub fn put_as(id: String, v: &Value) -> String {
    let text = v.to_string();
    // Large entries (field patterns) live on disk alone, if there is one.
    let large = text.len() > 100_000;
    let mut kept = false;
    if MEMORY.lock().unwrap().get_or_insert_default().all.get(&id).is_some_and(|x| x.0 == text) {
        return id;
    }
    if let Some(d) = dir() {
        // Calls that run side by side may store the same thing, so each writes a file of its own.
        static NUMBER: AtomicU64 = AtomicU64::new(0);
        let tmp = d.join(format!("{id}.{}-{}.tmp", std::process::id(), NUMBER.fetch_add(1, Relaxed)));
        WRITTEN.fetch_add(text.len() as u64, Relaxed);
        // A read-only or full disk only costs persistence.
        kept = std::fs::create_dir_all(&d).and_then(|_| std::fs::write(&tmp, &text)).and_then(|_| std::fs::rename(&tmp, d.join(format!("{id}.json")))).is_ok();
        if !kept {
            LOST.store(true, Relaxed);
            let _ = std::fs::remove_file(&tmp);
        }
    }
    if !(large && kept) {
        MEMORY.lock().unwrap().get_or_insert_default().put(&id, text, kept);
    }
    id
}

pub fn is_id(s: &str, kind: char) -> bool {
    let b = s.as_bytes();
    (b.len() == 10 || b.len() == 18) && b[0] == kind as u8 && b[1] == b'_' && b[2..].iter().all(u8::is_ascii_hexdigit)
}

static LOST: AtomicBool = AtomicBool::new(false);

/// What to say if results could not be written: this process still has them, the next will not.
pub fn lost() -> Option<String> {
    LOST.load(Relaxed).then(|| format!("warning: cannot write to {}, so the next call will not know these handles; set YAEMS_CACHE to a folder that can be written", dir().unwrap_or_default().display()))
}

/// What a handle stands for, if this is one.
pub fn kind(s: &str) -> Option<&'static str> {
    [('d', "design"), ('r', "result"), ('s', "stackup")].into_iter().find(|k| is_id(s, k.0)).map(|k| k.1)
}

fn text_of(id: &str) -> Option<String> {
    let held = MEMORY.lock().unwrap().get_or_insert_default().all.get(id).map(|x| x.0.clone());
    held.or_else(|| std::fs::read_to_string(dir()?.join(format!("{id}.json"))).ok())
}

/// The oldest results go first when the cache is full, so one that is still in use counts as new.
fn touch(id: &str) {
    let now = std::time::SystemTime::now();
    let _ = dir().ok_or(std::io::ErrorKind::NotFound.into()).and_then(|d| std::fs::File::options().append(true).open(d.join(format!("{id}.json")))).and_then(|f| {
        let old = f.metadata()?.modified()?.elapsed().is_ok_and(|t| t.as_secs() > 600);
        if old { f.set_modified(now) } else { Ok(()) }
    });
}

pub fn get(id: &str) -> Result<Value, String> {
    let text = text_of(id);
    if text.is_some() && (is_id(id, 'r') || is_id(id, 'f')) {
        touch(id);
    }
    text.and_then(|t| serde_json::from_str(&t).ok()).ok_or_else(|| format!("unknown handle {id}; {}", if is_id(id, 'r') { "simulate the design again" } else { "send the full definition again" }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Read back a digit off, a design would get another handle and be simulated again.
    #[test]
    fn numbers_come_back_as_they_were() {
        let mut x = 0.1f64;
        for _ in 0..10_000 {
            x = (x * 1.37 + 0.011) % 97.0;
            let v = serde_json::json!(x / 3.0);
            assert_eq!(serde_json::from_str::<Value>(&v.to_string()).unwrap(), v);
        }
    }

    /// Two designs with the same short handle, found by trying: one would have been taken for the other.
    #[test]
    fn no_handle_stands_for_two_things() {
        let mut seen = HashMap::new();
        let (a, b) = (0..400_000u32).find_map(|n| { let v = serde_json::json!({"collision test": n}); seen.insert(id('d', &v), n).map(|m| (serde_json::json!({"collision test": m}), v)) }).unwrap();
        assert_eq!(id('d', &a), id('d', &b));
        let (x, y) = (put('d', &a), put('d', &b));
        assert!(x != y && is_id(&x, 'd') && is_id(&y, 'd'), "{x} {y}");
        assert_eq!((get(&x).unwrap(), get(&y).unwrap(), put('d', &a), put('d', &b)), (a, b, x, y));
    }

    #[test]
    fn memory_has_a_limit() {
        let mut h = Held::default();
        let text = "x".repeat(1_000_000);
        for i in 0..100 {
            h.put(&format!("d_{i}"), text.clone(), true);
            assert!(h.bytes <= 21_000_000 && h.all.contains_key(&format!("d_{i}")));
        }
        // What is nowhere else stays longer.
        for i in 0..100 {
            h.put(&format!("r_{i}"), text.clone(), false);
        }
        assert!(h.all.len() == 100 && h.bytes == 100_000_000);
        for i in 0..300 {
            h.put(&format!("f_{i}"), text.clone(), false);
            assert!(h.bytes <= 201_000_000);
        }
    }
}
