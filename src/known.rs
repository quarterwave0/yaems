//! What was worked out before in this process and comes out the same whenever it is asked for: a
//! board that is being tuned keeps most of its vias and ports from one version to the next.
use std::collections::HashMap;
use std::hash::Hash;
use std::sync::Mutex;

/// Answers by all that they depend on.
pub struct Known<K, V>(Mutex<Option<HashMap<K, V>>>);

impl<K: Eq + Hash, V: Clone> Known<K, V> {
    pub const fn new() -> Self {
        Self(Mutex::new(None))
    }

    pub fn get(&self, key: &K) -> Option<V> {
        self.0.lock().unwrap().as_ref()?.get(key).cloned()
    }

    /// Keep `v`, and begin anew once there are `most`.
    pub fn put(&self, key: K, v: V, most: usize) {
        let mut all = self.0.lock().unwrap();
        let all = all.get_or_insert_default();
        if all.len() >= most {
            all.clear();
        }
        all.insert(key, v);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_no_more_than_told() {
        let k = Known::new();
        assert_eq!(k.get(&1), None);
        (0..5).for_each(|i| k.put(i, i * i, 3));
        assert_eq!([0, 2, 3, 4].map(|i| k.get(&i)), [None, None, Some(9), Some(16)]);
    }
}
