use std::cmp::Eq;
use std::collections::hash_map::RandomState;
use std::collections::HashMap;
use std::hash::{BuildHasher, Hash};

pub struct BiMap<K, V, S = RandomState> {
    mapping: HashMap<K, V, S>,
    reverse_mapping: HashMap<V, K, S>,
}

impl<K, V> BiMap<K, V, RandomState>
where
    K: Copy + Clone + Eq + Hash,
    V: Copy + Clone + Eq + Hash,
{
    pub fn new() -> Self {
        Self {
            mapping: HashMap::new(),
            reverse_mapping: HashMap::new(),
        }
    }

    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            mapping: HashMap::with_capacity(capacity),
            reverse_mapping: HashMap::with_capacity(capacity),
        }
    }
}

impl<K, V, S> BiMap<K, V, S>
where
    K: Copy + Clone + Eq + Hash,
    V: Copy + Clone + Eq + Hash,
    S: BuildHasher,
{
    pub fn insert(&mut self, key: K, value: V) {
        self.mapping.remove(&key);
        self.reverse_mapping.remove(&value);

        self.mapping.insert(key, value);
        self.reverse_mapping.insert(value, key);
    }

    pub fn contains_key(&self, key: &K) -> bool {
        self.mapping.contains_key(key)
    }

    pub fn contains_value(&self, value: &V) -> bool {
        self.reverse_mapping.contains_key(value)
    }

    pub fn get_by_key(&self, key: &K) -> Option<&V> {
        self.mapping.get(key)
    }

    pub fn get_by_value(&self, value: &V) -> Option<&K> {
        self.reverse_mapping.get(value)
    }
}
