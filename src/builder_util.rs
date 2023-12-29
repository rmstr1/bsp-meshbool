use rand::distributions::{uniform::SampleUniform, WeightedIndex};
use rand::prelude::*;

#[derive(Clone, Debug)]
pub enum Param<T> {
    Value(T),
    UniformRange([T; 2]),
    Selection(Vec<T>),                // assumes non empty list
    WeightedSelection(Vec<(T, f64)>), // assumes non empty list
}

impl<T> Param<T>
where
    T: Clone + SampleUniform + std::cmp::PartialOrd,
{
    pub fn value(&self, rng: &mut impl rand::Rng) -> T {
        match self {
            Param::Value(val) => val.clone(),
            Param::UniformRange([a, b]) => rng.gen_range(a.clone()..=b.clone()),
            Param::Selection(vals) => vals.choose(rng).unwrap().clone(),
            Param::WeightedSelection(items) => {
                let dist = WeightedIndex::new(items.iter().map(|item| item.1)).unwrap(); // TODO: perf for multiple samples...
                items[dist.sample(rng)].0.clone()
            }
        }
    }
}
