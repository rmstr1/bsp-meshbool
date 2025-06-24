use rand::distr::{uniform::SampleUniform, weighted::WeightedIndex};
use rand::prelude::*;

#[derive(Clone, Debug)]
pub enum Param<T> {
    Value(T),
    UniformRange([T; 2]),
    Choices(Vec<T>),                // assumes non empty list
    WeightedChoices(Vec<(T, f64)>), // assumes non empty list
}

impl<T> Param<T>
where
    T: Clone + SampleUniform + std::cmp::PartialOrd,
{
    pub fn value(&self, rng: &mut impl rand::Rng) -> T {
        match self {
            Param::Value(val) => val.clone(),
            Param::UniformRange([a, b]) => rng.random_range(a.clone()..=b.clone()),
            Param::Choices(vals) => vals.choose(rng).unwrap().clone(),
            Param::WeightedChoices(items) => {
                let dist = WeightedIndex::new(items.iter().map(|item| item.1)).unwrap(); // TODO: perf for multiple samples...
                items[dist.sample(rng)].0.clone()
            }
        }
    }
}
