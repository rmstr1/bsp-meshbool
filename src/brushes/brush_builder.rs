use crate::{bsp::BspTree3D, trait_aliases::OrderedField};
use num_integer::Integer;

pub trait BrushBuilder<T> {
    fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<T>;
}
