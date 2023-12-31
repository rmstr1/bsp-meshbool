use crate::{bsp::BspTree3D, trait_aliases::OrderedField};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;

pub trait BrushBuilder<T> {
    fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<T> + ToPrimitive + ToBigInt;
}
