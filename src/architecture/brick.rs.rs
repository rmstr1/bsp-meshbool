use super::builder::Builder;
use crate::builder_util::Param;
use crate::sampling;
use crate::{brushes::brushes_3d, bsp::BspTree3D, trait_aliases::OrderedField};
use gmath::vec2::vec2;
use num_integer::Integer;

pub struct BrickBuilder {
    pub width: Param<i128>,
    pub height: Param<i128>,
    pub depth: Param<i128>,
    pub notch_size: [i128; 2],
}

impl Builder<i128> for BrickBuilder {
    fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<i128>,
    {
        let width = self.width.value(rng);
        let base_height = self.base_height.value(rng);
        let capital_height = self.capital_height.value(rng);
    }
}
