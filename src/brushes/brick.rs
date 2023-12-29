use super::brush_builder::BrushBuilder;
use crate::brushes::brushes_3d;
use crate::bsp::BspTree3D;
use crate::builder_util::Param;
use crate::trait_aliases::OrderedField;
use num_integer::Integer;

pub struct BrickBuilder {
    pub width: Param<i128>,
    pub height: Param<i128>,
    pub depth: Param<i128>,
    pub notch_size: [i128; 2],
}

impl BrushBuilder<i128> for BrickBuilder {
    fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<i128>,
    {
        let width = self.width.value(rng);
        let height = self.height.value(rng);
        let depth = self.depth.value(rng);
        let size = [width, height, depth];

        brushes_3d::brick(size)
    }
}
