use super::brushes_2d::{aa_square, circle, from_points};
use crate::bsp::BspTree2D;
use crate::primitives_2d::Line2D;
use crate::trait_aliases::Field;
use gmath::vec2::vec2;
use gmath::vec3::{projvec3, ProjVec3};
use num_integer::Integer;
use num_traits::ToPrimitive;

// TODO: three point arch;four point arch(== pointed 3 point arch == tudor arch); rounded corner arch, segmental arch,  trefoil arch, Shouldered flat arch, etc..

pub fn triangle_tr<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(&[vec2(0, 0), vec2(width, 0), vec2(0, height)], r_bb)
}

pub fn triangle_br<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(&[vec2(0, 0), vec2(0, -height), vec2(width, 0)], r_bb)
}

pub fn triangle_bl<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(&[vec2(0, 0), vec2(-width, 0), vec2(0, -height)], r_bb)
}

pub fn triangle_tl<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(&[vec2(0, 0), vec2(0, height), vec2(-width, 0)], r_bb)
}
