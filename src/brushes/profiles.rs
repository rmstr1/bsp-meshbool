use super::brushes_2d::{aa_square, circle, from_points};
use crate::bsp::BspTree2D;
use crate::primitives_2d::Line2D;
use crate::trait_aliases::Field;
use gmath::vec2::vec2;
use gmath::vec3::{projvec3, ProjVec3};
use num_integer::Integer;
use num_traits::ToPrimitive;

// TODO: three point arch;four point arch(== pointed 3 point arch == tudor arch); rounded corner arch, segmental arch,  trefoil arch, Shouldered flat arch, etc..

pub fn triangle_bl<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(&[vec2(0, 0), vec2(-width, 0), vec2(0, -height)], r_bb)
}

pub fn beveled_bl<F>(width: i128, height: i128, bevel_x: i128, bevel_y: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(
        &[
            vec2(0, 0),
            vec2(-width, 0),
            vec2(-width, bevel_y),
            vec2(bevel_x, -height),
            vec2(0, -height),
        ],
        r_bb,
    )
}

pub fn square_tr<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(
        &[vec2(0, 0), vec2(width, 0), vec2(width, height), vec2(0, height)],
        r_bb,
    )
}

pub fn square_bl<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(
        &[vec2(0, 0), vec2(-width, 0), vec2(-width, -height), vec2(0, -height)],
        r_bb,
    )
}

pub fn concave_bl<F>(width: i128, height: i128, r: i128, n_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let mut base = square_bl::<F>(width, height, r_bb);
    let circle = circle::<F>(
        vec2(-width as f64, -height as f64),
        vec2(0.0, 1.0),
        r as f64,
        n_points * 4,
        r_bb,
    );
    base.subtract(circle);
    base
}
