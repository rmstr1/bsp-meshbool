use super::brushes_2d::{aa_square, circle, from_points};
use crate::bsp::BspTree2D;
use crate::primitives_2d::Line2D;
use crate::trait_aliases::Field;
use gmath::vec2::vec2;
use gmath::vec3::{projvec3, ProjVec3};
use num_integer::Integer;
use num_traits::ToPrimitive;

pub fn square_bl<F>(width: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    from_points(
        &[vec2(0, 0), vec2(-width, 0), vec2(-width, -height), vec2(0, -height)],
        r_bb,
    )
}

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

pub fn stepped_bl<F>(width: i128, height: i128, n_steps: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    assert!(n_steps > 0);
    let mut points = vec![vec2(0, 0), vec2(-width, 0)];
    let dx = width / n_steps as i128;
    let dy = height / n_steps as i128;
    for index in 0..n_steps {
        points.push(vec2(-width + dx * index as i128, -dy * (index as i128 + 1)));
        points.push(vec2(
            -width + dx * (index as i128 + 1) as i128,
            -dy * (index as i128 + 1),
        ));
    }

    from_points(&points, r_bb)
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

pub fn convex_bl<F>(r: i128, n_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let mut base = circle::<F>(vec2(0.0, 0.0), vec2(0.0, 1.0), r as f64, n_points * 4, r_bb);
    base.cut(Line2D::from_n_and_r0(
        vec2(F::one(), F::zero()),
        vec2(F::zero(), F::zero()),
    ));
    base.cut(Line2D::from_n_and_r0(
        vec2(F::zero(), F::one()),
        vec2(F::zero(), F::zero()),
    ));
    base
}
