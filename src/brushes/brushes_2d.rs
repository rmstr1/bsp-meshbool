use super::curves_2d;
use crate::trait_aliases::OrderedField;
use crate::{bsp::BspTree2D, primitives::Line2D};
use gmath::{vec2, ProjVec3, Vec2};
use num_integer::Integer;

pub fn circle<F>(center: Vec2<f64>, up_vector: Vec2<f64>, r: f64, n_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let points: Vec<_> = curves_2d::circle_curve(center, up_vector, r, n_points)
        .map(|point| {
            ProjVec3::new([
                F::from((*point.x()).round() as i128),
                F::from((*point.y()).round() as i128),
                F::one(),
            ])
        })
        .collect();

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}

pub fn aa_square<F>(center: Vec2<i128>, rx: i128, ry: i128, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let points: Vec<_> = curves_2d::aa_square_curve(center, rx, ry)
        .map(|point| ProjVec3::new([F::from(point.x().clone()), F::from(point.y().clone()), F::one()]))
        .collect();

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}

pub fn halfspace_x<F>(r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree2D::new(F::from(r_bb));
    base.cut(Line2D::from_n_and_r0(
        vec2(-F::one(), F::zero()),
        vec2(F::zero(), F::zero()),
    ));
    base
}
