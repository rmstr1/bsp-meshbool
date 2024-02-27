use super::curves_2d;
use crate::bsp::BspTree2D;
use crate::trait_aliases::OrderedField;
use gmath::{ProjVec3, Vec2};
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
