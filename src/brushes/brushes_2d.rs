use crate::bsp::BspTree2D;
use crate::trait_aliases::OrderedField;
use gmath::{vec2::Vec2, vec3::ProjVec3};
use num_integer::Integer;

const R_BB: i128 = 1000;

pub fn circle_points(
    center: Vec2<f64>,
    start_vector: Vec2<f64>,
    r: f64,
    n_points: usize,
) -> impl Iterator<Item = Vec2<f64>> {
    let up_vector = Vec2::new([-*start_vector.y(), *start_vector.x()]);
    (0..n_points).map(move |index| {
        let phi = std::f64::consts::TAU * (index as f64 / n_points as f64);
        let x = phi.cos();
        let y = phi.sin();
        center + (start_vector * x + up_vector * y) * r
    })
}

fn box_edge_normals() -> Vec<[i128; 2]> {
    vec![[1, 0], [0, 1], [-1, 0], [0, -1]]
}

fn box_corner_normals() -> Vec<[i128; 2]> {
    vec![[1, 1], [-1, 1], [1, -1], [-1, -1]]
}

fn aa_box_points<F>(center: Vec2<F>, rx: F, ry: F) -> impl Iterator<Item = Vec2<F>>
where
    F: OrderedField,
{
    vec![
        center.clone() + Vec2::new([rx.clone(), -ry.clone()]),
        center.clone() + Vec2::new([rx.clone(), ry.clone()]),
        center.clone() + Vec2::new([-rx.clone(), ry.clone()]),
        center + Vec2::new([-rx, -ry]),
    ]
    .into_iter()
}

pub fn circle<F>(center: Vec2<f64>, up_vector: Vec2<f64>, r: f64, n_points: usize, r_bb: F) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let points: Vec<_> = circle_points(center, up_vector, r, n_points)
        .map(|point| {
            ProjVec3::new([
                F::from((*point.x()).round() as i128),
                F::from((*point.y()).round() as i128),
                F::one(),
            ])
        })
        .collect();

    BspTree2D::from_vert_loop(r_bb, &points)
}

pub fn aa_box<F>(center: Vec2<F>, rx: F, ry: F, r_bb: F) -> BspTree2D<F>
where
    F: OrderedField + Integer,
{
    let points: Vec<_> = aa_box_points(center, rx, ry)
        .map(|point| ProjVec3::new([point.x().clone(), point.y().clone(), F::one()]))
        .collect();

    BspTree2D::from_vert_loop(r_bb, &points)
}

pub fn aa_box_beveled<F>(center: Vec2<F>, rx: F, ry: F, bevel: F, r_bb: F) -> BspTree2D<F>
where
    F: OrderedField + Integer,
{
    let points: Vec<_> = aa_box_points(center, rx, ry)
        .map(|point| ProjVec3::new([point.x().clone(), point.y().clone(), F::one()]))
        .collect();

    BspTree2D::from_vert_loop(r_bb, &points)
}
