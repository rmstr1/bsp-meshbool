use crate::trait_aliases::OrderedField;
use crate::{bsp::BspTree2D, trait_aliases::Field};
use gmath::{
    vec2::{vec2, Vec2},
    vec3::ProjVec3,
};
use num_integer::Integer;

const R_BB: i128 = 1000;

pub fn from_points<F>(points: &[Vec2<i128>], r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let proj_points: Vec<_> = points
        .iter()
        .map(|point| ProjVec3::new([F::from(point.x().clone()), F::from(point.y().clone()), F::one()]))
        .collect();

    BspTree2D::from_vert_loop(F::from(r_bb), &proj_points)
}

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

fn box_edge_normals<F>() -> [[F; 2]; 4]
where
    F: Field,
{
    [
        [F::one(), F::zero()],
        [F::zero(), F::one()],
        [-F::one(), F::zero()],
        [F::zero(), -F::one()],
    ]
}

fn box_corner_normals<F>() -> [[F; 2]; 4]
where
    F: Field,
{
    [
        [F::one(), -F::one()],
        [F::one(), F::one()],
        [-F::one(), F::one()],
        [-F::one(), -F::one()],
    ]
}

pub fn aa_square_points<F>(center: Vec2<F>, rx: F, ry: F) -> impl Iterator<Item = Vec2<F>>
where
    F: Field,
{
    box_corner_normals()
        .into_iter()
        .map(move |[nx, ny]| center.clone() + vec2(F::from(nx) * rx.clone(), F::from(ny) * ry.clone()))
}

pub fn aa_square_beveled_points<F>(
    center: Vec2<F>,
    rx: F,
    ry: F,
    bevel_x: F,
    bevel_y: F,
) -> impl Iterator<Item = Vec2<F>>
where
    F: Field,
{
    box_corner_normals::<F>().into_iter().flat_map(move |[nx, ny]| {
        let a = center.clone() + vec2(nx.clone() * (rx.clone() - bevel_x.clone()), ny.clone() * ry.clone());
        let b = center.clone() + vec2(nx.clone() * rx.clone(), ny.clone() * (ry.clone() - bevel_y.clone()));
        if nx.signum() * ny.signum() == -F::one() {
            [a, b]
        } else {
            [b, a]
        }
    })
}

// 2d square cross polytope
pub fn aa_diamond_points<F>(center: Vec2<F>, rx: F, ry: F) -> impl Iterator<Item = Vec2<F>>
where
    F: Field,
{
    box_edge_normals()
        .into_iter()
        .map(move |[nx, ny]| center.clone() + vec2(F::from(nx) * rx.clone(), F::from(ny) * ry.clone()))
}

pub fn circle<F>(center: Vec2<f64>, up_vector: Vec2<f64>, r: f64, n_points: usize, r_bb: i128) -> BspTree2D<F>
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

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}

pub fn aa_square<F>(center: Vec2<i128>, rx: i128, ry: i128, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let points: Vec<_> = aa_square_points(center, rx, ry)
        .map(|point| ProjVec3::new([F::from(point.x().clone()), F::from(point.y().clone()), F::one()]))
        .collect();

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}
