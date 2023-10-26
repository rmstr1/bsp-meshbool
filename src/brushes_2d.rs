use gmath::{vec2::Vec2, vec3::ProjVec3};

use crate::bsp_tree_2d::BspTree2D;

const R_BB: i128 = 1000;

/// sample from uniform distribution on unit circle
fn random_direction(rng: &mut impl rand::Rng) -> Vec2<f64> {
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    Vec2::new([phi.cos(), phi.sin()])
}

// sample from uniform distribution on unit disk
fn random_disk(rng: &mut impl rand::Rng) -> Vec2<f64> {
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    let r = rng.gen::<f64>().sqrt();
    Vec2::new([r * phi.cos(), r * phi.sin()])
}

pub fn circle_points(
    center: Vec2<f64>,
    up_vector: Vec2<f64>,
    r: f64,
    n_points: usize,
) -> impl Iterator<Item = Vec2<f64>> {
    let right_vector = Vec2::new([*up_vector.y(), -*up_vector.x()]);

    (0..n_points).map(move |index| {
        let phi = std::f64::consts::TAU * (index as f64 / n_points as f64);
        let x = phi.cos();
        let y = phi.sin();
        center + (right_vector * x + up_vector * y) * r
    })
}

fn aa_box_points(center: Vec2<f64>, rx: f64, ry: f64) -> impl Iterator<Item = Vec2<f64>> {
    vec![
        center + Vec2::new([rx, -ry]),
        center + Vec2::new([rx, ry]),
        center + Vec2::new([-rx, ry]),
        center + Vec2::new([-rx, -ry]),
    ]
    .into_iter()
}

pub fn circle(center: Vec2<f64>, up_vector: Vec2<f64>, r: f64, n_points: usize) -> BspTree2D<i128> {
    let points: Vec<_> = circle_points(center, up_vector, r, n_points)
        .map(|point| ProjVec3::new([*point.x() as i128, *point.y() as i128, 1]))
        .collect();

    BspTree2D::from_vert_loop(R_BB, &points)
}

pub fn aa_box(center: Vec2<f64>, rx: f64, ry: f64) -> BspTree2D<i128> {
    let points: Vec<_> = aa_box_points(center, rx, ry)
        .map(|point| ProjVec3::new([*point.x() as i128, *point.y() as i128, 1]))
        .collect();

    BspTree2D::from_vert_loop(R_BB, &points)
}
