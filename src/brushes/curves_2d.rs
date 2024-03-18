use crate::trait_aliases::Field;
use gmath::{vec2, Motor3, Vec2};

pub fn circle_curve(
    center: Vec2<f64>,
    start_vector: Vec2<f64>,
    r: f64,
    n_points: usize,
) -> impl Iterator<Item = Vec2<f64>> {
    let up_vector = vec2(-*start_vector.y(), *start_vector.x());
    (0..n_points).map(move |index| {
        let phi = std::f64::consts::TAU * (index as f64 / n_points as f64);
        let x = phi.cos();
        let y = phi.sin();
        center + (start_vector * x + up_vector * y) * r
    })
}

/// quarter circle curve, counterclockwise in positive quadrant
pub fn quarter_circle_curve(center: Vec2<f64>, r: f64, n_segments: usize) -> impl Iterator<Item = Vec2<f64>> {
    let x_axis = vec2(1.0, 0.0);
    let y_axis = vec2(0.0, 1.0);

    let mut points = vec![center, center + x_axis * r];

    points.extend((1..(n_segments.saturating_sub(1))).map(move |index| {
        let phi = (std::f64::consts::TAU / 4.0) * (index as f64 / n_segments as f64);
        let x = phi.cos();
        let y = phi.sin();
        center + (x_axis * x + y_axis * y) * r
    }));

    points.push(center + y_axis * r);

    points.into_iter()
}

/// circle segment, from start to end
//pub fn circle_segment_curve(
//    center: Vec2<f64>,
//    start: Vec2<f64>,
//    start_tangent: Vec2<f64>,
//    end: Vec2<f64>,
//    end_tangent: Vec2<f64>,
//    n_segments: usize,
//) -> impl Iterator<Item = Vec2<f64>> {
//    let start_line = start.with_w(1.0).wedge((start + start_tangent).with_w(1.0)).unitize();
//    let end_line = end.with_w(1.0).wedge((end + end_tangent).with_w(1.0)).unitize();
//    let identity_motor = Motor3::identity();
//    let motor = Motor3::from_unitized_lines(start_line, end_line);
//
//    let mut points = vec![center, center + x_axis * r];
//
//    points.extend((1..(n_segments.saturating_sub(1))).map(move |index| {
//        identity_motor.lerp(motor, index as f64 / n_segments as f64)
//        center + (x_axis * x + y_axis * y) * r
//    }));
//
//    points.push(center + y_axis * r);
//
//    points.into_iter()
//}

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

pub fn aa_square_curve<F>(center: Vec2<F>, rx: F, ry: F) -> impl Iterator<Item = Vec2<F>>
where
    F: Field,
{
    box_corner_normals()
        .into_iter()
        .map(move |[nx, ny]| center.clone() + vec2(F::from(nx) * rx.clone(), F::from(ny) * ry.clone()))
}

pub fn aa_square_beveled_curve<F>(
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
pub fn aa_diamond_curve<F>(center: Vec2<F>, rx: F, ry: F) -> impl Iterator<Item = Vec2<F>>
where
    F: Field,
{
    box_edge_normals()
        .into_iter()
        .map(move |[nx, ny]| center.clone() + vec2(F::from(nx) * rx.clone(), F::from(ny) * ry.clone()))
}
