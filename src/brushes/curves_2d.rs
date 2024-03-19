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

/// draw a curve from start to end with n_segments equidistant segments;
/// circular, elliptic or straight (parabolic?, hyperbolic?), depending on the angle of the start/end normal vectors.
/// i.e. straight if the normal vectors align,
/// circular if the distance from the points and the intersection of their normal vectors is equel for both points,
/// elliptic if that distance is not equal
pub fn segment_curve(
    start: Vec2<f64>,
    start_normal: Vec2<f64>,
    end: Vec2<f64>,
    end_normal: Vec2<f64>,
    n_segments: usize,
) -> impl Iterator<Item = Vec2<f64>> {
    let identity_motor = Motor3::identity();

    let theta_ccw = end_normal.atan2() - start_normal.atan2();
    let rotation = Motor3::from_center_and_angle(start, theta_ccw);
    let translation = Motor3::from_translation_vector(end - start);
    let full_motor = translation.antigprod(&rotation);

    let start_projvec = start.with_w(1.0);

    let mut points = vec![start];
    points.extend((1..n_segments).map(move |index| {
        let motor = identity_motor.lerp(&full_motor, index as f64 / n_segments as f64);
        motor.transform_kvec(start_projvec).project_to_vec2()
    }));

    points.push(end);

    points.into_iter()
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

#[cfg(test)]
mod tests {
    use std::f64::consts::TAU;

    use super::*;
    #[test]
    fn test_segment_curve() {
        let a = vec2(1.0, 0.0);
        let a_normal = vec2(1.0, 0.0).normalize();
        let b = vec2(0.0, 1.0);
        let b_normal_straight = vec2(1.0, 0.0).normalize();
        let b_normal_circular = vec2(0.0, 1.0).normalize();

        let curve_straight: Vec<_> = segment_curve(a, a_normal, b, b_normal_straight, 2).collect();
        assert!(curve_straight[1].is_close(Vec2::splat(0.5), 0.0001));

        let curve_straight: Vec<_> = segment_curve(a, a_normal, b, b_normal_circular, 2).collect();
        assert!(curve_straight[1].is_close(Vec2::splat((TAU / 8.0).sin()), 0.0001));
    }
}
