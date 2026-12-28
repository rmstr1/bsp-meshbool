use crate::trait_aliases::Field;
use clifmath::{Motor3, Vec2, vec2};
use std::f64::consts::TAU;

pub fn circle_curve(
    center: Vec2<f64>,
    start_vector: Vec2<f64>,
    r: f64,
    n_points: usize,
) -> impl Iterator<Item = Vec2<f64>> {
    let up_vector = vec2(-*start_vector.y(), *start_vector.x());
    (0..n_points).map(move |index| {
        let phi = TAU * (index as f64 / n_points as f64);
        let x = phi.cos();
        let y = phi.sin();
        center + (start_vector * x + up_vector * y) * r
    })
}

/// quarter circle curve, counterclockwise in positive quadrant
pub fn quarter_circle_curve(center: Vec2<f64>, r: f64, n_segments: usize) -> impl Iterator<Item = Vec2<f64>> {
    let x_axis = vec2(1.0, 0.0);
    let y_axis = vec2(0.0, 1.0);

    [center, center + x_axis * r]
        .into_iter()
        .chain((1..n_segments).map(move |index| {
            let phi = (TAU / 4.0) * (index as f64 / n_segments as f64);
            let x = phi.cos();
            let y = phi.sin();
            center + (x_axis * x + y_axis * y) * r
        }))
        .chain(std::iter::once(center + y_axis * r))
}

/// counterclockwise circle segment with angle theta from start to end
pub fn circle_segment_curve(
    start: Vec2<f64>,
    end: Vec2<f64>,
    theta: f64,
    n_segments: usize,
) -> impl Iterator<Item = Vec2<f64>> {
    let identity_motor = Motor3::identity();
    let rotation = Motor3::from_center_and_angle(start, theta);
    let translation = Motor3::from_translation_vector(end - start);
    let full_motor = translation.antigprod(&rotation);

    let start_projvec = start.with_w(1.0);

    std::iter::once(start)
        .chain((1..n_segments).map(move |index| {
            let motor = identity_motor.lerp(&full_motor, index as f64 / n_segments as f64);
            motor.transform_kvec(start_projvec).project_to_vec2()
        }))
        .chain(std::iter::once(end))
}

pub fn circle_segment_curve_from_sagitta(
    start: Vec2<f64>,
    end: Vec2<f64>,
    sagitta: f64,
    n_segments: usize,
) -> impl Iterator<Item = Vec2<f64>> {
    let chord = (start - end).norm();
    let radius = sagitta / 2.0 + chord.powi(2) / (sagitta * 8.0);
    let angle = 2.0 * (1.0 - sagitta / radius).acos();
    circle_segment_curve(start, end, angle, n_segments)
}

/// counterclockwise circle segment curve from start to end, where the arc center lies the line y = 0 or x=0, depending on aspec of x/y
pub fn aa_circle_segment_curve(start: Vec2<f64>, end: Vec2<f64>, n_segments: usize) -> impl Iterator<Item = Vec2<f64>> {
    let width = *(start - end).x();
    let height = *(end - start).y();
    let sagitta = width.min(height);
    let half_chord = width.max(height);
    let radius = sagitta / 2.0 + half_chord.powi(2) / (2.0 * sagitta);
    let angle = (half_chord / radius).asin();
    circle_segment_curve(start, end, angle, n_segments)
}

/// counterclockwise circle segment curve from start to end, where the arc center lies on the line through the start point along the start_normal
pub fn circle_segment_curve_and_crossing_point_from_start_normal(
    start: Vec2<f64>,
    end: Vec2<f64>,
    start_normal: Vec2<f64>,
    n_segments: usize,
) -> (impl Iterator<Item = Vec2<f64>>, Vec2<f64>) {
    let sagitta_line = start.with_w(1.0).wedge((start + start_normal).with_w(1.0));
    let crossing_point = end.with_w(1.0).project_onto_line(sagitta_line).project_to_vec2(); // crossing point of sagitta and chord
    let sagitta = (start - crossing_point).norm();
    let half_chord = (start - crossing_point).norm();
    let radius = sagitta / 2.0 + half_chord.powi(2) / (2.0 * sagitta);
    let angle = (half_chord / radius).asin();
    (circle_segment_curve(start, end, angle, n_segments), crossing_point)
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

fn box_corner_normals_base_centered<F>() -> [[F; 2]; 4]
where
    F: Field,
{
    [
        [F::one(), F::zero()],
        [F::one(), F::one()],
        [-F::one(), F::one()],
        [-F::one(), F::zero()],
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

pub fn aa_square_base_centered_curve<F>(center: Vec2<F>, rx: F, height: F) -> impl Iterator<Item = Vec2<F>>
where
    F: Field,
{
    box_corner_normals_base_centered()
        .into_iter()
        .map(move |[nx, ny]| center.clone() + vec2(F::from(nx) * rx.clone(), F::from(ny) * height.clone()))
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
    use super::*;

    #[test]
    fn test_segment_curve() {
        let a = vec2(2.0, 1.0);
        let b = vec2(1.0, 2.0);

        let curve_straight: Vec<_> = circle_segment_curve(a, b, 0.0, 2).collect();
        assert!(curve_straight[1].is_close(Vec2::splat(1.5), 0.0001));

        let curve_straight: Vec<_> = circle_segment_curve(a, b, TAU / 4.0, 2).collect();
        assert!(curve_straight[1].is_close(Vec2::splat(1.0 + (TAU / 8.0).sin()), 0.0001));
    }
}
