use super::curves_2d;
use crate::trait_aliases::OrderedField;
use crate::{bsp::BspTree2D, primitives::Line2D};
use gmath::{vec2, ProjVec3, Vec2};
use num_integer::Integer;

fn vec2_to_projvec_rounded<F>(point: Vec2<f64>) -> ProjVec3<F>
where
    F: OrderedField + Integer + From<i128>,
{
    ProjVec3::new([
        F::from((*point.x()).round() as i128),
        F::from((*point.y()).round() as i128),
        F::one(),
    ])
}

pub fn circle<F>(center: Vec2<f64>, up_vector: Vec2<f64>, r: f64, n_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    if n_points < 3 {
        return BspTree2D::empty(F::from(r_bb));
    }

    let points: Vec<_> = curves_2d::circle_curve(center, up_vector, r, n_points)
        .map(vec2_to_projvec_rounded)
        .collect();

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}

pub fn circle_segment_from_sagitta<F>(
    start: Vec2<f64>,
    end: Vec2<f64>,
    sagitta: f64,
    n_segments: usize,
    r_bb: i128,
) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let chord = (start - end).norm();
    let radius = sagitta / 2.0 + chord.powi(2) / (sagitta * 8.0);
    let angle = 2.0 * (1.0 - sagitta / radius).acos();
    circle_segment(start, end, angle, n_segments, r_bb)
}

/// ccw, circle through a and b suxh that the circle center lies on the y value as a., e.g. for pointed arch with given height
pub fn aa_circle_segment<F>(start: Vec2<f64>, end: Vec2<f64>, n_segments: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let width = *(end - start).x();
    let height = *(end - start).y();
    let radius = height.powi(2) / width + width / 4.0; // TODO: 1 +- u?
    let angle = (height / radius).asin();
    circle_segment(start, end, angle, n_segments, r_bb)
}

pub fn circle_segment<F>(start: Vec2<f64>, end: Vec2<f64>, theta: f64, n_segments: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    if n_segments < 2 {
        return BspTree2D::empty(F::from(r_bb));
    }

    let points: Vec<_> = curves_2d::circle_segment_curve(start, end, theta, n_segments)
        .map(vec2_to_projvec_rounded)
        .collect();

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}

pub fn aa_ellipsis<F>(
    center: Vec2<f64>,
    up_vector: Vec2<f64>,
    rx: f64,
    ry: f64,
    n_points: usize,
    r_bb: i128,
) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let r_min = rx.min(ry);
    let skew = if rx > ry {
        vec2(rx / ry, 1.0)
    } else {
        vec2(1.0, ry / rx)
    };

    let points: Vec<_> = curves_2d::circle_curve(vec2(0.0, 0.0), up_vector, r_min, n_points)
        .map(|circle_point| {
            let point = circle_point * skew + center;
            vec2_to_projvec_rounded(point)
        })
        .collect();

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}

pub fn aa_quarter_ellipsis<F>(center: Vec2<f64>, rx: f64, ry: f64, n_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let r_min = rx.min(ry);
    let skew = if rx > ry {
        vec2(rx / ry, 1.0)
    } else {
        vec2(1.0, ry / rx)
    };

    let points: Vec<_> = curves_2d::quarter_circle_curve(vec2(0.0, 0.0), r_min, n_points)
        .map(|circle_point| {
            let point = circle_point * skew + center;
            vec2_to_projvec_rounded(point)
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

pub fn aa_square_base_centered<F>(center: Vec2<i128>, rx: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let points: Vec<_> = curves_2d::aa_square_base_centered_curve(center, rx, height)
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
