use std::f64::consts::TAU;

use super::curves_2d;
use crate::trait_aliases::OrderedField;
use crate::{bsp::BspTree2D, primitives::Line2D};
use clifmath::{vec2, Vec2};
use num_integer::Integer;

pub fn circle<F>(center: Vec2<f64>, up_vector: Vec2<f64>, r: f64, n_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    BspTree2D::from_f64_verts(curves_2d::circle_curve(center, up_vector, r, n_points), F::from(r_bb))
}

pub fn circle_segment<F>(start: Vec2<f64>, end: Vec2<f64>, theta: f64, n_segments: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    if n_segments < 2 {
        return BspTree2D::empty(F::from(r_bb));
    }

    BspTree2D::from_f64_verts(
        curves_2d::circle_segment_curve(start, end, theta, n_segments),
        F::from(r_bb),
    )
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
    BspTree2D::from_f64_verts(
        curves_2d::circle_segment_curve_from_sagitta(start, end, sagitta, n_segments),
        F::from(r_bb),
    )
}

/// counterclockwise circle segment curve from start to end, where the arc center lies the line y = start.y
pub fn aa_circle_segment<F>(start: Vec2<f64>, end: Vec2<f64>, n_segments: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    BspTree2D::from_f64_verts(
        curves_2d::aa_circle_segment_curve(start, end, n_segments),
        F::from(r_bb),
    )
}

/// counterclockwise circle segment curve from start to end, where the arc center lies on the line through the start point along the start_normal
pub fn circle_segment_from_start_normal<F>(
    start: Vec2<f64>,
    end: Vec2<f64>,
    start_normal: Vec2<f64>,
    n_segments: usize,
    r_bb: i128,
) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let (verts, _crossing_point) =
        curves_2d::circle_segment_curve_and_crossing_point_from_start_normal(start, end, start_normal, n_segments);
    BspTree2D::from_f64_verts(verts, F::from(r_bb))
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

    let points = curves_2d::circle_curve(vec2(0.0, 0.0), up_vector, r_min, n_points)
        .map(|circle_point| circle_point * skew + center);
    BspTree2D::from_f64_verts(points, F::from(r_bb))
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

    let points = curves_2d::quarter_circle_curve(vec2(0.0, 0.0), r_min, n_points)
        .map(|circle_point| circle_point * skew + center);
    BspTree2D::from_f64_verts(points, F::from(r_bb))
}

pub fn base_centered_half_ellipsis<F>(w: f64, h: f64, n_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    BspTree2D::from_f64_verts(
        curves_2d::circle_segment_curve(vec2(0.0, 0.0), vec2(0.0, h), TAU / 2.0, n_points)
            .map(|pt| pt * vec2(2.0 * w / h, 1.0)),
        F::from(r_bb),
    )
}

pub fn aa_square<F>(center: Vec2<i128>, rx: i128, ry: i128, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    BspTree2D::from_i128_verts(curves_2d::aa_square_curve(center, rx, ry), F::from(r_bb))
}

pub fn aa_square_base_centered<F>(center: Vec2<i128>, rx: i128, height: i128, r_bb: i128) -> BspTree2D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    BspTree2D::from_i128_verts(
        curves_2d::aa_square_base_centered_curve(center, rx, height),
        F::from(r_bb),
    )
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
