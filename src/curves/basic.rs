use crate::bsp::BspTree2D;
use crate::primitives_2d::Point2D;
use crate::trait_aliases::OrderedField;
use gmath::vec2::Vec2;
use num_traits::{Float, FloatConst, NumAssignRef, NumRef, Signed};
use std::collections::BTreeMap;

/// Note: only works for simply-connected shape
pub fn simply_connected_curve_from_bsp_tree_2d<F>(tree: &BspTree2D<F>) -> Vec<Point2D<F>>
where
    F: OrderedField,
{
    let mut edges = BTreeMap::new();
    for boundary_line_segment in tree.boundary_line_segments() {
        let mut points = boundary_line_segment.points;
        assert!(points.len() == 2);
        let mut a = points.pop_first().unwrap();
        a.inner *= a.w().signum(); // positive w is needed for correct oriantation of a.wedge(&b)... why?
        let mut b = points.pop_first().unwrap();
        b.inner *= b.w().signum();

        // check if a -> b is in same direction as ccw line segment
        let boundary_line = boundary_line_segment.hyperplane.inner.right_complement();
        let normal_ab = a.wedge(&b).inner.right_complement();
        if normal_ab.dot(boundary_line).signum() >= F::zero() {
            edges.insert(b, a); // TODO: why does this need to be reverted?
        } else {
            edges.insert(a, b);
        }
    }

    let mut points = Vec::with_capacity(edges.len() + 3);
    let (_first, mut next) = edges.pop_first().unwrap();
    points.push(next.clone());
    while let Some(val) = edges.remove(&next) {
        points.push(val.clone());
        next = val;
    }

    if points.len() < 3 {
        return points;
    }

    points.push(points[0].clone());
    points.push(points[1].clone());

    // remove colinear points.
    points
        .windows(3)
        .filter_map(|window| {
            let prev = &window[0];
            let current = &window[1];
            let next = &window[2];
            if prev.inner.wedge(current.inner.clone()).wedge(next.inner.clone()).coefs[0] != F::zero() {
                Some(current.clone())
            } else {
                None
            }
        })
        .collect()
}

// points on a circle, counterclockwise
pub fn iter_circle_curve<F>(start_dir: Vec2<F>, r: F, n_corners: usize) -> impl Iterator<Item = Vec2<F>>
where
    F: NumRef + NumAssignRef + Signed + Float + FloatConst,
{
    let n_corners_f = F::from(n_corners).unwrap();
    assert!(n_corners > 0);
    (0..n_corners).map(move |index| {
        let angle = F::TAU() * F::from(index).unwrap() / n_corners_f;
        let r = start_dir.rotate(angle) * r;
        r
    })
}
