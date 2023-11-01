use crate::bsp_tree_2d::BspTree2D;
use crate::primitives_2d::Point2D;
use gmath::vec2::Vec2;
use num_traits::{Float, FloatConst, NumAssignRef, NumRef, One, Signed, Zero};
use std::collections::BTreeMap;

/// Note: only works for simply-connected shape
pub fn simply_connected_curve_from_bsp_tree_2d<F>(tree: &BspTree2D<F>) -> Vec<Point2D<F>>
where
    F: Clone + NumRef + NumAssignRef + Signed + Zero + One + PartialOrd + Ord + Eq + std::fmt::Debug,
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

    let mut points = Vec::with_capacity(edges.len() + 1);
    let (first, mut next) = edges.pop_first().unwrap();
    points.push(first);
    points.push(next.clone());
    while let Some(val) = edges.remove(&next) {
        points.push(val.clone());
        next = val;
    }

    points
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

// 3D curves
// TODO: b-spline, bezier, rational bezier, nurbs

// https://www.codeproject.com/Articles/1095142/Generate-and-understand-NURBS-curves
// The NURBS Book
// https://link.springer.com/book/10.1007/978-3-642-97385-7

//N_i_p(u)
//P: degree of polynomial
//i: current index into knot vector
//u: value of the current curve point
pub fn b_spline_basis<F, const P: usize>(i: usize, knots: &[F], u: F) -> F
where
    F: Float,
    [(); P + 1]:,
{
    let mut ns = [F::zero(); P + 1];
    let mut saved;
    let mut temp;

    // special cases
    let m = knots.len() - 1;
    if (i == 0 && u == knots[0]) || (i == (m - P - 1) && u == knots[m]) {
        return F::one();
    }

    // finite support
    if u < knots[i] || u >= knots[i + P + 1] {
        return F::zero();
    }

    // initialize zeroth degree functions
    for j in 0..=P {
        if u >= knots[i + j] && u < knots[i + j + 1] {
            ns[j] = F::one();
        } else {
            ns[j] = F::zero();
        }
    }

    // compute triangular table
    for k in 1..=P {
        if ns[0] == F::zero() {
            saved = F::zero();
        } else {
            saved = ((u - knots[i]) * ns[0]) / (knots[i + k] - knots[i]);
        }

        for j in 0..=(P - k) {
            let left = knots[i + j + 1];
            let right = knots[i + j + k + 1];

            if ns[j + 1] == F::zero() {
                ns[j] = saved;
                saved = F::zero();
            } else {
                temp = ns[j + 1] / (right - left);
                ns[j] = saved + (right - u) * temp;
                saved = (u - left) * temp;
            }
        }
    }

    return ns[0];
}
