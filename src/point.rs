use std::ops::MulAssign;

use crate::plane::Plane;
use gmath::kvec::KVec;
use gmath::vec4::ProjVec4;
use num_traits::{NumAssign, Signed};

#[derive(Copy, Clone, Debug)]
pub struct Point<F> {
    pub inner: ProjVec4<F>,
}

impl<F> PartialEq for Point<F>
where
    F: Copy + Clone + Signed + NumAssign + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x().clone() * other.w().clone() == other.x().clone() * self.w().clone()
            && self.y().clone() * other.w().clone() == other.y().clone() * self.w().clone()
            && self.z().clone() * other.w().clone() == other.z().clone() * self.w().clone()
    }
}

impl<F> Eq for Point<F> where F: Copy + Clone + Signed + NumAssign + PartialEq {}

impl<F> PartialOrd for Point<F>
where
    F: Copy + Clone + Signed + NumAssign + Ord + Eq,
{
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<F> Ord for Point<F>
where
    F: Copy + Clone + Signed + NumAssign + Ord + Eq,
{
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let ord = (self.x().clone() * other.w().clone())
            .cmp(&(other.x().clone() * self.w().clone()))
            .then((self.y().clone() * other.w().clone()).cmp(&(other.y().clone() * self.w().clone())))
            .then((self.z().clone() * other.w().clone()).cmp(&(other.z().clone() * self.w().clone())));
        if self.w().signum() * other.w().signum() >= F::zero() {
            ord
        } else {
            ord.reverse()
        }
    }
}

impl<F> Point<F>
where
    F: Copy + Clone + Signed + NumAssign,
{
    #[inline]
    pub fn x(&self) -> &F {
        self.inner.x()
    }

    #[inline]
    pub fn y(&self) -> &F {
        self.inner.y()
    }

    #[inline]
    pub fn z(&self) -> &F {
        self.inner.z()
    }

    #[inline]
    pub fn w(&self) -> &F {
        self.inner.w()
    }

    pub fn new(x: F, y: F, z: F, w: F) -> Point<F> {
        Point {
            inner: ProjVec4::new([x, y, z, w]),
        }
    }

    pub fn from_projvec4(projvec: ProjVec4<F>) -> Point<F> {
        Point { inner: projvec }
    }

    /// classify self with respect to the plane:
    /// returns:
    /// 0 if self is contained in plane
    /// 1 if self is above the plane
    /// -1 if self is below the plane
    pub fn classify(&self, plane: &Plane<F>) -> F {
        let plane_left_complement = plane.inner.left_complement();
        let geom_norm_squared = self.inner.dot(plane_left_complement) - self.inner.antidot(plane_left_complement); // TODO: check general correctness of formula
        geom_norm_squared.signum() * self.w().signum()
    }

    // returns [e2e3, e1e3, e1e2, e4e1, e4e2, e4e3]
    pub fn wedge(&self, other: &Point<F>) -> Line<F> {
        Line {
            inner: self.inner.wedge(other.inner),
        }
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Line<F> {
    inner: KVec<F, 2, 3, 0, 1>,
}

impl<F> Line<F>
where
    F: Copy + Clone + Signed + NumAssign,
{
    pub fn wedge(&self, other: &Point<F>) -> Plane<F> {
        let inner_plane = self.inner.wedge(other.inner);
        Plane { inner: inner_plane }
    }

    pub fn meet_plane(&self, f: &Plane<F>) -> Point<F> {
        let new_point_inner = self.inner.antiwedge(f.inner);
        Point { inner: new_point_inner }
    }
}
