use crate::plane::Plane;
use num_traits::{PrimInt, Signed};

/// point in homogenous coordinates
/// such that classify reduces to sgn(dot(plane, point)) * sgn(w)
///
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct HomPoint<F>
where
    F: PrimInt + Signed,
{
    pub x: F,
    pub y: F,
    pub z: F,
    pub w: F,
}

impl<F> HomPoint<F>
where
    F: PrimInt + Signed,
{
    pub fn new(x: F, y: F, z: F, w: F) -> HomPoint<F> {
        HomPoint { x, y, z, w }
    }

    pub fn dot_plane(self, plane: Plane<F>) -> F {
        self.x * plane.a + self.y * plane.b + self.z * plane.c + self.w * plane.d
    }

    /// classify self with respect to the plane:
    /// returns:
    /// 0 if self is contained in plane are coplanar;
    /// 1 if self is above the plane, with up direction given by the right hand rule
    /// -1 if self is below the plane, with up direction given by the right hand rule
    pub fn classify(self, plane: Plane<F>) -> F {
        self.dot_plane(plane).signum() * self.w.signum()
    }
}
