use crate::plane::Plane;
use num_traits::{PrimInt, Signed};

#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct Point<F>
where
    F: PrimInt + Signed + std::hash::Hash,
{
    pub x: F,
    pub y: F,
    pub z: F,
    pub w: F,
}

impl<F> Point<F>
where
    F: PrimInt + Signed + std::hash::Hash,
{
    pub fn new(x: F, y: F, z: F, w: F) -> Point<F> {
        Point { x, y, z, w }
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
