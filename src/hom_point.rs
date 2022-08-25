use crate::plane::Plane;

/// point in homogenous coordinates
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct HomPoint(pub i64, pub i64, pub i64, pub i64);

impl HomPoint {
    /// TODO: is thios the correct scalar product?
    pub fn dot_plane(self, plane: Plane) -> i64 {
        self.0 * plane.a + self.1 * plane.b + self.2 * plane.c + self.3 * plane.d
    }

    /// classify self with respect to the plane:
    /// returns:
    /// 0 if self is contained in plane are coplanar;
    /// 1 if self is above the plane, with up direction given by the right hand rule
    /// -1 if self is below the plane, with up direction given by the right hand rule
    ///
    /// Based on:
    /// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
    /// https://arxiv.org/abs/2103.02486
    pub fn classify(self, plane: Plane) -> i64 {
        self.dot_plane(plane).signum() * self.3.signum()
    }
}
