use crate::plane::Plane;

/// point in homogenous coordinates
/// such that classify reduces to sgn(dot(plane, point)) * sgn(w)
///
/// Based on:
/// Fast Exact Booleans for Iterated CSG using Octree-Embedded BSPs
/// https://arxiv.org/abs/2103.02486
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct HomPoint {
    pub x: i64,
    pub y: i64,
    pub z: i64,
    pub w: i64,
}

impl HomPoint {
    pub fn new(x: i64, y: i64, z: i64, w: i64) -> HomPoint {
        HomPoint { x, y, z, w }
    }

    pub fn dot_plane(self, plane: Plane) -> i64 {
        self.x * plane.a + self.y * plane.b + self.z * plane.c + self.w * plane.d
    }

    /// classify self with respect to the plane:
    /// returns:
    /// 0 if self is contained in plane are coplanar;
    /// 1 if self is above the plane, with up direction given by the right hand rule
    /// -1 if self is below the plane, with up direction given by the right hand rule
    pub fn classify(self, plane: Plane) -> i64 {
        self.dot_plane(plane).signum() * self.w.signum()
    }
}
