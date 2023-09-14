use crate::plane::Plane;
use num_traits::{PrimInt, Signed};
use std::hash::{Hash, Hasher};
use std::ops::{Div, Rem};

#[derive(Copy, Clone, Debug, Default)]
pub struct Point<F> {
    pub x: F,
    pub y: F,
    pub z: F,
    pub w: F,
}

impl<F> PartialEq for Point<F>
where
    F: Copy + Div<Output = F> + Rem<Output = F> + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x / self.w == other.x / other.w
            && self.x % self.w == other.x % other.w
            && self.y / self.w == other.y / other.w
            && self.y % self.w == other.y % other.w
            && self.z / self.w == other.z / other.w
            && self.z % self.w == other.z % other.w
    }
}

impl<F> Eq for Point<F> where F: Copy + Div<Output = F> + Rem<Output = F> + PartialEq {}

// manually implement Hash so hashes are equal if points are equal.
impl<F> Hash for Point<F>
where
    F: Copy + Div<Output = F> + Rem<Output = F> + Hash,
{
    fn hash<H>(&self, state: &mut H)
    where
        H: Hasher,
    {
        [
            self.x / self.w,
            self.x % self.w,
            self.y / self.w,
            self.y % self.w,
            self.z / self.w,
            self.z % self.w,
        ]
        .hash(state)
    }
}

impl<F> Point<F>
where
    F: PrimInt + Signed,
{
    pub fn new(x: F, y: F, z: F, w: F) -> Point<F> {
        Point { x, y, z, w }
    }

    pub fn dot_plane(&self, plane: &Plane<F>) -> F {
        self.x * plane.a + self.y * plane.b + self.z * plane.c + self.w * plane.d
    }

    /// classify self with respect to the plane:
    /// returns:
    /// 0 if self is contained in plane
    /// 1 if self is above the plane
    /// -1 if self is below the plane
    pub fn classify(&self, plane: &Plane<F>) -> F {
        self.dot_plane(plane).signum() * self.w.signum()
    }
}
