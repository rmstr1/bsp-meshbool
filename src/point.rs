use crate::plane::Plane;
use num_traits::{PrimInt, Signed};
use std::ops::Mul;

#[derive(Copy, Clone, Debug, Default)]
pub struct Point<F> {
    pub x: F,
    pub y: F,
    pub z: F,
    pub w: F,
}

impl<F> PartialEq for Point<F>
where
    F: Copy + Clone + Mul<Output = F> + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x * other.w == other.x * self.w
            && self.y * other.w == other.y * self.w
            && self.z * other.w == other.z * self.w
    }
}

impl<F> Eq for Point<F> where F: Copy + Clone + Mul<Output = F> + PartialEq {}

impl<F> PartialOrd for Point<F>
where
    F: PrimInt + Signed,
{
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<F> Ord for Point<F>
where
    F: PrimInt + Signed,
{
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let ord = (self.x * other.w)
            .cmp(&(other.x * self.w))
            .then((self.y * other.w).cmp(&(other.y * self.w)))
            .then((self.z * other.w).cmp(&(other.z * self.w)));
        if self.w.signum() * other.w.signum() >= F::zero() {
            ord
        } else {
            ord.reverse()
        }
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
        self.x * plane.x + self.y * plane.y + self.z * plane.z + self.w * plane.w
    }

    /// classify self with respect to the plane:
    /// returns:
    /// 0 if self is contained in plane
    /// 1 if self is above the plane
    /// -1 if self is below the plane
    pub fn classify(&self, plane: &Plane<F>) -> F {
        self.dot_plane(plane).signum() * self.w.signum()
    }

    // returns [e2e3, e1e3, e1e2, e4e1, e4e2, e4e3]
    pub fn wedge(&self, q: &Point<F>) -> Line<F> {
        let p = self;
        Line {
            mx: (p.y * q.z - p.z * q.y),  // e2e3
            my: -(p.x * q.z - p.z * q.x), // e3e1
            mz: (p.x * q.y - p.y * q.x),  // e1e2
            vx: p.w * q.x - p.x * q.w,    // e4e1
            vy: p.w * q.y - p.y * q.w,    // e4e2
            vz: p.w * q.z - p.z * q.w,    // e4e3
        }
    }
}

#[derive(Copy, Clone, Debug, Default)]
pub struct Line<F> {
    pub mx: F,
    pub my: F,
    pub mz: F,
    pub vx: F,
    pub vy: F,
    pub vz: F,
}

impl<F> Line<F>
where
    F: PrimInt + Signed,
{
    pub fn wedge(&self, p: &Point<F>) -> Plane<F> {
        let l = self;
        Plane {
            x: (l.vy * p.z - l.vz * p.y + l.mx * p.w),  // e4e2e3
            y: (l.vz * p.x - l.vx * p.z + l.my * p.w),  // e4e3e1
            z: (l.vx * p.y - l.vy * p.x + l.mz * p.w),  // e4e1e2
            w: -(l.mx * p.x + l.my * p.y + l.mz * p.z), // e3e2e1
        }
    }

    pub fn meet_plane(&self, f: &Plane<F>) -> Point<F> {
        let l = self;
        Point {
            x: (l.my * f.z - l.mz * f.y + l.vx * f.w),  // e1
            y: (l.mz * f.x - l.mx * f.z + l.vy * f.w),  // e2
            z: (l.mx * f.y - l.my * f.x + l.vz * f.w),  // e3
            w: -(l.vx * f.x + l.vy * f.y + l.vz * f.z), // e4
        }
    }
}
