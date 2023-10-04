use crate::linalg::det3;
use crate::point::Point;
use gmath::vec3::Vec3;
use num_traits::{AsPrimitive, NumAssign, NumAssignOps, PrimInt, Signed};
use std::ops::Mul;

/// planese are stored with integer coefficients with x * e1 + y *e2 + z * e3 + w = 0
/// where (x, y, z) is some vector normal to the plane
/// w = (x*x0, y*y0, z*z0) for some point (x0, y0, z0) on the plane
/// TODO: does this correspond to the coefficients in in 4d pga?
#[derive(Copy, Clone, Debug, Default)]
pub struct Plane<F> {
    pub x: F, // e4e3e2
    pub y: F, // e4e3e1
    pub z: F, // e4e1e2
    pub w: F, // e3e2e1
}

impl<F> PartialEq for Plane<F>
where
    F: Copy + Mul<Output = F> + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x * other.w == other.x * self.w
            && self.y * other.w == other.y * self.w
            && self.z * other.w == other.z * self.w
    }
}

impl<F> Eq for Plane<F> where F: Copy + Mul<Output = F> + PartialEq {}

impl<F> Plane<F>
where
    F: PrimInt + Signed + NumAssignOps,
{
    pub fn new(x: F, y: F, z: F, w: F) -> Plane<F> {
        Plane { x, y, z, w }
    }

    pub fn from_n_and_r0(n: Vec3<F>, r0: Vec3<F>) -> Plane<F> {
        let w = -(n.x() * r0.x() + n.y() * r0.y() + n.z() * r0.z()); // w = -(n dot r0);
        Plane::new(n.x(), n.y(), n.z(), w)
    }

    pub fn normal(&self) -> (F, F, F) {
        (self.x, self.y, self.z)
    }

    pub fn from_n_and_r0_float<K>(n: Vec3<K>, r0: Vec3<K>) -> Plane<F>
    where
        F: 'static,
        K: Copy + Clone + NumAssign + Signed + AsPrimitive<F>,
    {
        let x = n.x().as_();
        let y = n.y().as_();
        let z = n.z().as_();
        let w = -n.dot(r0).as_();
        Plane { x, y, z, w }
    }

    pub fn inverse(&self) -> Plane<F> {
        Plane::new(-self.x, -self.y, -self.z, -self.w)
    }

    pub fn mirror_x(&mut self) {
        self.x = -self.x;
    }

    pub fn mirror_y(&mut self) {
        self.y = -self.y;
    }

    pub fn mirror_z(&mut self) {
        self.z = -self.z;
    }

    pub fn swap_x_y(&mut self) {
        (self.x, self.y) = (self.y, self.x);
    }

    pub fn swap_x_z(&mut self) {
        (self.x, self.z) = (self.z, self.x);
    }

    pub fn swap_y_z(&mut self) {
        (self.y, self.z) = (self.z, self.y);
    }

    pub fn translate(&mut self, x: F, y: F, z: F) {
        let w = -(self.x * x + self.y * y + self.z * z);
        self.w = self.w + w;
    }

    /// Returns true if the three planes are linear dependent; false otherwise
    pub fn linear_dependent(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> bool {
        det3(
            p.x, p.y, p.z, //
            q.x, q.y, q.z, //
            r.x, r.y, r.z,
        ) == F::zero()
    }

    /// Returns the intersection point of three planes in homogenous coordinates without normalizing w
    pub fn intersect(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> Point<F> {
        // Coords are calculated by Cramer's rule, whithout applying the division yet but saving the divisor in the w coordinate
        //
        // xi = |(np, nq, nr)T|
        // where the ith column is replaced by -(p.w, q.w, r.w)
        let x1 = det3(
            -p.w, p.y, p.z, //
            -q.w, q.y, q.z, //
            -r.w, r.y, r.z,
        );
        let x2 = det3(
            p.x, -p.w, p.z, //
            q.x, -q.w, q.z, //
            r.x, -r.w, r.z,
        );
        let x3 = det3(
            p.x, p.y, -p.w, //
            q.x, q.y, -q.w, //
            r.x, r.y, -r.w,
        );
        let x4 = det3(
            p.x, p.y, p.z, //
            q.x, q.y, q.z, //
            r.x, r.y, r.z,
        );
        Point::new(x1, x2, x3, x4)
    }

    /// TODO: orientation???
    pub fn perpendicular_plane_containing_points(&self, x: &Point<F>, y: &Point<F>) -> Plane<F> {
        let f = self;
        let l = x.wedge(&y);
        Plane {
            x: (l.vz * f.y - l.vy * f.z + l.mx * f.w),  // e4e2e3
            y: (l.vx * f.z - l.vz * f.x + l.my * f.w),  // e4e3e1
            z: (l.vy * f.x - l.vx * f.y + l.mz * f.w),  // e4e1e2
            w: -(l.mx * f.x + l.my * f.y + l.mz * f.z), // e3e2e1
        }
    }
}
