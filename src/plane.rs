use crate::linalg::det3;
use crate::point::Point;
use gmath::vec3::Vec3;
use num_traits::{AsPrimitive, NumAssign, PrimInt, Signed};
use std::hash::{Hash, Hasher};
use std::ops::Mul;

/// planese are stored with integer coefficients with ax + by + cz + d = 0
/// where (a, b, c) is some vector normal to the plane
/// d = (a*x0, b*y0, c*z0) for some point (x0, y0, z0) on the plane
#[derive(Copy, Clone, Debug, Default)]
pub struct Plane<F> {
    pub a: F,
    pub b: F,
    pub c: F,
    pub d: F,
}

/// coplanar planes are equal
impl<F> PartialEq for Plane<F>
where
    F: Copy + Mul<Output = F> + PartialEq,
{
    // TODO:: compare div_euclid and rem_euclid?
    fn eq(&self, other: &Self) -> bool {
        self.a * self.d == other.a * other.d
            && self.b * self.d == other.b * other.d
            && self.c * self.d == other.c * other.d
    }
}

impl<F> Eq for Plane<F> where F: Copy + Mul<Output = F> + PartialEq {}

/// hashes of coplanar planes are equal
impl<F> Hash for Plane<F>
where
    F: Copy + Mul<Output = F> + Hash,
{
    fn hash<H>(&self, state: &mut H)
    where
        H: Hasher,
    {
        [self.a * self.d, self.b * self.d, self.c * self.d].hash(state)
    }
}

impl<F> Plane<F>
where
    F: PrimInt + Signed,
{
    pub fn new(a: F, b: F, c: F, d: F) -> Plane<F> {
        Plane { a, b, c, d }
    }

    pub fn from_n_and_r0(n: (F, F, F), r0: (F, F, F)) -> Plane<F> {
        let d = -(n.0 * r0.0 + n.1 * r0.1 + n.2 * r0.2); // d = -(n dot r0);
        Plane::new(n.0, n.1, n.2, d)
    }

    pub fn normal(&self) -> (F, F, F) {
        (self.a, self.b, self.c)
    }

    pub fn from_n_and_r0_vec3<K>(n: Vec3<K>, r0: Vec3<K>) -> Plane<F>
    where
        F: 'static,
        K: Copy + Clone + NumAssign + Signed + AsPrimitive<F>,
    {
        let a = n.x().as_();
        let b = n.y().as_();
        let c = n.z().as_();
        let d = -n.dot(r0).as_();
        Plane { a, b, c, d }
    }

    pub fn inverse(&self) -> Plane<F> {
        Plane::new(-self.a, -self.b, -self.c, -self.d)
    }

    pub fn translate(&mut self, x: F, y: F, z: F) {
        let d = -(self.a * x + self.b * y + self.c * z);
        self.d = self.d + d;
    }

    /// Returns true if the three planes are linear dependent; false otherwise
    pub fn linear_dependent(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> bool {
        det3(
            p.a, p.b, p.c, //
            q.a, q.b, q.c, //
            r.a, r.b, r.c,
        ) == F::zero()
    }

    /// Returns the intersection point of three planes in homogenous coordinates without normalizing w
    pub fn intersect(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> Point<F> {
        // Coords are calculated by Cramer's rule, whithout applying the division yet but saving the divisor in the w coordinate
        //
        // xi = |(np, nq, nr)T|
        // where the ith column is replaced by -(p.d, q.d, r.d)
        let x1 = det3(
            -p.d, p.b, p.c, //
            -q.d, q.b, q.c, //
            -r.d, r.b, r.c,
        );
        let x2 = det3(
            p.a, -p.d, p.c, //
            q.a, -q.d, q.c, //
            r.a, -r.d, r.c,
        );
        let x3 = det3(
            p.a, p.b, -p.d, //
            q.a, q.b, -q.d, //
            r.a, r.b, -r.d,
        );
        let x4 = det3(
            p.a, p.b, p.c, //
            q.a, q.b, q.c, //
            r.a, r.b, r.c,
        );
        Point::new(x1, x2, x3, x4)
    }
}
