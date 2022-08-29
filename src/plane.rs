use crate::hom_point::HomPoint;
use crate::linalg::det3;
use num_traits::{PrimInt, Signed};

/// planese are stored with integer coefficients with ax + by + cz + d = 0
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Plane<F>
where
    F: PrimInt + Signed,
{
    pub a: F,
    pub b: F,
    pub c: F,
    pub d: F,
}

impl<F> Plane<F>
where
    F: PrimInt + Signed,
{
    pub fn new(a: F, b: F, c: F, d: F) -> Plane<F> {
        Plane { a, b, c, d }
    }

    pub fn from_vec(a: F, b: F, c: F, d: F) -> Plane<F> {
        Plane { a, b, c, d }
    }

    pub fn linear_dependent(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> bool {
        det3(
            p.a, p.b, p.c, //
            q.a, q.b, q.c, //
            r.a, r.b, r.c,
        ) == F::zero()
    }

    /// returns intersection point in homogenous coordinates, where in general w != 1;
    /// in order to preserve integer coordinates for further computations
    pub fn intersect(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> HomPoint<F> {
        // xi = |(np, nq, nr)T|
        // where the ith column is replaced by (p.d, q.d, r.d)
        let x1 = det3(
            p.d, p.b, p.c, //
            q.d, q.b, q.c, //
            r.d, r.b, r.c,
        );
        let x2 = det3(
            p.a, p.d, p.c, //
            q.a, q.d, q.c, //
            r.a, r.d, r.c,
        );
        let x3 = det3(
            p.a, p.b, p.d, //
            q.a, q.b, q.d, //
            r.a, r.b, r.d,
        );
        let x4 = det3(
            p.a, p.b, p.c, //
            q.a, q.b, q.c, //
            r.a, r.b, r.c,
        );
        HomPoint::new(x1, x2, x3, x4)
    }
}
