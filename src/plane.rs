use crate::hom_point::HomPoint;
use crate::linalg::det3;

/// planese are stored with integer coefficients with ax + by + cz + d = 0
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Plane {
    pub a: i64,
    pub b: i64,
    pub c: i64,
    pub d: i64,
}

impl Plane {
    pub fn new(a: i64, b: i64, c: i64, d: i64) -> Plane {
        Plane { a, b, c, d }
    }

    pub fn linear_dependent(p: Plane, q: Plane, r: Plane) -> bool {
        det3(
            p.a, p.b, p.c, //
            q.a, q.b, q.c, //
            r.a, r.b, r.c,
        ) == 0
    }

    /// returns intersection point in homogenous coordinates, where in general w != 1;
    /// in order to preserve integer coordinates for further computations
    pub fn intersect(p: Plane, q: Plane, r: Plane) -> HomPoint {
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
