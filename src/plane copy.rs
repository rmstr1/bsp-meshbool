use std::ops::{Add, AddAssign};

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
}
