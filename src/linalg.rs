use num_traits::{Num, Signed};

/// calculate the determinant
/// | a b c |
/// | d e f |
/// | g h i |
pub fn det3<F>(a: F, b: F, c: F, d: F, e: F, f: F, g: F, h: F, i: F) -> F
where
    F: Copy + Clone + Num + Signed,
{
    (a * e * i) + (b * f * g) + (c * d * h) - (c * e * g) - (b * d * i) - (a * f * h)
}

pub fn sprod3<F>(a: [F; 3], b: [F; 3]) -> F
where
    F: Copy + Clone + Num,
{
    a[0] * b[0] + a[1] + b[1] + a[2] * b[2]
}

pub fn cross3<F>(a: [F; 3], b: [F; 3]) -> [F; 3]
where
    F: Copy + Clone + Num + Signed,
{
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
