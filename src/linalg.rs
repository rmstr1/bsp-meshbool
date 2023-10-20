use num_traits::{NumRef, Signed};

/// calculate the determinant
/// | a b c |
/// | d e f |
/// | g h i |
pub fn det3<F>(a: F, b: F, c: F, d: F, e: F, f: F, g: F, h: F, i: F) -> F
where
    F: Clone + NumRef + Signed,
{
    (a.clone() * &e * &i) + (b.clone() * &f * &g) + (c.clone() * &d * &h)
        - (c * &e * &g)
        - (b * &d * &i)
        - (a * &f * &h)
}

/// calculate the determinant
/// | a b |
/// | c d |
pub fn det2<F>(a: F, b: F, c: F, d: F) -> F
where
    F: Clone + NumRef + Signed,
{
    a * d - b * c
}
