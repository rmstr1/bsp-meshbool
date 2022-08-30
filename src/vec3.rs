use num_traits::{Float, FromPrimitive, Signed};
use rand::prelude::*;
use std::ops::{Add, Div, Mul, Sub};

#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct Vec3<F>
where
    F: Float + Signed,
{
    pub x: F,
    pub y: F,
    pub z: F,
}

impl<F> Vec3<F>
where
    F: Float + Signed,
{
    pub fn new(x: F, y: F, z: F) -> Vec3<F> {
        Vec3 { x, y, z }
    }

    pub fn dot(self, other: Vec3<F>) -> F {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn cross(self, other: Vec3<F>) -> Vec3<F> {
        Vec3::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    /// generate random Vec3 uniformly distributed on teh surface of the unit sphere
    pub fn random_direction(rng: &mut ThreadRng) -> Vec3<F>
    where
        F: FromPrimitive,
    {
        //let mut rng = rand::thread_rng();
        let u = 2.0 * rng.gen::<f64>() - 1.0;
        let phi = 2.0 * std::f64::consts::PI * rng.gen::<f64>();
        let x = (1.0 - u * u).sqrt() * phi.cos();
        let y = (1.0 - u * u).sqrt() * phi.sin();
        let z = u;
        Vec3::new(
            F::from_f64(x).unwrap(),
            F::from_f64(y).unwrap(),
            F::from_f64(z).unwrap(),
        )
    }

    pub fn length(self) -> F {
        (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }

    pub fn length_squared(self) -> F {
        self.x * self.x + self.y * self.y + self.z * self.z
    }

    pub fn distance(self, other: Vec3<F>) -> F {
        (self - other).length()
    }

    pub fn normalize(self) -> Vec3<F> {
        let l = self.length();
        if l < F::from(1.0e-9).unwrap() {
            return Vec3::new(F::zero(), F::zero(), F::zero());
        };
        self / l
    }

    /// classify self with respect to the plane spanned by u, v, w:
    /// returns:
    /// 0 if self, u, v, w are coplanar;
    /// 1 if self is above the plane spanned by u, v, w, with up direction given by the right hand rule
    /// -1 if self is below the plane spanned by u, v, w, with up direction given by the right hand rule
    pub fn classify(self, u: Vec3<F>, v: Vec3<F>, w: Vec3<F>) -> F {
        let a = u.x - self.x;
        let b = u.y - self.y;
        let c = u.z - self.z;

        let d = v.x - self.x;
        let e = v.y - self.y;
        let f = v.z - self.z;

        let g = w.x - self.x;
        let h = w.y - self.y;
        let i = w.z - self.z;

        // calculate the determinant
        // | a b c |
        // | d e f |
        // | g h i |
        let det = (a * e * i) + (b * f * g) + (c * d * h) - (c * e * g) - (b * d * i) - (a * f * h);

        det.signum()
    }
}

// arithmetic ops
impl<F> Add for Vec3<F>
where
    F: Float + Signed,
{
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Vec3 {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
            z: self.z + rhs.z,
        }
    }
}

impl<F> Sub for Vec3<F>
where
    F: Float + Signed,
{
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Vec3 {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
            z: self.z - rhs.z,
        }
    }
}

impl<F> Div<F> for Vec3<F>
where
    F: Float + Signed,
{
    type Output = Self;

    fn div(self, rhs: F) -> Self {
        Self {
            x: self.x / rhs,
            y: self.y / rhs,
            z: self.z / rhs,
        }
    }
}

impl<F> Mul<F> for Vec3<F>
where
    F: Float + Signed,
{
    type Output = Self;

    fn mul(self, rhs: F) -> Self {
        Self {
            x: self.x * rhs,
            y: self.y * rhs,
            z: self.z * rhs,
        }
    }
}
