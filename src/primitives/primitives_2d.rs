use super::primitives_3d::Plane3D;
use super::{Hyperplane, Intersect, Point};
use crate::trait_aliases::Field;
use clifmath::{ProjVec3, Vec2};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_rational::Ratio;
use num_traits::ToPrimitive;

pub type Point2D<F> = Point<F, 2>;

impl<F> Point2D<F>
where
    F: Field,
{
    #[inline]
    pub fn from_vec2(v: Vec2<F>) -> Self {
        Self {
            inner: v.with_w(F::one()),
        }
    }

    #[inline]
    pub fn x(&self) -> &F {
        self.inner.x()
    }

    #[inline]
    pub fn y(&self) -> &F {
        self.inner.y()
    }

    pub fn wedge(&self, other: &Point2D<F>) -> Line2D<F> {
        Line2D {
            inner: self.inner.wedge(other.inner.clone()),
        }
    }

    pub fn to_vec2_f64(&self) -> Vec2<f64>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let coefs = core::array::from_fn(|index| self.inner.coefs[index].clone());
        Vec2::new(coefs.map(|coef| Ratio::new_raw(coef, self.w().clone()).to_f64().unwrap()))
    }
}

pub type Line2D<F> = Hyperplane<F, 2>;

impl<F> Line2D<F>
where
    F: Field,
{
    pub fn from_projvec_coords(x: F, y: F, w: F) -> Self {
        let projvec3 = ProjVec3::new([x, y, w]);
        Line2D {
            inner: projvec3.right_complement(),
        }
    }

    // normal is the left-normal.
    pub fn from_n_and_r0(n: Vec2<F>, r0: Vec2<F>) -> Self {
        let [nx, ny] = n.coefs;
        let [rx, ry] = r0.coefs;
        let w = -(rx * &nx + ry * &ny); // w = -(n dot r0);
        Self::from_projvec_coords(nx, ny, w)
    }

    pub fn from_p_q(p: Vec2<F>, q: Vec2<F>) -> Self {
        Self {
            inner: p.with_w(F::one()).wedge(q.with_w(F::one())),
        }
    }

    #[inline]
    pub fn x(&self) -> &F {
        &self.inner.coefs[Self::dual_coef_index_mapping(0)]
    }

    #[inline]
    pub fn y(&self) -> &F {
        &self.inner.coefs[Self::dual_coef_index_mapping(1)]
    }

    pub fn mirror_x(&mut self) {
        self.mirror_dim(0);
    }

    pub fn mirror_y(&mut self) {
        self.mirror_dim(1);
    }

    pub fn swap_x_y(&mut self) {
        self.swap_dims(0, 1);
    }

    /// If the line is the wedge product of a, b, the normal direction points to tle left of the direction a -> b
    pub fn normal_direction(&self) -> Vec2<F> {
        let left_complement = self.inner.clone().left_complement();
        let [normal_coefs @ .., _w] = left_complement.coefs;
        Vec2::new(normal_coefs)
    }

    pub fn perpendicular_line_containing_point(&self, p: &Point2D<F>) -> Self {
        let mut self_lc_weight = self.inner.clone().left_complement();
        self_lc_weight.coefs[2] = F::zero();

        let new_line_inner = self_lc_weight.wedge(p.inner.clone());
        Line2D { inner: new_line_inner }
    }

    /// extrude line along new z axis
    pub fn extrude(&self, dim: usize) -> Plane3D<F> {
        let x = self.x().clone();
        let y = self.y().clone();
        let w = self.w().clone();
        match dim {
            0 => Plane3D::from_projvec_coords(F::zero(), x, -y, w), // extrude along x; +z = y // TODO: why -y????
            1 => Plane3D::from_projvec_coords(x, F::zero(), -y, w), // extrude along y; +z = y
            2 => Plane3D::from_projvec_coords(x, -y, F::zero(), w), // extrude along z; +y = y
            _ => panic!(),
        }
    }
}

impl<F> Intersect<2> for Line2D<F>
where
    F: Field,
{
    type IntersectionResult = Point2D<F>;
    fn intersect(inputs: [&Self; 2]) -> Self::IntersectionResult {
        let p = inputs[0].inner.clone();
        let q = inputs[1].inner.clone();
        let inner = p.antiwedge(q.clone());
        Point2D { inner }
    }
}
