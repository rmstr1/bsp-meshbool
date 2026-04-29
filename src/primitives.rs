use crate::trait_aliases::Field;
use gmath::{Clif, KVec, combinatorics::binomial};
use num_integer::Integer;
use std::ops::Neg;
use std::{cmp::Ordering, fmt::Debug};

pub mod primitives_2d;
pub mod primitives_3d;

pub use crate::primitives::primitives_2d::{Line2D, Point2D};
pub use crate::primitives::primitives_3d::{Line3D, Plane3D, Point3D};

#[derive(Copy, Clone, Debug)]
pub struct Point<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
{
    pub inner: KVec<F, 1, DIM, 0, 1>,
}

impl<F, const DIM: usize> PartialEq for Point<F, DIM>
where
    F: Field,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.non_proj_coefs()
            .zip(other.non_proj_coefs())
            .all(|(self_coef, other_coef)| self_coef.clone() * other.w() == other_coef.clone() * self.w())
    }
}

impl<F, const DIM: usize> Eq for Point<F, DIM>
where
    F: Field,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
}

impl<F, const DIM: usize> PartialOrd for Point<F, DIM>
where
    F: Field + Ord + Eq,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<F, const DIM: usize> Ord for Point<F, DIM>
where
    F: Field + Ord + Eq,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        let ord =
            self.non_proj_coefs()
                .zip(other.non_proj_coefs())
                .fold(Ordering::Equal, |acc, (self_coef, other_coef)| {
                    acc.then((self_coef.clone() * other.w()).cmp(&(other_coef.clone() * self.w())))
                });
        if self.w().signum() * other.w().signum() >= F::zero() {
            ord
        } else {
            ord.reverse()
        }
    }
}

impl<F, const DIM: usize> Point<F, DIM>
where
    F: Field,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    pub fn non_proj_coefs(&self) -> impl Iterator<Item = &F> {
        self.inner.coefs[0..DIM].iter()
    }

    #[inline]
    pub fn w(&self) -> &F {
        &self.inner.coefs[DIM]
    }

    pub fn convert_from<FFrom>(from: Point<FFrom, DIM>) -> Self
    where
        F: From<FFrom>,
    {
        Self {
            inner: KVec::new(from.inner.coefs.map(|coef| coef.into())),
        }
    }

    pub fn convert_into<FInto>(self) -> Point<FInto, DIM>
    where
        FInto: Field + From<F>,
    {
        Point::convert_from(self)
    }

    pub fn simplify_integer_coefs(&mut self)
    where
        F: Integer,
    {
        let divisor = self
            .inner
            .coefs
            .iter()
            .cloned()
            .reduce(|acc, coef| acc.gcd(&coef))
            .unwrap();
        self.inner /= divisor;
    }

    pub fn canonicalize(&mut self)
    where
        F: Integer,
    {
        self.simplify_integer_coefs();
        if let Some(first_non_zero) = self.inner.coefs.iter().find(|s| s != &&F::zero())
            && first_non_zero < &F::zero()
        {
            self.inner *= -F::one();
        }
    }

    /// classify self with respect to the hyperplane:
    /// returns:
    /// 0 if self is contained in plane
    /// 1 if self is above the plane
    /// -1 if self is below the plane
    pub fn classify_by(&self, hyperplane: &Hyperplane<F, DIM>) -> F
    where
        [(); binomial(DIM + 0 + 1, DIM)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let hyperplane_left_complement = hyperplane.inner.clone().left_complement();

        let numerator = self
            .inner
            .coefs
            .iter()
            .zip(hyperplane_left_complement.coefs.iter())
            .map(|(p_coef, f_coef)| p_coef.clone() * f_coef)
            .reduce(|acc, val| acc + val)
            .unwrap();

        numerator.signum() * self.w().signum()
    }

    pub fn flip_by(&mut self, other: &Hyperplane<F, DIM>)
    where
        [(); binomial(DIM + 0 + 1, DIM)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<1>();
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Hyperplane<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub inner: KVec<F, DIM, DIM, 0, 1>,
}

impl<F> PartialEq for Hyperplane<F, 2>
where
    F: Field,
{
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if self.w() == &F::zero() {
            if other.w() != &F::zero() {
                false
            } else {
                // cross multiplication colinearity check for normal vectors
                // TODO: use n1 wedge n2 == Vec::zero() for any dim
                let [x1, y1, _] = &self.inner.coefs;
                let [x2, y2, _] = &other.inner.coefs;
                x1.clone() * y2 == y1.clone() * x2
            }
        } else {
            self.non_proj_coefs()
                .zip(other.non_proj_coefs())
                .all(|(self_coef, other_coef)| self_coef.clone() * other.w() == other_coef.clone() * self.w())
        }
    }
}

impl<F> PartialEq for Hyperplane<F, 3>
where
    F: Field,
{
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if self.w() == &F::zero() {
            if other.w() != &F::zero() {
                false
            } else {
                // cross multiplication colinearity check for normal vectors
                // TODO: use n1 wedge n2 == Vec::zero() for any dim
                let [x1, y1, z1, _] = &self.inner.coefs;
                let [x2, y2, z2, _] = &other.inner.coefs;
                x1.clone() * y2 == y1.clone() * x2
                    && x1.clone() * z2 == z1.clone() * x2
                    && y1.clone() * z2 == z1.clone() * y2
            }
        } else {
            self.non_proj_coefs()
                .zip(other.non_proj_coefs())
                .all(|(self_coef, other_coef)| self_coef.clone() * other.w() == other_coef.clone() * self.w())
        }
    }
}

impl<F> Eq for Hyperplane<F, 2> where F: Field {}

impl<F, const DIM: usize> Hyperplane<F, DIM>
where
    F: Field,
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    const GRADE_OFFSET_SELF: usize = Clif::<F, DIM, 0, 1>::GRADE_OFFSETS[DIM];
    const GRADE_OFFSET_DUAL: usize = Clif::<F, DIM, 0, 1>::GRADE_OFFSETS[(DIM + 0 + 1) - DIM];

    pub const fn dual_coef_index_mapping(index: usize) -> usize {
        Clif::<F, DIM, 0, 1>::DUAL_INDICES[index + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF
    }

    pub const W_ID: usize = Self::dual_coef_index_mapping(DIM);

    pub fn convert_from<FFrom>(from: Hyperplane<FFrom, DIM>) -> Self
    where
        F: From<FFrom>,
    {
        Self {
            inner: KVec::new(from.inner.coefs.map(|coef| coef.into())),
        }
    }

    pub fn convert_into<FInto>(self) -> Hyperplane<FInto, DIM>
    where
        FInto: Field + From<F>,
    {
        Hyperplane::convert_from(self)
    }

    #[inline]
    pub fn non_proj_coefs(&self) -> impl Iterator<Item = &F> {
        self.inner.coefs[0..Self::W_ID]
            .iter()
            .chain(self.inner.coefs[Self::W_ID..].iter())
    }

    #[inline]
    pub fn w(&self) -> &F {
        &self.inner.coefs[Self::W_ID]
    }

    #[inline]
    pub fn w_mut(&mut self) -> &mut F {
        &mut self.inner.coefs[Self::W_ID]
    }

    pub fn inverted(&self) -> Self {
        Self {
            inner: self.inner.reverse(),
        }
    }

    pub fn mirror_dim(&mut self, dim: usize) {
        let dim_id = Self::dual_coef_index_mapping(dim);
        self.inner.coefs[dim_id] = -self.inner.coefs[dim_id].clone();
    }

    pub fn swap_dims(&mut self, dim_a: usize, dim_b: usize) {
        let dim_a_id = Self::dual_coef_index_mapping(dim_a);
        let dim_b_id = Self::dual_coef_index_mapping(dim_b);
        (self.inner.coefs[dim_a_id], self.inner.coefs[dim_b_id]) =
            (self.inner.coefs[dim_b_id].clone(), self.inner.coefs[dim_a_id].clone());
    }

    /// Returns true if the plane is degenerate (has zero hyervolume)
    pub fn is_degenerate(&self) -> bool {
        self.non_proj_coefs().all(|coef| coef == &F::zero())
    }

    pub fn translate(&mut self, translate_by: &[F; DIM])
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - 1)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let left_complement = self.inner.clone().left_complement();

        let w = translate_by
            .iter()
            .zip(left_complement.coefs[..DIM].iter())
            .map(|(t, c)| t.clone() * c)
            .reduce(|acc, v| acc + v)
            .unwrap();

        let sign = if DIM % 2 == 0 { F::one() } else { -F::one() }; // TODO: WHY?????? FIX!!

        *self.w_mut() -= w * sign;
    }

    pub fn scale(&mut self, scale: &F)
    where
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - 1)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        *self.w_mut() *= scale; // TODO why scale w, not coords? because this is a plane?
    }

    /// Returns true if the three planes are linear dependent; false otherwise
    pub fn linear_dependent(inputs: [&Self; DIM]) -> bool
    where
        Self: Intersect<DIM, IntersectionResult = Point<F, DIM>>,
        [(); binomial(DIM + 0 + 1, 1)]:,
    {
        Self::intersect(inputs)
            .inner
            .coefs
            .iter()
            .all(|coef| coef == &F::zero())
    }

    pub fn simplify_integer_coefs(&mut self)
    where
        F: Integer,
    {
        let divisor = self
            .inner
            .coefs
            .iter()
            .cloned()
            .reduce(|acc, coef| acc.gcd(&coef))
            .unwrap();
        self.inner /= divisor;
    }

    /// Transforms Hyperplane into canonical representation.
    /// - simplify coeficients and fix sign such that first non-zero coeficient is positive
    /// - this can be used if we want compare planes by has, e.g. in a hashmap.
    /// - NOTE: coplanar planes with opposite normal vector have the same canonical representation.
    pub fn canonicalize(&mut self)
    where
        F: Integer,
    {
        self.simplify_integer_coefs();
        if let Some(first_non_zero) = self.inner.coefs.iter().find(|s| s != &&F::zero())
            && first_non_zero < &F::zero()
        {
            self.inner *= -F::one();
        }
    }

    pub fn flip_by(&mut self, other: &Self) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<DIM>();
    }
}

pub trait Intersect<const DIM: usize>
where
    Self: Sized,
{
    type IntersectionResult;
    fn intersect(inputs: [&Self; DIM]) -> Self::IntersectionResult;
}
