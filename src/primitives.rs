use gmath::{clif::Clif, combinatorics::binomial, kvec::KVec};
use num_integer::Integer;
use num_traits::{NumAssignRef, NumRef, Signed};
use std::{cmp::Ordering, fmt::Debug};

#[derive(Copy, Clone, Debug)]
pub struct Point<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
{
    pub inner: KVec<F, 1, DIM, 0, 1>,
}

impl<F, const DIM: usize> PartialEq for Point<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef,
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
    F: Clone + Signed + NumRef + NumAssignRef,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
}

impl<F, const DIM: usize> PartialOrd for Point<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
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
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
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
    F: Clone + Signed + NumRef + NumAssignRef,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    pub fn non_proj_coefs(&self) -> impl Iterator<Item = &F> + '_ {
        self.inner.coefs[0..DIM].iter()
    }

    #[inline]
    pub fn w(&self) -> &F {
        &self.inner.coefs[DIM]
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

impl<F, const DIM: usize> PartialEq for Hyperplane<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef,
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if self.w() == &F::zero() {
            if other.w() != &F::zero() {
                false
            } else {
                // TODO: muliply with other coefs to compare ratios; now this needs the normla vector to be exactly the same...
                self.non_proj_coefs()
                    .zip(other.non_proj_coefs())
                    .all(|(self_coef, other_coef)| self_coef.clone() == other_coef.clone())
            }
        } else {
            self.non_proj_coefs()
                .zip(other.non_proj_coefs())
                .all(|(self_coef, other_coef)| self_coef.clone() * other.w() == other_coef.clone() * self.w())
        }
    }
}

impl<F, const DIM: usize> Eq for Hyperplane<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef,
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
}

impl<F, const DIM: usize> Hyperplane<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef,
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

    #[inline]
    pub fn non_proj_coefs(&self) -> impl Iterator<Item = &F> + '_ {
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

    //pub fn normal_direction(&self) -> KVec<F, 1, DIM, 0, 0>
    //where
    //    [(); binomial(DIM + 0 + 0, 1)]:,
    //{
    //    let left_complement = self.inner.clone().left_complement();
    //    let [non_proj_coefs @ .., _w] = left_complement.coefs;
    //    KVec::from(non_proj_coefs)
    //}

    /// TODO: orientation???
    //pub fn perpendicular_plane_containing_points(&self, x: &PointN<F, DIM>, y: &PointN<F, DIM>) -> Self {
    //    let mut self_lc_weight = self.inner.clone().left_complement();
    //    self_lc_weight.coefs[3] = F::zero();
    //
    //    let line = x.inner.wedge(y.inner.clone());
    //    let new_plane_inner = self_lc_weight.wedge(line);
    //    Self { inner: new_plane_inner }
    //}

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

        *self.w_mut() += w;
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
