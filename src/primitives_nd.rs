use gmath::{clif::Clif, combinatorics::binomial, kvec::KVec};
use num_integer::{gcd, Integer};
use num_traits::{NumAssignRef, NumRef, Signed};
use std::{cmp::Ordering, fmt::Debug};

#[derive(Copy, Clone, Debug)]
pub struct PointN<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, 1)]:,
{
    pub inner: KVec<F, 1, DIM, 0, 1>,
}

impl<F, const DIM: usize> PartialEq for PointN<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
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

impl<F, const DIM: usize> Eq for PointN<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
}

impl<F, const DIM: usize> PartialOrd for PointN<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<F, const DIM: usize> Ord for PointN<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
    [(); binomial(DIM + 0 + 1, 1)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
    #[inline]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let ord = self.non_proj_coefs().zip(other.non_proj_coefs()).fold(
            std::cmp::Ordering::Equal,
            |acc, (self_coef, other_coef)| {
                acc.then((self_coef.clone() * other.w()).cmp(&(other_coef.clone() * self.w())))
            },
        );
        if self.w().signum() * other.w().signum() >= F::zero() {
            ord
        } else {
            ord.reverse()
        }
    }
}

impl<F, const DIM: usize> PointN<F, DIM>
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

    /// classify self with respect to the dual point:
    /// returns:
    /// 0 if self is contained in plane
    /// 1 if self is above the plane
    /// -1 if self is below the plane
    pub fn classify(&self, dual_point: &DualPoint<F, DIM>) -> F
    where
        [(); binomial(DIM + 0 + 1, DIM)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let dual_point_left_complement = dual_point.inner.clone().left_complement();

        let numerator = self
            .inner
            .coefs
            .iter()
            .zip(dual_point_left_complement.coefs.iter())
            .map(|(p_coef, f_coef)| p_coef.clone() * f_coef)
            .reduce(|acc, val| acc + val)
            .unwrap();

        numerator.signum() * self.w().signum()
    }

    pub fn flip_by(&mut self, other: &DualPoint<F, DIM>)
    where
        [(); binomial(DIM + 0 + 1, DIM)]:,
        [(); binomial(DIM + 0 + 1, DIM + 0 + 1 - DIM)]:,
    {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<1>();
    }
}

/*
#[derive(Copy, Clone, Debug)]
pub struct Line<F> {
    inner: KVec<F, 2, 3, 0, 1>,
}

impl<F, const DIM: usize> Line<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    pub fn meet_plane(&self, f: &DualPoint<F, DIM>) -> PointN<F, DIM> {
        let new_point_inner = self.inner.antiwedge(f.inner.clone());
        PointN { inner: new_point_inner }
    }

    pub fn flip_by(&mut self, other: &DualPoint<F, DIM>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<2>();
    }
}
*/

#[derive(Copy, Clone, Debug)]
pub struct DualPoint<F, const DIM: usize>
where
    [(); binomial(DIM + 0 + 1, DIM)]:,
{
    pub inner: KVec<F, DIM, DIM, 0, 1>,
}

impl<F, const DIM: usize> PartialEq for DualPoint<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
    [(); binomial(DIM + 0 + 1, DIM)]:,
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

impl<F, const DIM: usize> Eq for DualPoint<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
    [(); binomial(DIM + 0 + 1, DIM)]:,
    [(); 2_usize.pow((DIM + 0 + 1) as u32)]:,
    [(); DIM + 0 + 1 + 1]:,
{
}

impl<F, const DIM: usize> DualPoint<F, DIM>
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

    //pub const X_ID: usize = Clif::<F, 3, 0, 1>::DUAL_INDICES[0 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;
    //pub const Y_ID: usize = Clif::<F, 3, 0, 1>::DUAL_INDICES[1 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;
    //pub const Z_ID: usize = Clif::<F, 3, 0, 1>::DUAL_INDICES[2 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;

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

    pub fn inverse(&self) -> Self {
        Self {
            inner: -self.inner.clone(),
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

    //pub fn translate(&mut self, x: F, y: F, z: F) {
    //    let mut left_complement = self.inner.clone().left_complement();
    //    let w = -(x * left_complement.x() + y * left_complement.y() + z * left_complement.z());
    //    left_complement.coefs[3] += w;
    //
    //    self.inner = left_complement.right_complement();
    //}

    //pub fn normal_direction(&self) -> KVec<F, 1, DIM, 0, 0>
    //where
    //    [(); binomial(DIM + 0 + 0, 1)]:,
    //{
    //    let left_complement = self.inner.clone().left_complement();
    //    let [non_proj_coefs @ .., _w] = left_complement.coefs;
    //    KVec::from(non_proj_coefs)
    //}

    /// Returns true if the three planes are linear dependent; false otherwise
    //pub fn linear_dependent(p: &Self, q: &Self, r: &Self) -> bool {
    //    // TODO: better / clif alg formula?
    //    let [p_x, p_y, p_z, _] = p.inner.clone().left_complement().coefs;
    //    let [q_x, q_y, q_z, _] = q.inner.clone().left_complement().coefs;
    //    let [r_x, r_y, r_z, _] = r.inner.clone().left_complement().coefs;
    //    det3(
    //        p_x, p_y, p_z, //
    //        q_x, q_y, q_z, //
    //        r_x, r_y, r_z,
    //    ) == F::zero()
    //}

    /// Returns the intersection point of three planes in homogenous coordinates without normalizing w
    //pub fn intersect(p: &Self, q: &Self, r: &Self) -> PointN<F, DIM> {
    //    let point_inner = p.inner.antiwedge(q.inner.clone()).antiwedge(r.inner.clone());
    //    PointN::from_projvec4(point_inner)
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
