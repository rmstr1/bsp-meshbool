use crate::linalg::det2;
use gmath::{
    clif::Clif,
    kvec::KVec,
    vec2::{vec2, Vec2},
    vec3::ProjVec3,
};
use num_integer::{gcd, Integer};
use num_traits::{NumAssignRef, NumRef, Signed};
use std::fmt::Debug;

#[derive(Copy, Clone, Debug)]
pub struct Point2D<F> {
    pub inner: ProjVec3<F>,
}

impl<F> PartialEq for Point2D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x().clone() * other.w() == other.x().clone() * self.w()
            && self.y().clone() * other.w() == other.y().clone() * self.w()
    }
}

impl<F> Eq for Point2D<F> where F: Clone + Signed + NumRef + NumAssignRef + PartialEq {}

impl<F> PartialOrd for Point2D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
{
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<F> Ord for Point2D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
{
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let ord = (self.x().clone() * other.w())
            .cmp(&(other.x().clone() * self.w()))
            .then((self.y().clone() * other.w()).cmp(&(other.y().clone() * self.w())));
        if self.w().signum() * other.w().signum() >= F::zero() {
            ord
        } else {
            ord.reverse()
        }
    }
}

impl<F> Point2D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    #[inline]
    pub fn x(&self) -> &F {
        self.inner.x()
    }

    #[inline]
    pub fn y(&self) -> &F {
        self.inner.y()
    }

    #[inline]
    pub fn w(&self) -> &F {
        self.inner.w()
    }

    pub fn new(x: F, y: F, w: F) -> Point2D<F> {
        Point2D {
            inner: ProjVec3::new([x, y, w]),
        }
    }

    pub fn from_projvec3(projvec: ProjVec3<F>) -> Point2D<F> {
        Point2D { inner: projvec }
    }

    /// classify self with respect to the line:
    /// returns:
    /// 0 if self is contained in line
    /// 1 if self is right? the line
    /// -1 if self is left? the line
    pub fn classify(&self, plane: &Line2D<F>) -> F {
        let plane_left_complement = plane.inner.clone().left_complement();

        let [px, py, pw] = self.inner.coefs.clone();
        let [fx, fy, fw] = plane_left_complement.coefs;

        let numerator = px * fx + py * fy + pw * fw; // TODO: use formula from point-plane distance

        numerator.signum() * self.w().signum()
    }

    pub fn wedge(&self, other: &Point2D<F>) -> Line2D<F> {
        Line2D {
            inner: self.inner.wedge(other.inner.clone()),
        }
    }

    pub fn flip_by(&mut self, other: &Line2D<F>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<1>();
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Line2D<F> {
    pub inner: KVec<F, 2, 2, 0, 1>,
}

impl<F> PartialEq for Line2D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x().clone() * other.w() == other.x().clone() * self.w()
            && self.y().clone() * other.w() == other.y().clone() * self.w()
    }
}

impl<F> Eq for Line2D<F> where F: Clone + Signed + NumRef + NumAssignRef + PartialEq {}

impl<F> Line2D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    pub fn new(x: F, y: F, w: F) -> Self {
        let projvec3 = ProjVec3::new([x, y, w]);
        Line2D {
            inner: projvec3.right_complement(),
        }
    }

    pub fn from_p_q(p: Vec2<F>, q: Vec2<F>) -> Self {
        Self {
            inner: p.with_w(F::one()).wedge(q.with_w(F::one())),
        }
    }

    const GRADE_OFFSET_SELF: usize = Clif::<F, 2, 0, 1>::GRADE_OFFSETS[2];
    const GRADE_OFFSET_DUAL: usize = Clif::<F, 2, 0, 1>::GRADE_OFFSETS[(2 + 0 + 1) - 2];
    pub const X_ID: usize = Clif::<F, 2, 0, 1>::DUAL_INDICES[0 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;
    pub const Y_ID: usize = Clif::<F, 2, 0, 1>::DUAL_INDICES[1 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;
    pub const W_ID: usize = Clif::<F, 2, 0, 1>::DUAL_INDICES[2 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;

    #[inline]
    pub fn x(&self) -> &F {
        &self.inner.coefs[Self::X_ID]
    }

    #[inline]
    pub fn y(&self) -> &F {
        &self.inner.coefs[Self::Y_ID]
    }

    #[inline]
    pub fn w(&self) -> &F {
        &self.inner.coefs[Self::W_ID]
    }

    pub fn inverse(&self) -> Self {
        Line2D {
            inner: -self.inner.clone(),
        }
    }

    pub fn mirror_x(&mut self) {
        self.inner.coefs[Self::X_ID] = -self.inner.coefs[Self::X_ID].clone();
    }

    pub fn mirror_y(&mut self) {
        self.inner.coefs[Self::Y_ID] = -self.inner.coefs[Self::Y_ID].clone();
    }

    pub fn swap_x_y(&mut self) {
        (self.inner.coefs[Self::X_ID], self.inner.coefs[Self::Y_ID]) = (
            self.inner.coefs[Self::Y_ID].clone(),
            self.inner.coefs[Self::X_ID].clone(),
        );
    }

    pub fn translate(&mut self, x: F, y: F) {
        let mut left_complement = self.inner.clone().left_complement();
        let w = -(x * left_complement.x() + y * left_complement.y());
        left_complement.coefs[2] += w;

        self.inner = left_complement.right_complement();
    }

    pub fn normal_direction(&self) -> Vec2<F> {
        let left_complement = self.inner.clone().left_complement();
        let [x, y, _] = left_complement.coefs;
        vec2(x, y)
    }

    /// Returns true if the three planes are linear dependent; false otherwise
    pub fn linear_dependent(p: &Line2D<F>, q: &Line2D<F>) -> bool {
        // TODO: better / clif alg formula?
        let [p_x, p_y, _] = p.inner.clone().left_complement().coefs;
        let [q_x, q_y, _] = q.inner.clone().left_complement().coefs;
        det2(
            p_x, p_y, //
            q_x, q_y, //
        ) == F::zero()
    }

    /// Returns the intersection point of three planes in homogenous coordinates without normalizing w
    pub fn intersect(p: &Self, q: &Self) -> Point2D<F> {
        let point_inner = p.inner.antiwedge(q.inner.clone());
        Point2D::from_projvec3(point_inner)
    }

    pub fn perpendicular_line_containing_point(&self, p: &Point2D<F>) -> Self {
        let mut self_lc_weight = self.inner.clone().left_complement();
        self_lc_weight.coefs[2] = F::zero();

        let new_line_inner = self_lc_weight.wedge(p.inner.clone());
        Line2D { inner: new_line_inner }
    }

    pub fn simplify_integer_coefs(&mut self)
    where
        F: Integer,
    {
        let [x, y, w] = self.inner.coefs.clone();
        let divisor = gcd(x, gcd(y, w));
        self.inner /= divisor;
    }

    pub fn flip_by(&mut self, other: &Self) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<2>();
    }
}
