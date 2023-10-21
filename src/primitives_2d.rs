use crate::linalg::det2;
use crate::primitives_nd::{DualPoint, Intersect, PointN};
use gmath::{
    vec2::{vec2, Vec2},
    vec3::ProjVec3,
};
use num_traits::{NumAssignRef, NumRef, Signed};

pub type Point2D<F> = PointN<F, 2>;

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

    pub fn new(x: F, y: F, w: F) -> Point2D<F> {
        Point2D {
            inner: ProjVec3::new([x, y, w]),
        }
    }

    pub fn from_projvec3(projvec: ProjVec3<F>) -> Point2D<F> {
        Point2D { inner: projvec }
    }

    pub fn wedge(&self, other: &Point2D<F>) -> Line2D<F> {
        Line2D {
            inner: self.inner.wedge(other.inner.clone()),
        }
    }
}

pub type Line2D<F> = DualPoint<F, 2>;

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

    pub fn perpendicular_line_containing_point(&self, p: &Point2D<F>) -> Self {
        let mut self_lc_weight = self.inner.clone().left_complement();
        self_lc_weight.coefs[2] = F::zero();

        let new_line_inner = self_lc_weight.wedge(p.inner.clone());
        Line2D { inner: new_line_inner }
    }
}

impl<F> Intersect<2> for Line2D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    type IntersectionResult = Point2D<F>;
    fn intersect(inputs: [&Self; 2]) -> Self::IntersectionResult {
        let p = inputs[0].inner.clone();
        let q = inputs[1].inner.clone();
        let inner = p.antiwedge(q.clone());
        Point2D { inner }
    }
}
