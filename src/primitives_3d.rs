use crate::linalg::det3;
use crate::primitives_nd::{DualPoint, Intersect, PointN};
use gmath::{
    kvec::KVec,
    vec3::{vec3, Vec3},
    vec4::ProjVec4,
};
use num_traits::{NumAssignRef, NumRef, Signed};
use std::fmt::Debug;

pub type Point3D<F> = PointN<F, 3>;

impl<F> Point3D<F>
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
    pub fn z(&self) -> &F {
        self.inner.z()
    }

    pub fn new(x: F, y: F, z: F, w: F) -> Self {
        Self {
            inner: ProjVec4::new([x, y, z, w]),
        }
    }

    pub fn from_projvec4(projvec: ProjVec4<F>) -> Self {
        Self { inner: projvec }
    }

    pub fn wedge(&self, other: &Point3D<F>) -> Line<F> {
        Line {
            inner: self.inner.wedge(other.inner.clone()),
        }
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Line<F> {
    inner: KVec<F, 2, 3, 0, 1>,
}

impl<F> Line<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    pub fn meet_plane(&self, f: &Plane3D<F>) -> Point3D<F> {
        let new_point_inner = self.inner.antiwedge(f.inner.clone());
        Point3D { inner: new_point_inner }
    }

    pub fn flip_by(&mut self, other: &Plane3D<F>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<2>();
    }
}

pub type Plane3D<F> = DualPoint<F, 3>;

impl<F> Plane3D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    pub fn new(x: F, y: F, z: F, w: F) -> Self {
        let projvec4 = ProjVec4::new([x, y, z, w]);
        Self {
            inner: projvec4.right_complement(),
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

    #[inline]
    pub fn z(&self) -> &F {
        &self.inner.coefs[Self::dual_coef_index_mapping(2)]
    }

    pub fn from_n_and_r0(n: Vec3<F>, r0: Vec3<F>) -> Self {
        let [nx, ny, nz] = n.coefs;
        let [rx, ry, rz] = r0.coefs;
        let w = -(rx * &nx + ry * &ny + rz * &nz); // w = -(n dot r0);
        Self::new(nx, ny, nz, w)
    }

    pub fn mirror_x(&mut self) {
        self.mirror_dim(0);
    }

    pub fn mirror_y(&mut self) {
        self.mirror_dim(1);
    }

    pub fn mirror_z(&mut self) {
        self.mirror_dim(2);
    }

    pub fn swap_x_y(&mut self) {
        self.swap_dims(0, 1);
    }

    pub fn swap_x_z(&mut self) {
        self.swap_dims(0, 2);
    }

    pub fn swap_y_z(&mut self) {
        self.swap_dims(1, 2);
    }

    pub fn translate(&mut self, x: F, y: F, z: F) {
        let mut left_complement = self.inner.clone().left_complement();
        let w = -(x * left_complement.x() + y * left_complement.y() + z * left_complement.z());
        left_complement.coefs[3] += w;

        self.inner = left_complement.right_complement();
    }

    pub fn normal_direction(&self) -> Vec3<F> {
        let left_complement = self.inner.clone().left_complement();
        let [x, y, z, _] = left_complement.coefs;
        vec3(x, y, z)
    }

    /// Returns true if the three planes are linear dependent; false otherwise
    pub fn linear_dependent(p: &Self, q: &Self, r: &Self) -> bool {
        // TODO: better / clif alg formula?
        let [p_x, p_y, p_z, _] = p.inner.clone().left_complement().coefs;
        let [q_x, q_y, q_z, _] = q.inner.clone().left_complement().coefs;
        let [r_x, r_y, r_z, _] = r.inner.clone().left_complement().coefs;
        det3(
            p_x, p_y, p_z, //
            q_x, q_y, q_z, //
            r_x, r_y, r_z,
        ) == F::zero()
    }

    /// TODO: orientation???
    pub fn perpendicular_plane_containing_points(&self, x: &Point3D<F>, y: &Point3D<F>) -> Self {
        let mut self_lc_weight = self.inner.clone().left_complement();
        self_lc_weight.coefs[3] = F::zero();

        let line = x.inner.wedge(y.inner.clone());
        let new_plane_inner = self_lc_weight.wedge(line);
        Self { inner: new_plane_inner }
    }
}

impl<F> Intersect<3> for Plane3D<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    type IntersectionResult = Point3D<F>;
    fn intersect(inputs: [&Self; 3]) -> Self::IntersectionResult {
        let p = inputs[0].inner.clone();
        let q = inputs[1].inner.clone();
        let r = inputs[2].inner.clone();
        let point_inner = p.antiwedge(q).antiwedge(r);
        Point3D { inner: point_inner }
    }
}
