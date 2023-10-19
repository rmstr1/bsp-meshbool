use crate::linalg::det3;
use gmath::{
    clif::Clif,
    kvec::KVec,
    vec3::{vec3, Vec3},
    vec4::ProjVec4,
};
use num_integer::{gcd, Integer};
use num_traits::{NumAssignRef, NumRef, Signed};
use std::fmt::Debug;

#[derive(Copy, Clone, Debug)]
pub struct Point<F> {
    pub inner: ProjVec4<F>,
}

impl<F> PartialEq for Point<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x().clone() * other.w() == other.x().clone() * self.w()
            && self.y().clone() * other.w() == other.y().clone() * self.w()
            && self.z().clone() * other.w() == other.z().clone() * self.w()
    }
}

impl<F> Eq for Point<F> where F: Clone + Signed + NumRef + NumAssignRef + PartialEq {}

impl<F> PartialOrd for Point<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
{
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<F> Ord for Point<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
{
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let ord = (self.x().clone() * other.w())
            .cmp(&(other.x().clone() * self.w()))
            .then((self.y().clone() * other.w()).cmp(&(other.y().clone() * self.w())))
            .then((self.z().clone() * other.w()).cmp(&(other.z().clone() * self.w())));
        if self.w().signum() * other.w().signum() >= F::zero() {
            ord
        } else {
            ord.reverse()
        }
    }
}

impl<F> Point<F>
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

    #[inline]
    pub fn w(&self) -> &F {
        self.inner.w()
    }

    pub fn new(x: F, y: F, z: F, w: F) -> Point<F> {
        Point {
            inner: ProjVec4::new([x, y, z, w]),
        }
    }

    pub fn from_projvec4(projvec: ProjVec4<F>) -> Point<F> {
        Point { inner: projvec }
    }

    /// classify self with respect to the plane:
    /// returns:
    /// 0 if self is contained in plane
    /// 1 if self is above the plane
    /// -1 if self is below the plane
    pub fn classify(&self, plane: &Plane<F>) -> F {
        let plane_left_complement = plane.inner.clone().left_complement();

        let [px, py, pz, pw] = self.inner.coefs.clone();
        let [fx, fy, fz, fw] = plane_left_complement.coefs;

        let numerator = px * fx + py * fy + pz * fz + pw * fw; // TODO: use formula from point-plane distance

        numerator.signum() * self.w().signum()
    }

    pub fn wedge(&self, other: &Point<F>) -> Line<F> {
        Line {
            inner: self.inner.wedge(other.inner.clone()),
        }
    }

    pub fn flip_by(&mut self, other: &Plane<F>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<1>();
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
    pub fn meet_plane(&self, f: &Plane<F>) -> Point<F> {
        let new_point_inner = self.inner.antiwedge(f.inner.clone());
        Point { inner: new_point_inner }
    }

    pub fn flip_by(&mut self, other: &Plane<F>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<2>();
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Plane<F> {
    pub inner: KVec<F, 3, 3, 0, 1>,
}

impl<F> PartialEq for Plane<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x().clone() * other.w() == other.x().clone() * self.w()
            && self.y().clone() * other.w() == other.y().clone() * self.w()
            && self.z().clone() * other.w() == other.z().clone() * self.w()
    }
}

impl<F> Eq for Plane<F> where F: Clone + Signed + NumRef + NumAssignRef + PartialEq {}

impl<F> Plane<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    pub fn new(x: F, y: F, z: F, w: F) -> Plane<F> {
        let projvec4 = ProjVec4::new([x, y, z, w]);
        Plane {
            inner: projvec4.right_complement(),
        }
    }

    const GRADE_OFFSET_SELF: usize = Clif::<F, 3, 0, 1>::GRADE_OFFSETS[3];
    const GRADE_OFFSET_DUAL: usize = Clif::<F, 3, 0, 1>::GRADE_OFFSETS[(3 + 0 + 1) - 3];
    pub const X_ID: usize = Clif::<F, 3, 0, 1>::DUAL_INDICES[0 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;
    pub const Y_ID: usize = Clif::<F, 3, 0, 1>::DUAL_INDICES[1 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;
    pub const Z_ID: usize = Clif::<F, 3, 0, 1>::DUAL_INDICES[2 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;
    pub const W_ID: usize = Clif::<F, 3, 0, 1>::DUAL_INDICES[3 + Self::GRADE_OFFSET_DUAL] - Self::GRADE_OFFSET_SELF;

    #[inline]
    pub fn x(&self) -> &F {
        &self.inner.coefs[Self::X_ID]
    }

    #[inline]
    pub fn y(&self) -> &F {
        &self.inner.coefs[Self::Y_ID]
    }

    #[inline]
    pub fn z(&self) -> &F {
        &self.inner.coefs[Self::Z_ID]
    }

    #[inline]
    pub fn w(&self) -> &F {
        &self.inner.coefs[Self::W_ID]
    }

    pub fn from_n_and_r0(n: Vec3<F>, r0: Vec3<F>) -> Plane<F> {
        let [nx, ny, nz] = n.coefs;
        let [rx, ry, rz] = r0.coefs;
        let w = -(rx * &nx + ry * &ny + rz * &nz); // w = -(n dot r0);
        Plane::new(nx, ny, nz, w)
    }

    pub fn inverse(&self) -> Plane<F> {
        Plane {
            inner: -self.inner.clone(),
        }
    }

    pub fn mirror_x(&mut self) {
        self.inner.coefs[Self::X_ID] = -self.inner.coefs[Self::X_ID].clone();
    }

    pub fn mirror_y(&mut self) {
        self.inner.coefs[Self::Y_ID] = -self.inner.coefs[Self::Y_ID].clone();
    }

    pub fn mirror_z(&mut self) {
        self.inner.coefs[Self::Z_ID] = -self.inner.coefs[Self::Z_ID].clone();
    }

    pub fn swap_x_y(&mut self) {
        (self.inner.coefs[Self::X_ID], self.inner.coefs[Self::Y_ID]) = (
            self.inner.coefs[Self::Y_ID].clone(),
            self.inner.coefs[Self::X_ID].clone(),
        );
    }

    pub fn swap_x_z(&mut self) {
        (self.inner.coefs[Self::X_ID], self.inner.coefs[Self::Z_ID]) = (
            self.inner.coefs[Self::Z_ID].clone(),
            self.inner.coefs[Self::X_ID].clone(),
        );
    }

    pub fn swap_y_z(&mut self) {
        (self.inner.coefs[Self::Y_ID], self.inner.coefs[Self::Z_ID]) = (
            self.inner.coefs[Self::Z_ID].clone(),
            self.inner.coefs[Self::Y_ID].clone(),
        );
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
    pub fn linear_dependent(p: &Plane<F>, q: &Plane<F>, r: &Plane<F>) -> bool {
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

    /// Returns the intersection point of three planes in homogenous coordinates without normalizing w
    pub fn intersect(p: &Plane<F>, q: &Plane<F>, r: &Plane<F>) -> Point<F> {
        let point_inner = p.inner.antiwedge(q.inner.clone()).antiwedge(r.inner.clone());
        Point::from_projvec4(point_inner)
    }

    /// TODO: orientation???
    pub fn perpendicular_plane_containing_points(&self, x: &Point<F>, y: &Point<F>) -> Plane<F> {
        let mut self_lc_weight = self.inner.clone().left_complement();
        self_lc_weight.coefs[3] = F::zero();

        let line = x.inner.wedge(y.inner.clone());
        let new_plane_inner = self_lc_weight.wedge(line);
        Plane { inner: new_plane_inner }
    }

    pub fn simplify_integer_coefs(&mut self)
    where
        F: Integer,
    {
        let [x, y, z, w] = self.inner.coefs.clone();
        let divisor = gcd(x, gcd(y, gcd(z, w)));
        self.inner /= divisor;
    }

    pub fn flip_by(&mut self, other: &Plane<F>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<3>();
    }
}
