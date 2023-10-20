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
{
}

impl<F, const DIM: usize> PartialOrd for PointN<F, DIM>
where
    F: Clone + Signed + NumRef + NumAssignRef + Ord + Eq,
    [(); binomial(DIM + 0 + 1, 1)]:,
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
{
    #[inline]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let ord = self.non_proj_coefs().zip(other.non_proj_coefs()).fold(
            std::cmp::Ordering::Equal,
            |ordering, (self_coef, other_coef)| {
                ordering.then((self_coef.clone() * other.w()).cmp(&(other_coef.clone() * self.w())))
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
{
    #[inline]
    pub fn non_proj_coefs(&self) -> impl Iterator<Item = &F> + '_ {
        self.inner.coefs[0..DIM].iter()
    }

    #[inline]
    pub fn w(&self) -> &F {
        &self.inner.coefs[DIM]
    }

    /*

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

    pub fn wedge(&self, other: &PointN<F, DIM>) -> Line<F> {
        Line {
            inner: self.inner.wedge(other.inner.clone()),
        }
    }

    pub fn flip_by(&mut self, other: &Plane<F>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<1>();
    }

    */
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
    pub fn meet_plane(&self, f: &Plane<F>) -> PointN<F, DIM> {
        let new_point_inner = self.inner.antiwedge(f.inner.clone());
        PointN { inner: new_point_inner }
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

impl<F, const DIM: usize> PartialEq for Plane<F>
where
    F: Clone + Signed + NumRef + NumAssignRef + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x().clone() * other.w() == other.x().clone() * self.w()
            && self.y().clone() * other.w() == other.y().clone() * self.w()
            && self.z().clone() * other.w() == other.z().clone() * self.w()
    }
}

impl<F, const DIM: usize> Eq for Plane<F> where F: Clone + Signed + NumRef + NumAssignRef + PartialEq {}

impl<F, const DIM: usize> Plane<F>
where
    F: Clone + Signed + NumRef + NumAssignRef,
{
    pub fn new(x: F, y: F, z: F, w: F) -> Self {
        let projvec4 = ProjVec4::new([x, y, z, w]);
        Self {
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

    pub fn from_n_and_r0(n: Vec3<F>, r0: Vec3<F>) -> Self {
        let [nx, ny, nz] = n.coefs;
        let [rx, ry, rz] = r0.coefs;
        let w = -(rx * &nx + ry * &ny + rz * &nz); // w = -(n dot r0);
        Self::new(nx, ny, nz, w)
    }

    pub fn inverse(&self) -> Self {
        Self {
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

    /// Returns the intersection point of three planes in homogenous coordinates without normalizing w
    pub fn intersect(p: &Self, q: &Self, r: &Self) -> PointN<F, DIM> {
        let point_inner = p.inner.antiwedge(q.inner.clone()).antiwedge(r.inner.clone());
        PointN::from_projvec4(point_inner)
    }

    /// TODO: orientation???
    pub fn perpendicular_plane_containing_points(&self, x: &PointN<F, DIM>, y: &PointN<F, DIM>) -> Self {
        let mut self_lc_weight = self.inner.clone().left_complement();
        self_lc_weight.coefs[3] = F::zero();

        let line = x.inner.wedge(y.inner.clone());
        let new_plane_inner = self_lc_weight.wedge(line);
        Self { inner: new_plane_inner }
    }

    pub fn simplify_integer_coefs(&mut self)
    where
        F: Integer,
    {
        let [x, y, z, w] = self.inner.coefs.clone();
        let divisor = gcd(x, gcd(y, gcd(z, w)));
        self.inner /= divisor;
    }

    pub fn flip_by(&mut self, other: &Self) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<3>();
    }
}
*/
