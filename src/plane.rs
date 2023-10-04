use crate::linalg::det3;
use crate::point::Point;
use gmath::kvec::KVec;
use gmath::vec3::{vec3, Vec3};
use gmath::{clif::Clif, vec4::ProjVec4};
use num_traits::{AsPrimitive, NumAssign, PrimInt, Signed};
use std::ops::Mul;

/// planese are stored with integer coefficients with x * e1 + y *e2 + z * e3 + w = 0
/// where (x, y, z) is some vector normal to the plane
/// w = (x*x0, y*y0, z*z0) for some point (x0, y0, z0) on the plane
/// TODO: does this correspond to the coefficients in in 4d pga?
#[derive(Copy, Clone, Debug)]
pub struct Plane<F> {
    pub inner: KVec<F, 3, 3, 0, 1>, //pub x: F, // e4e3e2
                                    //pub y: F, // e4e3e1
                                    //pub z: F, // e4e1e2
                                    //pub w: F, // e3e2e1
}

impl<F> PartialEq for Plane<F>
where
    F: Copy + PrimInt + Signed + NumAssign + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x() * other.w() == other.x() * self.w()
            && self.y() * other.w() == other.y() * self.w()
            && self.z() * other.w() == other.z() * self.w()
    }
}

impl<F> Eq for Plane<F> where F: Copy + PrimInt + Signed + NumAssign + PartialEq {}

impl<F> Plane<F>
where
    F: PrimInt + Signed + NumAssign,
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
    pub fn x(&self) -> F {
        self.inner.coefs[Self::X_ID]
    }

    #[inline]
    pub fn y(&self) -> F {
        self.inner.coefs[Self::Y_ID]
    }

    #[inline]
    pub fn z(&self) -> F {
        self.inner.coefs[Self::Z_ID]
    }

    #[inline]
    pub fn w(&self) -> F {
        self.inner.coefs[Self::W_ID]
    }

    pub fn from_n_and_r0(n: Vec3<F>, r0: Vec3<F>) -> Plane<F> {
        let w = -(n.x() * r0.x() + n.y() * r0.y() + n.z() * r0.z()); // w = -(n dot r0);
        Plane::new(n.x(), n.y(), n.z(), w)
    }

    pub fn from_n_and_r0_float<K>(n: Vec3<K>, r0: Vec3<K>) -> Plane<F>
    where
        F: 'static,
        K: Copy + Clone + NumAssign + Signed + AsPrimitive<F>,
    {
        let x = n.x().as_();
        let y = n.y().as_();
        let z = n.z().as_();
        let w = -n.dot(r0).as_();
        Plane::new(x, y, z, w)
    }

    pub fn inverse(&self) -> Plane<F> {
        Plane { inner: -self.inner }
    }

    pub fn mirror_x(&mut self) {
        self.inner.coefs[Self::X_ID] = -self.inner.coefs[Self::X_ID];
    }

    pub fn mirror_y(&mut self) {
        self.inner.coefs[Self::Y_ID] = -self.inner.coefs[Self::Y_ID];
    }

    pub fn mirror_z(&mut self) {
        self.inner.coefs[Self::Z_ID] = -self.inner.coefs[Self::Z_ID];
    }

    pub fn swap_x_y(&mut self) {
        (self.inner.coefs[Self::X_ID], self.inner.coefs[Self::Y_ID]) =
            (self.inner.coefs[Self::Y_ID], self.inner.coefs[Self::X_ID]);
    }

    pub fn swap_x_z(&mut self) {
        (self.inner.coefs[Self::X_ID], self.inner.coefs[Self::Z_ID]) =
            (self.inner.coefs[Self::Z_ID], self.inner.coefs[Self::X_ID]);
    }

    pub fn swap_y_z(&mut self) {
        (self.inner.coefs[Self::Y_ID], self.inner.coefs[Self::Z_ID]) =
            (self.inner.coefs[Self::Z_ID], self.inner.coefs[Self::Y_ID]);
    }

    pub fn translate(&mut self, x: F, y: F, z: F) {
        let mut left_complement = self.inner.left_complement();
        let w = -(left_complement.x() * x + left_complement.y() * y + left_complement.z() * z);
        left_complement.coefs[3] += w;

        self.inner = left_complement.right_complement();
    }

    pub fn normal_direction(&self) -> Vec3<F> {
        let left_complement = self.inner.left_complement();
        vec3(left_complement.x(), left_complement.y(), left_complement.z())
    }

    /// Returns true if the three planes are linear dependent; false otherwise
    pub fn linear_dependent(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> bool {
        let p_lcomp = p.inner.left_complement();
        let q_lcomp = q.inner.left_complement();
        let r_lcomp = r.inner.left_complement();
        det3(
            p_lcomp.x(),
            p_lcomp.y(),
            p_lcomp.z(), //
            q_lcomp.x(),
            q_lcomp.y(),
            q_lcomp.z(), //
            r_lcomp.x(),
            r_lcomp.y(),
            r_lcomp.z(),
        ) == F::zero()
    }

    /// Returns the intersection point of three planes in homogenous coordinates without normalizing w
    pub fn intersect(p: Plane<F>, q: Plane<F>, r: Plane<F>) -> Point<F> {
        // Coords are calculated by Cramer's rule, whithout applying the division yet but saving the divisor in the w coordinate
        //
        // xi = |(np, nq, nr)T|
        // where the ith column is replaced by -(p.w, q.w, r.w)

        //let x1 = det3(
        //    -p.w, p.y, p.z, //
        //    -q.w, q.y, q.z, //
        //    -r.w, r.y, r.z,
        //);
        //let x2 = det3(
        //    p.x, -p.w, p.z, //
        //    q.x, -q.w, q.z, //
        //    r.x, -r.w, r.z,
        //);
        //let x3 = det3(
        //    p.x, p.y, -p.w, //
        //    q.x, q.y, -q.w, //
        //    r.x, r.y, -r.w,
        //);
        //let x4 = det3(
        //    p.x, p.y, p.z, //
        //    q.x, q.y, q.z, //
        //    r.x, r.y, r.z,
        //);

        let point_inner = p.inner.antiwedge(q.inner).antiwedge(r.inner);
        Point::from_projvec4(point_inner)
    }

    /// TODO: orientation???
    pub fn perpendicular_plane_containing_points(&self, x: &Point<F>, y: &Point<F>) -> Plane<F> {
        let l = x.inner.wedge(y.inner);
        let new_plane_inner = self.inner.left_complement().wedge(l);
        Plane { inner: new_plane_inner }
        //Plane {
        //    x: (l.vz * f.y - l.vy * f.z + l.mx * f.w),  // e4e2e3
        //    y: (l.vx * f.z - l.vz * f.x + l.my * f.w),  // e4e3e1
        //    z: (l.vy * f.x - l.vx * f.y + l.mz * f.w),  // e4e1e2
        //    w: -(l.mx * f.x + l.my * f.y + l.mz * f.z), // e3e2e1
        //}
    }
}
