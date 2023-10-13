use crate::plane::Plane;
use gmath::kvec::KVec;
use gmath::vec4::ProjVec4;
use num_traits::{NumAssignRef, NumRef, Signed};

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
