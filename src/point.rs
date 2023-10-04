use crate::plane::Plane;
use gmath::kvec::KVec;
use gmath::vec4::ProjVec4;
use num_traits::{NumAssign, PrimInt, Signed};

#[derive(Copy, Clone, Debug)]
pub struct Point<F> {
    pub inner: ProjVec4<F>, //pub x: F,
                            //pub y: F,
                            //pub z: F,
                            //pub w: F,
}

impl<F> PartialEq for Point<F>
where
    F: Copy + Clone + PrimInt + Signed + NumAssign + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        self.x() * other.w() == other.x() * self.w()
            && self.y() * other.w() == other.y() * self.w()
            && self.z() * other.w() == other.z() * self.w()
    }
}

impl<F> Eq for Point<F> where F: Copy + Clone + PrimInt + Signed + NumAssign + PartialEq {}

impl<F> PartialOrd for Point<F>
where
    F: PrimInt + Signed + NumAssign,
{
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<F> Ord for Point<F>
where
    F: PrimInt + Signed + NumAssign,
{
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let ord = (self.x() * other.w())
            .cmp(&(other.x() * self.w()))
            .then((self.y() * other.w()).cmp(&(other.y() * self.w())))
            .then((self.z() * other.w()).cmp(&(other.z() * self.w())));
        if self.w().signum() * other.w().signum() >= F::zero() {
            ord
        } else {
            ord.reverse()
        }
    }
}

impl<F> Point<F>
where
    F: PrimInt + Signed + NumAssign,
{
    #[inline]
    pub fn x(&self) -> F {
        self.inner.x()
    }

    #[inline]
    pub fn y(&self) -> F {
        self.inner.y()
    }

    #[inline]
    pub fn z(&self) -> F {
        self.inner.z()
    }

    #[inline]
    pub fn w(&self) -> F {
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
        let plane_left_complement = plane.inner.left_complement();
        let geom_norm_squared = self.inner.dot(plane_left_complement) - self.inner.antidot(plane_left_complement); // TODO: check general correctness of formula
        geom_norm_squared.signum() * self.w().signum()
    }

    // returns [e2e3, e1e3, e1e2, e4e1, e4e2, e4e3]
    pub fn wedge(&self, other: &Point<F>) -> Line<F> {
        Line {
            inner: self.inner.wedge(other.inner), //mx: (p.y * q.z - p.z * q.y),  // e2e3
                                                  //my: -(p.x * q.z - p.z * q.x), // e3e1
                                                  //mz: (p.x * q.y - p.y * q.x),  // e1e2
                                                  //vx: p.w * q.x - p.x * q.w,    // e4e1
                                                  //vy: p.w * q.y - p.y * q.w,    // e4e2
                                                  //vz: p.w * q.z - p.z * q.w,    // e4e3
        }
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Line<F> {
    inner: KVec<F, 2, 3, 0, 1>,
}

impl<F> Line<F>
where
    F: PrimInt + Signed + NumAssign,
{
    pub fn wedge(&self, other: &Point<F>) -> Plane<F> {
        let l = self;
        let inner_plane = self.inner.wedge(other.inner);
        Plane {
            inner: inner_plane, //x: (l.vy * p.z - l.vz * p.y + l.mx * p.w),  // e4e2e3
                                //y: (l.vz * p.x - l.vx * p.z + l.my * p.w),  // e4e3e1
                                //z: (l.vx * p.y - l.vy * p.x + l.mz * p.w),  // e4e1e2
                                //w: -(l.mx * p.x + l.my * p.y + l.mz * p.z), // e3e2e1
        }
    }

    pub fn meet_plane(&self, f: &Plane<F>) -> Point<F> {
        let new_point_inner = self.inner.antiwedge(f.inner);
        Point {
            inner: new_point_inner, //x: (l.my * f.z - l.mz * f.y + l.vx * f.w),  // e1
                                    //y: (l.mz * f.x - l.mx * f.z + l.vy * f.w),  // e2
                                    //z: (l.mx * f.y - l.my * f.x + l.vz * f.w),  // e3
                                    //w: -(l.vx * f.x + l.vy * f.y + l.vz * f.z), // e4
        }
    }
}
