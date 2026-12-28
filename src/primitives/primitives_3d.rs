use super::{Hyperplane, Intersect, Point};
use crate::trait_aliases::{Field, OrderedField};
use clifmath::{KVec, ProjVec4, Vec3};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_rational::Ratio;
use num_traits::ToPrimitive;
use std::fmt::Debug;

pub type Point3D<F> = Point<F, 3>;

impl<F> Point3D<F>
where
    F: Field,
{
    #[inline]
    pub fn from_vec3(v: Vec3<F>) -> Self {
        Self {
            inner: v.with_w(F::one()),
        }
    }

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

    pub fn wedge(&self, other: &Point3D<F>) -> Line3D<F> {
        Line3D {
            inner: self.inner.wedge(other.inner.clone()),
        }
    }

    pub fn to_vec3_f32(&self) -> Vec3<f32>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let coefs = core::array::from_fn(|index| self.inner.coefs[index].clone());
        Vec3::new(coefs.map(|coef| Ratio::new_raw(coef, self.w().clone()).to_f32().unwrap()))
    }

    pub fn to_vec3_f64(&self) -> Vec3<f64>
    where
        F: Integer + ToPrimitive + ToBigInt,
    {
        let coefs = core::array::from_fn(|index| self.inner.coefs[index].clone());
        Vec3::new(coefs.map(|coef| Ratio::new_raw(coef, self.w().clone()).to_f64().unwrap()))
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Line3D<F> {
    inner: KVec<F, 2, 3, 0, 1>,
}

impl<F> Line3D<F>
where
    F: Field,
{
    pub fn meet_plane(&self, f: &Plane3D<F>) -> Point3D<F> {
        let new_point_inner = self.inner.antiwedge(f.inner.clone());
        Point3D { inner: new_point_inner }
    }

    pub fn contains_point(&self, p: &Point3D<F>) -> bool {
        let plane = Plane3D {
            inner: self.inner.wedge(p.inner.clone()),
        };
        plane.is_degenerate()
    }

    pub fn flip_by(&mut self, other: &Plane3D<F>) {
        let plane_clif = other.inner.clone().to_clif();
        let plane_clif_arev = plane_clif.antireverse();
        self.inner = -(plane_clif.antigprod(&self.inner.to_clif()).antigprod(&plane_clif_arev)).grade_project::<2>();
    }
}

pub type Plane3D<F> = Hyperplane<F, 3>;

impl<F> Plane3D<F>
where
    F: Field,
{
    pub fn from_positions(a: Vec3<F>, b: Vec3<F>, c: Vec3<F>) -> Self {
        Self {
            inner: a.with_w(F::one()).wedge(b.with_w(F::one())).wedge(c.with_w(F::one())),
        }
    }

    pub fn from_projvec_coords(x: F, y: F, z: F, w: F) -> Self {
        let projvec4 = ProjVec4::new([x, y, z, w]);
        Self {
            inner: projvec4.right_complement(),
        }
    }

    pub fn from_dir_and_r0(dir: Vec3<f64>, r0: Vec3<f64>) -> Self
    where
        F: OrderedField + From<i128>,
    {
        let w = F::from((-dir.dot(r0)).round() as i128);
        let x = F::from((*dir.x()).round() as i128);
        let y = F::from((*dir.y()).round() as i128);
        let z = F::from((*dir.z()).round() as i128);
        Self::from_projvec_coords(x, y, z, w)
    }

    pub fn from_n_and_r0(n: Vec3<F>, r0: Vec3<F>) -> Self {
        let [nx, ny, nz] = n.coefs;
        let [rx, ry, rz] = r0.coefs;
        let w = -(rx * &nx + ry * &ny + rz * &nz); // w = -(n dot r0);
        Self::from_projvec_coords(nx, ny, nz, w)
    }

    pub fn from_coefs(coefs: [F; 4]) -> Self {
        let projvec4 = KVec::<F, 3, 3, 0, 1>::new(coefs);
        Self { inner: projvec4 }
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

    pub fn normal_direction(&self) -> Vec3<F> {
        let left_complement = self.inner.clone().left_complement();
        let [normal_coefs @ .., _w] = left_complement.coefs;
        Vec3::new(normal_coefs)
    }

    pub fn normal_vector_f32(&self) -> Vec3<f32>
    where
        F: ToPrimitive,
    {
        let res = Vec3::new(self.normal_direction().coefs.map(|coef| coef.to_f32().unwrap()));
        res.normalize()
    }

    pub fn normal_vector_f64(&self) -> Vec3<f64>
    where
        F: ToPrimitive,
    {
        let res = Vec3::new(self.normal_direction().coefs.map(|coef| coef.to_f64().unwrap()));
        res.normalize()
    }

    /// TODO: orientation???
    pub fn perpendicular_plane_containing_points(&self, x: &Point3D<F>, y: &Point3D<F>) -> Self {
        let mut self_lc_weight = self.inner.clone().left_complement();
        self_lc_weight.coefs[3] = F::zero();

        let line = x.inner.wedge(y.inner.clone());
        let new_plane_inner = self_lc_weight.wedge(line);
        Self { inner: new_plane_inner }
    }

    pub fn meet_plane(&self, f: &Plane3D<F>) -> Line3D<F> {
        Line3D {
            inner: self.inner.antiwedge(f.inner.clone()),
        }
    }
}

impl<F> Intersect<3> for Plane3D<F>
where
    F: Field,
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
