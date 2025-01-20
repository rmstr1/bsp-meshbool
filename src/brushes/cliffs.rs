use super::consts::R_BB;
use crate::primitives::Plane3D;
use crate::trait_aliases::OrderedField;
use crate::{bsp::BspTree3D, primitives::Point3D};
use gmath::{Vec2, Vec3};
use num_bigint::BigInt;

pub fn cliff_square<F>(bl: Vec2<i128>, tr: Vec2<i128>, h: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut bsp = BspTree3D::<F>::new(F::from(R_BB));

    let [left, front] = bl.coefs;
    let [right, back] = tr.coefs;

    for (normal, r) in [
        (-Vec3::nx(), F::from(left)),
        (Vec3::nx(), F::from(right)),
        (-Vec3::ny(), F::from(front)),
        (Vec3::ny(), F::from(back)),
        (-Vec3::nz(), F::from(0)),
        (Vec3::nz(), F::from(h)),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * r);
        bsp.cut(cut_plane);
    }

    bsp
}

pub fn corner_clip_plane<F>(pos: Vec3<i128>, size: Vec3<i128>) -> Plane3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut a = pos;
    a.add_x(*size.x());
    let mut b = pos;
    b.add_y(*size.y());
    let mut c = pos;
    c.add_z(*size.z());
    Plane3D::from_positions(a.convert_into(), b.convert_into(), c.convert_into())
}
