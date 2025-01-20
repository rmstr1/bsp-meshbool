use super::brushes_2d::halfspace_x;
use super::consts::R_BB;
use crate::bsp::BspTree2D;
use crate::bsp::BspTree3D;
use crate::primitives::Plane3D;
use crate::trait_aliases::OrderedField;
use gmath::{vec3, Vec2, Vec3};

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
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal.clone() * r.clone());
        bsp.cut(cut_plane);
    }

    bsp
}
