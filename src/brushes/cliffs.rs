use super::consts::R_BB;
use crate::bsp::BspTree3D;
use crate::primitives::{Plane3D, Point3D};
use crate::trait_aliases::OrderedField;
use clifmath::{Vec2, Vec3, vec3};

pub fn cliff_square<F>(bl: Vec2<i128>, tr: Vec2<i128>, h: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut bsp = BspTree3D::<F>::new(F::from(R_BB));

    let [left, front] = bl.coefs;
    let [right, back] = tr.coefs;

    for (normal, r) in [
        (-Vec3::nx(), left),
        (Vec3::nx(), right),
        (-Vec3::ny(), front),
        (Vec3::ny(), back),
        (-Vec3::nz(), 0),
        (Vec3::nz(), h),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * r);
        bsp.cut(cut_plane.convert_into());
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
    let plane = Plane3D::from_positions(a.convert_into(), b.convert_into(), c.convert_into());

    // orient plane correctly.
    if Point3D::<F>::from_vec3(pos.convert_into()).classify_by(&plane) >= F::zero() {
        plane
    } else {
        plane.inverted()
    }
}

pub fn clip_top_corners<F>(
    mut bsp: BspTree3D<F>,
    bl: Vec2<i128>,
    tr: Vec2<i128>,
    h: i128,
    clip_size: Vec3<i128>,
) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let [left, front] = bl.coefs;
    let [right, back] = tr.coefs;

    for (pos, signs) in [
        (vec3(left, front, h), vec3(1, 1, -1)),   // bl
        (vec3(right, front, h), vec3(-1, 1, -1)), // br
        (vec3(right, back, h), vec3(-1, -1, -1)), // tr
        (vec3(left, back, h), vec3(1, -1, -1)),   // tl
    ] {
        let cut_plane = corner_clip_plane(pos, signs * clip_size);
        // todo:: reorient depending on signs?
        bsp.cut(cut_plane);
    }

    bsp
}
