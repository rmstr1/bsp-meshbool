use super::brushes_2d::halfspace_x;
use super::consts::R_BB;
use crate::bsp::BspTree2D;
use crate::bsp::BspTree3D;
use crate::primitives::Plane3D;
use crate::trait_aliases::OrderedField;
use gmath::{vec3, Vec3};

/// profileds slab; width/depth = width/depth + profile depth
pub fn profiled_slab<F>(width: i128, depth: i128, height: i128, profile: &BspTree2D<F>) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::new(F::from(R_BB));

    let bottom_plane = Plane3D::from_n_and_r0(vec3(F::zero(), F::zero(), -F::one()), Vec3::from_value(F::zero()));
    let top_plane = Plane3D::from_n_and_r0(
        vec3(F::zero(), F::zero(), F::one()),
        vec3(F::zero(), F::zero(), F::from(height)),
    );
    base.cut(bottom_plane);
    base.cut(top_plane);

    let mut inverse_profile = halfspace_x::<F>(R_BB);
    inverse_profile.subtract(profile.clone()); // profile extent

    // front
    let mut front_profile_brush = inverse_profile.extrude_x(F::from(R_BB)); // in -y direction
    front_profile_brush.mirror_y();
    front_profile_brush.translate([0, -depth / 2, 0]);
    base.subtract(front_profile_brush);

    // back
    let back_plane = Plane3D::from_n_and_r0(
        vec3(F::zero(), F::one(), F::zero()),
        vec3(F::zero(), F::from(depth / 2), F::zero()),
    );
    base.cut(back_plane);

    // sides
    let mut right_profile_brush = inverse_profile.extrude_y(F::from(R_BB));
    right_profile_brush.translate([width / 2, 0, 0]);

    let mut left_profile_brush = right_profile_brush.clone();
    left_profile_brush.mirror_x();

    base.subtract(left_profile_brush);
    base.subtract(right_profile_brush);

    base
}
