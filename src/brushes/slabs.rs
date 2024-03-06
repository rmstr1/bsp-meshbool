use super::brushes_2d::halfspace_x;
use super::consts::R_BB;
use crate::bsp::BspTree2D;
use crate::bsp::BspTree3D;
use crate::primitives::Plane3D;
use crate::trait_aliases::OrderedField;
use gmath::{vec3, Vec3};

fn profiled_slab_base<F>(height: i128) -> BspTree3D<F>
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
    base
}

fn profiled_half_slab_core<F>(
    width: i128,
    depth: i128,
    height: i128,
    profile: &BspTree2D<F>,
    profiled_sides: bool,
    profiled_back: bool,
) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = profiled_slab_base(height);

    let mut inverse_profile = halfspace_x::<F>(R_BB);
    inverse_profile.subtract(profile.clone()); // profile extent

    // back/front
    let mut front_profile_brush = inverse_profile.extrude_x(F::from(R_BB)); // in -y direction

    if profiled_back {
        let mut back_profile_brush = front_profile_brush.clone();
        back_profile_brush.translate([0, depth / 2, 0]);
        base.subtract(back_profile_brush.clone());
    } else {
        // cut at x
        let back_plane = Plane3D::from_n_and_r0(
            vec3(F::zero(), F::one(), F::zero()),
            vec3(F::zero(), F::zero(), F::zero()),
        );
        base.cut(back_plane);
    }

    front_profile_brush.mirror_y();
    front_profile_brush.translate([0, -depth / 2, 0]);
    base.subtract(front_profile_brush.clone());

    // sides
    if profiled_sides {
        let mut right_profile_brush = inverse_profile.extrude_y(F::from(R_BB));
        right_profile_brush.translate([width / 2, 0, 0]);

        let mut left_profile_brush = right_profile_brush.clone();
        left_profile_brush.mirror_x();

        base.subtract(left_profile_brush);
        base.subtract(right_profile_brush);
    } else {
        let left_plane = Plane3D::from_n_and_r0(
            vec3(-F::one(), F::zero(), F::zero()),
            vec3(-F::from(width / 2), F::zero(), F::zero()),
        );
        let right_plane = Plane3D::from_n_and_r0(
            vec3(-F::one(), F::zero(), F::zero()),
            vec3(-F::from(width / 2), F::zero(), F::zero()),
        );
        base.cut(left_plane);
        base.cut(right_plane);
    }
    base
}

/// half profiled slab, y extent starting at 0 and extending into - y direction by depth + profile width
pub fn profiled_half_slab<F>(width: i128, depth: i128, height: i128, profile: &BspTree2D<F>) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    profiled_half_slab_core(width, depth * 2, height, profile, true, false)
}

/// profiled_half_slab without profiled sides
pub fn front_profiled_half_slab<F>(width: i128, depth: i128, height: i128, profile: &BspTree2D<F>) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    profiled_half_slab_core(width, depth * 2, height, profile, false, false)
}

pub fn profiled_slab<F>(width: i128, depth: i128, height: i128, profile: &BspTree2D<F>) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    profiled_half_slab_core(width, depth * 2, height, profile, true, true)
}
