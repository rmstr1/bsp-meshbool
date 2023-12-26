use super::brushes_2d::{aa_square, circle};
use crate::bsp::BspTree2D;
use crate::primitives_2d::Line2D;
use crate::trait_aliases::Field;
use gmath::vec2::vec2;
use gmath::vec3::projvec3;
use num_integer::Integer;
use num_traits::ToPrimitive;

// TODO: three point arch;four point arch(== pointed 3 point arch == tudor arch); rounded corner arch, segmental arch,  trefoil arch, Shouldered flat arch, etc..

pub fn square_arch<F>(half_width: i128, h: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    aa_square(vec2(0, h.clone() / 2), half_width.clone(), h.clone() / 2, r_bb.clone())
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width
pub fn round_arch<F>(r: i128, h: i128, n_circle_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let mut base = square_arch(r.clone(), h.clone() - r.clone(), r_bb.clone());

    let circle = circle(
        vec2(0.0, (h - r.clone()).to_f64().unwrap()),
        vec2(0.0, 1.0),
        r.to_f64().unwrap(),
        n_circle_points,
        r_bb,
    );

    base.union(circle);

    base.cut(Line2D::from_n_and_r0(
        vec2(F::zero(), -F::one()),
        vec2(F::zero(), F::zero()),
    ));

    base
}

pub fn segmental_arch<F>(r: i128, width: i128, h: i128, n_circle_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let mut base_arch = round_arch(r, h, n_circle_points, r_bb);

    base_arch.cut(Line2D::from_n_and_r0(
        vec2(-F::one(), F::zero()),
        vec2(F::from(-width.clone() / 2), F::zero()),
    ));
    base_arch.cut(Line2D::from_n_and_r0(
        vec2(F::one(), F::zero()),
        vec2(F::from(width / 2), F::zero()),
    ));

    base_arch
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width, w: arch width
pub fn pointed_arch<F>(r: i128, width: i128, h: i128, n_circle_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let d = F::from(width / 2 - r.clone());

    let pointed_arch_height = ((r.pow(2) - (r - (width / 2)).pow(2)) as f64).sqrt().round() as i128; // actual height of pointed arch
    let add_height = r - pointed_arch_height; // height that needs to be added to round arched to get pointed arch of height h

    let mut arch = round_arch(r, h + add_height, n_circle_points, r_bb);
    let mut right_arch = arch.clone();

    arch.translate([-d.clone(), F::zero()]);
    right_arch.translate([d, F::zero()]);

    arch.intersect(right_arch);

    arch
}

pub fn three_centered_arch<F>(
    r_small: i128,
    arch_height: i128, // (from 0 to r)
    width: i128,
    h: i128,
    n_circle_points: usize,
    r_bb: i128,
) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    assert!(arch_height > r_small);

    let h_f = (h).to_f64().unwrap();
    let w_f = (width).to_f64().unwrap();
    let arch_height_f = (arch_height).to_f64().unwrap();
    let r_small_f = (r_small).to_f64().unwrap();

    let left_small_center = vec2(-w_f / 2.0 + r_small_f, 0.0);

    let b = vec2(0.0, arch_height_f - r_small_f);
    let c = (left_small_center + b) / 2.0;

    let bc = left_small_center - b;
    let bc_normal = vec2(-bc.y(), *bc.x());

    let large_center_offset = (c.with_w(1.0).wedge((c + bc_normal).with_w(1.0)))
        .antiwedge(b.with_w(1.0).wedge(vec2(0.0, 0.0).with_w(1.0)))
        .project_to_vec2();

    let large_r = arch_height_f - large_center_offset.y();
    let large_center = vec2(0.0, h_f - large_r);

    let left_contact_point = large_center_offset + (large_center_offset - left_small_center).normalize() * large_r;
    // TODO: we could sweep a circle to/from the contact points instead of boolean ops,
    // so the points are placed more evenly on the arch?
    let large_side_cut_distance = left_contact_point.x().abs();

    let mut base = square_arch(width.clone() / 2, h.clone() - arch_height.clone(), r_bb.clone());

    let small_circle_l = circle(
        vec2(-w_f / 2.0 + r_small_f, h_f - arch_height_f),
        vec2(0.0, 1.0),
        r_small_f,
        n_circle_points,
        r_bb,
    );

    let small_circle_r = circle(
        vec2(w_f / 2.0 - r_small_f, h_f - arch_height_f),
        vec2(0.0, 1.0),
        r_small_f,
        n_circle_points,
        r_bb,
    );

    let mut large_circle = circle(large_center, vec2(0.0, 1.0), large_r, n_circle_points, r_bb);

    // dont extend large circle to the side where it would shadow the small circles.
    large_circle.cut(Line2D::from_n_and_r0(
        vec2(-F::one(), F::zero()),
        vec2(F::from(-large_side_cut_distance as i128), F::zero()),
    ));
    large_circle.cut(Line2D::from_n_and_r0(
        vec2(F::one(), F::zero()),
        vec2(F::from(large_side_cut_distance as i128), F::zero()),
    ));

    base.union(small_circle_l);
    base.union(small_circle_r);
    base.union(large_circle);

    base.cut(Line2D::from_n_and_r0(
        vec2(F::zero(), -F::one()),
        vec2(F::zero(), F::zero()),
    ));

    base
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width, w: arch width
/// TODO: actual h is lower than given h
pub fn four_centered_arch<F>(
    r_small: i128,
    arch_height: i128, // (from 0 to r)
    three_centered_width: i128,
    width: i128,
    h: i128,
    n_circle_points: usize,
    r_bb: i128,
) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let d = F::from(width / 2 - three_centered_width.clone() / 2);

    let mut arch = three_centered_arch(r_small, arch_height, three_centered_width, h, n_circle_points, r_bb);
    let mut right_arch = arch.clone();

    arch.translate([-d.clone(), F::zero()]);
    right_arch.translate([d, F::zero()]);

    arch.intersect(right_arch);

    arch
}

pub fn rounded_corner_arch<F>(r: i128, width: i128, h: i128, n_circle_points: usize, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let d_inner_i128 = width.clone() / 2 - r.clone();
    let d_inner = F::from(d_inner_i128);

    let mut arch_left = round_arch(r, h.clone(), n_circle_points, r_bb.clone());
    let mut arch_right = arch_left.clone();
    arch_left.translate([-d_inner.clone(), F::zero()]);
    arch_right.translate([d_inner.clone(), F::zero()]);

    let mut base = square_arch(d_inner_i128, h.clone(), r_bb);

    base.union(arch_left);
    base.union(arch_right);

    base
}

pub fn triangle_arch<F>(triangle_height: i128, width: i128, h: i128, r_bb: i128) -> BspTree2D<F>
where
    F: Field + Integer + From<i128>,
{
    let rx = F::from(width / 2);

    let points: Vec<_> = vec![
        projvec3(rx.clone(), F::zero(), F::one()),
        projvec3(rx.clone(), F::from(h - triangle_height), F::one()),
        projvec3(F::zero(), F::from(h), F::one()),
        projvec3(-rx.clone(), F::from(h - triangle_height), F::one()),
        projvec3(-rx, F::zero(), F::one()),
    ];

    BspTree2D::from_vert_loop(F::from(r_bb), &points)
}

// TODO: shouldered arch, trefoil arch, triangle, mansard roof-arches, multifoil arch, horseshoe arch, tudor arch: BUT: they contain concave parts; which might self-intersect during sweeping.
// TODO: min profile "inset" depth is min radius of profile., i.e. smallest radius in three centered arch; =>
