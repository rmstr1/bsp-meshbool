use super::brushes_2d::{aa_square, circle};
use crate::bsp::BspTree2D;
use crate::primitives_2d::Line2D;
use gmath::vec2::vec2;
use gmath::vec3::projvec3;
use num_bigint::BigInt;
use num_traits::ToPrimitive;

// TODO: three point arch;four point arch(== pointed 3 point arch == tudor arch); rounded corner arch, segmental arch,  trefoil arch, Shouldered flat arch, etc..

pub fn square_arch(half_width: BigInt, h: BigInt, r_bb: BigInt) -> BspTree2D<BigInt> {
    aa_square(
        vec2(BigInt::from(0), h.clone() / 2),
        half_width.clone(),
        h.clone() / 2,
        r_bb.clone(),
    )
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width
pub fn round_arch(r: BigInt, h: BigInt, n_circle_points: usize, r_bb: BigInt) -> BspTree2D<BigInt> {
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
        vec2(BigInt::from(0), BigInt::from(-1)),
        vec2(BigInt::from(0), BigInt::from(0)),
    ));

    base
}

pub fn segmental_arch(r: BigInt, width: BigInt, h: BigInt, n_circle_points: usize, r_bb: BigInt) -> BspTree2D<BigInt> {
    let mut base_arch = round_arch(r, h, n_circle_points, r_bb);

    base_arch.cut(Line2D::from_n_and_r0(
        vec2(BigInt::from(-1), BigInt::from(0)),
        vec2(-width.clone() / 2, BigInt::from(0)),
    ));
    base_arch.cut(Line2D::from_n_and_r0(
        vec2(BigInt::from(1), BigInt::from(0)),
        vec2(width / 2, BigInt::from(0)),
    ));

    base_arch
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width, w: arch width
pub fn pointed_arch(r: BigInt, width: BigInt, h: BigInt, n_circle_points: usize, r_bb: BigInt) -> BspTree2D<BigInt> {
    let d: BigInt = width / 2 - r.clone();

    let mut arch = round_arch(r, h, n_circle_points, r_bb);
    let mut right_arch = arch.clone();

    arch.translate([-d.clone(), BigInt::from(0)]);
    right_arch.translate([d, BigInt::from(0)]);

    arch.intersect(right_arch);

    arch
}

pub fn three_centered_arch(
    r_small: BigInt,
    arch_height: BigInt, // (from 0 to r)
    width: BigInt,
    h: BigInt,
    n_circle_points: usize,
    r_bb: BigInt,
) -> BspTree2D<BigInt> {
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
        r_bb.clone(),
    );

    let small_circle_r = circle(
        vec2(w_f / 2.0 - r_small_f, h_f - arch_height_f),
        vec2(0.0, 1.0),
        r_small_f,
        n_circle_points,
        r_bb.clone(),
    );

    let mut large_circle = circle(large_center, vec2(0.0, 1.0), large_r, n_circle_points, r_bb.clone());

    // dont extend large circle to the side where it would shadow the small circles.
    large_circle.cut(Line2D::from_n_and_r0(
        vec2(BigInt::from(-1), BigInt::from(0)),
        vec2(BigInt::from(-large_side_cut_distance as i128), BigInt::from(0)),
    ));
    large_circle.cut(Line2D::from_n_and_r0(
        vec2(BigInt::from(1), BigInt::from(0)),
        vec2(BigInt::from(large_side_cut_distance as i128), BigInt::from(0)),
    ));

    base.union(small_circle_l);
    base.union(small_circle_r);
    base.union(large_circle);

    base.cut(Line2D::from_n_and_r0(
        vec2(BigInt::from(0), BigInt::from(-1)),
        vec2(BigInt::from(0), BigInt::from(0)),
    ));

    base
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width, w: arch width
pub fn four_centered_arch(
    r_small: BigInt,
    arch_height: BigInt, // (from 0 to r)
    three_centered_width: BigInt,
    width: BigInt,
    h: BigInt,
    n_circle_points: usize,
    r_bb: BigInt,
) -> BspTree2D<BigInt> {
    let d: BigInt = width / 2 - three_centered_width.clone() / 2;

    let mut arch = three_centered_arch(r_small, arch_height, three_centered_width, h, n_circle_points, r_bb);
    let mut right_arch = arch.clone();

    arch.translate([-d.clone(), BigInt::from(0)]);
    right_arch.translate([d, BigInt::from(0)]);

    arch.intersect(right_arch);

    arch
}

pub fn rounded_corner_arch(
    r: BigInt,
    width: BigInt,
    h: BigInt,
    n_circle_points: usize,
    r_bb: BigInt,
) -> BspTree2D<BigInt> {
    let d_inner: BigInt = width.clone() / 2 - r.clone();

    let mut arch_left = round_arch(r, h.clone(), n_circle_points, r_bb.clone());
    let mut arch_right = arch_left.clone();
    arch_left.translate([-d_inner.clone(), BigInt::from(0)]);
    arch_right.translate([d_inner.clone(), BigInt::from(0)]);

    let mut base = square_arch(d_inner, h.clone(), r_bb);

    base.union(arch_left);
    base.union(arch_right);

    base
}

pub fn triangle_arch(triangle_height: BigInt, width: BigInt, h: BigInt, r_bb: BigInt) -> BspTree2D<BigInt> {
    let rx: BigInt = width / 2;

    let points: Vec<_> = vec![
        projvec3(rx.clone(), BigInt::from(0), BigInt::from(1)),
        projvec3(rx.clone(), h.clone() - triangle_height.clone(), BigInt::from(1)),
        projvec3(BigInt::from(0), h.clone(), BigInt::from(1)),
        projvec3(-rx.clone(), h - triangle_height, BigInt::from(1)),
        projvec3(-rx, BigInt::from(0), BigInt::from(1)),
    ];

    BspTree2D::from_vert_loop(r_bb, &points)
}

// TODO: shouldered arch, trefoil arch, triangle, mansard roof-arches, multifoil arch: BUT: they contain concave parts; which might self-intersect during sweeping.
