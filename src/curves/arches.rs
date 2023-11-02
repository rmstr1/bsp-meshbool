use super::brushes_2d::{aa_box, circle};
use crate::bsp::BspTree2D;
use crate::primitives_2d::Line2D;
use gmath::vec2::vec2;

// TODO: three point arch;four point arch(== pointed 3 point arch == tudor arch); rounded corner arch, segmental arch,  trefoil arch, Shouldered flat arch, etc..

/// round arch with center at (0, 0)
/// h: full height, r: half-width
pub fn round_arch(r: i128, h: i128, n_circle_points: usize, r_bb: i128) -> BspTree2D<i128> {
    let mut doorway = aa_box(vec2(0, (h - r) / 2), r, h / 2, r_bb);

    let circle = circle(
        vec2(0.0, (h - r) as f64),
        vec2(0.0, 1.0),
        r as f64,
        n_circle_points,
        r_bb,
    );

    doorway.union(circle);

    doorway.cut(Line2D::from_n_and_r0(vec2(0, -1), vec2(0, 0)));

    doorway
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width, w: arch width
pub fn pointed_arch(r: i128, h: i128, width: i128, n_circle_points: usize, r_bb: i128) -> BspTree2D<i128> {
    let mut arch = round_arch(r, h, n_circle_points, r_bb);
    arch.translate(-width / 2, 0);

    let mut right_arch = arch.clone();
    right_arch.translate(width, 0);

    arch.intersect(right_arch);

    arch
}
