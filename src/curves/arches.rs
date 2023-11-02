use super::brushes_2d::{aa_box, circle};
use crate::bsp::BspTree2D;
use crate::primitives_2d::Line2D;
use gmath::vec2::vec2;
use num_bigint::BigInt;
use num_traits::ToPrimitive;

// TODO: three point arch;four point arch(== pointed 3 point arch == tudor arch); rounded corner arch, segmental arch,  trefoil arch, Shouldered flat arch, etc..

/// round arch with center at (0, 0)
/// h: full height, r: half-width
pub fn round_arch(r: BigInt, h: BigInt, n_circle_points: usize, r_bb: BigInt) -> BspTree2D<BigInt> {
    let mut doorway = aa_box(
        vec2(BigInt::from(0), h.clone() / 2 - r.clone()),
        r.clone(),
        h.clone() / 2,
        r_bb.clone(),
    );

    let circle = circle(
        vec2(0.0, (h - r.clone()).to_f64().unwrap()),
        vec2(0.0, 1.0),
        r.to_f64().unwrap(),
        n_circle_points,
        r_bb,
    );

    doorway.union(circle);

    doorway.cut(Line2D::from_n_and_r0(
        vec2(BigInt::from(0), BigInt::from(-1)),
        vec2(BigInt::from(0), BigInt::from(0)),
    ));

    doorway
}

/// round arch with center at (0, 0)
/// h: full height, r: half-width, w: arch width
pub fn pointed_arch(r: BigInt, h: BigInt, width: BigInt, n_circle_points: usize, r_bb: BigInt) -> BspTree2D<BigInt> {
    let d: BigInt = width / 2 - r.clone();

    let mut arch = round_arch(r, h, n_circle_points, r_bb);
    let mut right_arch = arch.clone();

    arch.translate(-d.clone(), BigInt::from(0));
    right_arch.translate(d, BigInt::from(0));

    arch.intersect(right_arch);

    arch
}
