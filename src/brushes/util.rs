use crate::bsp::BspTree3D;
use crate::primitives_3d::Plane3D;
use crate::trait_aliases::OrderedField;
use gmath::motor4::Motor4;
use gmath::vec2::Vec2;
use gmath::vec3::{ProjVec3, Vec3};
use gmath::vec4::ProjVec4;
use num_integer::Integer;
use num_traits::{NumAssignRef, NumRef, Signed};
use rand::prelude::*;

/// NOTE: triangles are facing out if ring indices are provided in counterclockwise order
pub fn connecting_triangles(
    n_verts: usize,
    start_index: usize,
    max_index: usize,
    closed: bool,
) -> impl Iterator<Item = [usize; 3]> {
    assert!(n_verts > 2);

    let end = if closed { n_verts } else { n_verts - 1 };

    (0..end).flat_map(move |index| {
        let a_left = start_index + index;
        let a_right = start_index + (index + 1) % n_verts;
        let b_left = (a_left + n_verts) % max_index;
        let b_right = (a_right + n_verts) % max_index;

        [[a_left, a_right, b_right], [b_right, b_left, a_left]]
    })
}

// NOTE: triangles are facing out if ring indices are provided in counterclockwise order
pub fn loop_connecting_triangles<F>(a_verts: &[Vec2<F>], b_verts: &[Vec2<F>], offset: usize) -> Vec<[usize; 3]>
where
    F: Clone + NumRef + NumAssignRef + Signed + PartialOrd<F>,
{
    let a_len = a_verts.len();
    let b_len = b_verts.len();
    assert!(a_len > 0);
    assert!(b_len > 0);

    let a_first = a_verts[0].clone();
    let (b_start_index, _) = b_verts
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            (a_first.clone() - *a)
                .norm_squared()
                .partial_cmp(&(a_first.clone() - *b).norm_squared())
                .unwrap()
        })
        .unwrap();

    let mut b_verts_rotated = b_verts.to_vec();
    b_verts_rotated.rotate_left(b_start_index);

    let mut res = Vec::with_capacity(a_len + b_len);

    let mut a_id = 0;
    let mut b_id = 0;
    while a_id < a_len || b_id < b_len {
        let a_1 = a_verts[a_id % a_len].clone();
        let a_2 = a_verts[(a_id + 1) % a_len].clone();
        let b_1 = b_verts_rotated[b_id % b_len].clone();
        let b_2 = b_verts_rotated[(b_id + 1) % b_len].clone();

        if (b_id >= b_len) || ((a_id < a_len) && (b_1 - a_2).norm_squared() < (a_1 - b_2).norm_squared()) {
            res.push([
                offset + a_id,
                offset + (a_id + 1) % a_len,
                offset + a_len + b_id % b_len,
            ]);
            a_id += 1;
        } else {
            res.push([
                offset + a_id % a_len,
                offset + a_len + (b_id + 1) % b_len,
                offset + a_len + b_id,
            ]);
            b_id += 1;
        }
    }

    res
}
