use gmath::rotor3::Rotor3;
use gmath::vec3::Vec3;
use num_traits::{Float, NumAssignRef, NumRef, Signed};

// NOTE: triangles are facing out if ring indices are provided in counterclockwise order
pub fn ring_triangles<F>(a_verts: &[Vec3<F>], b_verts: &[Vec3<F>]) -> Vec<[Vec3<F>; 3]>
where
    F: Float,
{
    assert!(a_verts.len() == a_verts.len());
    assert!(a_verts.len() > 3);

    let mut tris = Vec::with_capacity(a_verts.len() * 2);

    let mut a_cycle: Vec<_> = a_verts.iter().collect();
    a_cycle.push(a_cycle[0]);
    let mut b_cycle: Vec<_> = b_verts.iter().collect();
    b_cycle.push(b_cycle[0]);

    for (a_window, b_window) in a_cycle.windows(2).zip(b_cycle.windows(2)) {
        let a_left = *a_window[0];
        let a_right = *a_window[1];
        let b_left = *b_window[0];
        let b_right = *b_window[1];

        tris.push([a_left, a_right, b_right]);
        tris.push([b_right, b_left, a_left]);
    }

    tris
}

pub fn curve_extruded_triangles<F>(
    curve: &[Vec3<F>],
    start_direction: Vec3<F>,
    end_direction: Vec3<F>,
    start_up_vector: Vec3<F>,
    shape: &[Vec3<F>],
) -> Vec<[Vec3<F>; 3]>
where
    F: NumAssignRef + NumRef + Signed + Float,
{
    let mut directions = vec![start_direction];

    directions.extend(curve.windows(3).map(|window| {
        let prev = window[0];
        let v = window[1];
        let next = window[2];
        ((next - v).normalize() + (v - prev).normalize()) / F::from(2.0).unwrap()
    }));

    directions.push(end_direction);

    for (center, normal) in curve.iter().zip(directions.iter()) {}

    unimplemented!()
}
