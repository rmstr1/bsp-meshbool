use crate::bsp_tree_2d::BspTree2D;
use crate::bsp_tree_3d::BspTree3D;
use gmath::motor4::Motor4;
use gmath::vec3::Vec3;
use num_traits::{Float, NumAssignRef, NumRef, Signed};

use crate::primitives_3d::Plane3D;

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

pub fn curve_points_to_motors_and_planes<F>(
    curve: &[Vec3<F>],
    start_direction: Vec3<F>,
    end_direction: Vec3<F>,
) -> Vec<(Motor4<F>, Plane3D<F>)>
where
    F: NumAssignRef + NumRef + Signed + Float,
{
    assert!(curve.len() >= 2);
    let start_point = curve[0];
    let mut directions_padded = vec![start_direction, start_direction];

    directions_padded.extend(curve.windows(2).map(|window| {
        let v = window[0];
        let next = window[1];
        (next - v).normalize()
    }));

    directions_padded.extend([end_direction, end_direction]);

    curve
        .iter()
        .zip(directions_padded.windows(2).map(|window| [window[0], window[1]]))
        .map(|(center, [prev_direction, current_direction])| {
            let r = if prev_direction.is_close(current_direction, F::epsilon()) {
                Motor4::identity()
            } else {
                Motor4::from_angle_and_axis(
                    start_direction.dot(current_direction).acos(),
                    start_direction.cross(current_direction),
                )
            };
            let t = Motor4::from_translation_vector(*center - start_point);

            let average_direction = (prev_direction + current_direction) / F::from(2.0).unwrap();
            (r.antigprod(&t), Plane3D::from_n_and_r0(average_direction, *center))
        })
        .collect()
}

pub fn closed_curve_points_to_motors_and_planes<F>(closed_curve: &[Vec3<F>]) -> Vec<(Motor4<F>, Plane3D<F>)>
where
    F: NumAssignRef + NumRef + Signed + Float,
{
    assert!(closed_curve.len() >= 2);
    let start_end_direction = closed_curve[0] - closed_curve[closed_curve.len()].normalize();
    curve_points_to_motors_and_planes(closed_curve, start_end_direction, start_end_direction)
}

pub fn sweep_closed<F>(profile_curve: &[Vec3<F>], sweep_curve: &[Vec3<F>]) -> BspTree3D<F>
where
    F: NumAssignRef + NumRef + Signed + Float,
{
    assert!(profile_curve.len() >= 3);
    assert!(sweep_curve.len() >= 2);
    unimplemented!()
}
