use crate::bsp_tree_2d::BspTree2D;
use crate::bsp_tree_3d::BspTree3D;
use gmath::kvec::KVec;
use gmath::motor4::Motor4;
use gmath::vec3::{ProjVec3, Vec3};
use gmath::vec4::ProjVec4;
use num_integer::Integer;
use num_traits::{Float, NumAssignRef, NumCast, NumRef, Signed};

use crate::primitives_3d::Plane3D;

// NOTE: triangles are facing out if ring indices are provided in counterclockwise order
pub fn ring_triangle_indices(n_verts: usize, start_index: usize) -> impl Iterator<Item = [usize; 3]> {
    assert!(n_verts > 2);

    (0..n_verts).flat_map(move |index| {
        let a_left = start_index + index;
        let a_right = start_index + (index + 1) % n_verts;
        let b_left = a_left + n_verts;
        let b_right = a_right + n_verts;

        [[a_left, a_right, b_right], [b_right, b_left, a_left]]
    })
}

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

pub fn loop_points_to_motors_and_planes<F>(curve: &[Vec3<F>]) -> Vec<(Motor4<F>, Plane3D<F>)>
where
    F: NumAssignRef + NumRef + Signed + Float,
{
    assert!(curve.len() >= 2);
    let start_direction = (curve[1] - curve[0]).normalize();
    let end_direction = (curve[0] - curve[curve.len()]).normalize();
    let mean_direction = (start_direction + end_direction) / F::from(2.0).unwrap();
    let mut curve_loop = curve.to_vec();
    curve_loop.push(curve_loop[0]);
    curve_points_to_motors_and_planes(&curve_loop, mean_direction, mean_direction)
}

pub fn sweep_profile<F>(
    bb_size: F,
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
) -> BspTree3D<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + std::fmt::Debug + Integer + NumCast,
{
    assert!(profile_curve.len() >= 3);
    assert!(sweep_curve.len() >= 2);

    let profile_lines_3d: Vec<_> = profile_curve
        .iter()
        .map(|point| {
            ProjVec4::new([point.x().clone(), point.y().clone(), 0.0, point.w().clone()]).wedge(ProjVec4::new([
                point.x().clone(),
                point.y().clone(),
                1.0,
                point.w().clone(),
            ]))
        })
        .collect();

    let mut verts = Vec::with_capacity(profile_curve.len() * sweep_curve.len());
    let mut faces = Vec::with_capacity(profile_curve.len() * sweep_curve.len());
    for (index, (motor, plane)) in curve_points_to_motors_and_planes(sweep_curve, start_direction, end_direction)
        .into_iter()
        .enumerate()
    {
        let integer_plane = KVec::<F, 3, 3, 0, 1>::new(plane.inner.coefs.map(|coef| F::from(coef as i128).unwrap()));
        verts.extend(profile_lines_3d.iter().map(|line| {
            let line_f64 = motor.transform_kvec(line.clone());
            let integer_line = KVec::<F, 2, 3, 0, 1>::new(line_f64.coefs.map(|coef| F::from(coef as i128).unwrap()));
            integer_plane.antiwedge(integer_line)
        }));
        faces.extend(ring_triangle_indices(sweep_curve.len(), index * sweep_curve.len()).map(|tri| tri.to_vec()));
    }

    faces.push((0..profile_curve.len()).collect());
    faces.push(((verts.len() - profile_curve.len() + 1)..=verts.len()).rev().collect());

    BspTree3D::from_facelist(bb_size, &verts, &faces)
}

pub fn loop_sweep_profile<F>(bb_size: F, profile_curve: &[ProjVec3<f64>], sweep_curve: &[Vec3<f64>]) -> BspTree3D<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + std::fmt::Debug + Integer + NumCast,
{
    assert!(sweep_curve.len() >= 2);
    let start_direction = (sweep_curve[1] - sweep_curve[0]).normalize();
    let end_direction = (sweep_curve[0] - sweep_curve[sweep_curve.len()]).normalize();
    let mean_direction = (start_direction + end_direction) / 2.0;
    let mut sweep_curve_loop = sweep_curve.to_vec();
    sweep_curve_loop.push(sweep_curve_loop[0]);
    sweep_profile(bb_size, profile_curve, sweep_curve, mean_direction, mean_direction)
}
