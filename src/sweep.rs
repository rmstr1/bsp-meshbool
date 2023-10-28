use crate::bsp_tree_3d::BspTree3D;
use gmath::kvec::KVec;
use gmath::motor4::Motor4;
use gmath::vec3::{ProjVec3, Vec3};
use gmath::vec4::ProjVec4;
use num_integer::Integer;
use num_traits::{Float, NumAssignRef, NumRef, Signed};

use crate::primitives_3d::Plane3D;

// NOTE: triangles are facing out if ring indices are provided in counterclockwise order
pub fn ring_triangle_indices(n_verts: usize, start_index: usize, max_index: usize) -> impl Iterator<Item = [usize; 3]> {
    assert!(n_verts > 2);

    (0..n_verts).flat_map(move |index| {
        let a_left = start_index + index;
        let a_right = start_index + (index + 1) % n_verts;
        let b_left = (a_left + n_verts) % max_index;
        let b_right = (a_right + n_verts) % max_index;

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

pub fn curve_points_to_motors_and_planes(
    curve: &[Vec3<f64>],
    start_prev_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
) -> Vec<(Motor4<f64>, Plane3D<f64>)> {
    assert!(curve.len() >= 2);
    let origin = Vec3::new([0.0, 0.0, 0.0]);
    let base_direction = Vec3::new([0.0, 0.0, 1.0]); // base direction is z-up
    let mut directions_padded = vec![start_prev_direction];

    directions_padded.extend(curve.windows(2).map(|window| {
        let v = window[0];
        let next = window[1];
        (next - v).normalize()
    }));

    directions_padded.extend([end_direction]);

    curve
        .iter()
        .zip(directions_padded.windows(2).map(|window| [window[0], window[1]]))
        .map(|(center, [prev_direction, current_direction])| {
            let t = Motor4::from_translation_vector(*center - origin);
            let motor = if current_direction.is_close(base_direction, 1.0e-12) {
                t
            } else if (-current_direction).is_close(base_direction, 1.0e-12) {
                let normal = base_direction.cross(*center - origin);
                let r = Motor4::from_angle_and_axis(std::f64::consts::TAU / 2.0, normal);
                t.antigprod(&r) // first rotate, then translate
                                //t
            } else {
                let r = Motor4::from_angle_and_axis(
                    base_direction.dot(current_direction).acos(),
                    base_direction.cross(current_direction).normalize(),
                );
                t.antigprod(&r) // first rotate, then translate
            };

            let average_direction = (prev_direction + current_direction) / 2.0;
            (motor, Plane3D::from_n_and_r0(average_direction, *center))
        })
        .collect()
}

pub fn sweep_profile<F>(
    bb_size: F,
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
    sweep_loop: bool,
    f64_converter_fn: impl Fn(&F) -> f64,
) -> BspTree3D<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + std::fmt::Debug + Integer + From<i128>,
{
    assert!(profile_curve.len() >= 3);
    assert!(sweep_curve.len() >= 2);

    let profile_lines_3d: Vec<_> = profile_curve
        .iter()
        .map(|point| {
            ProjVec4::new([point.x().clone(), point.y().clone(), 0.0, point.w().clone()]).wedge(ProjVec4::new([
                point.x().clone(),
                point.y().clone(),
                10.0,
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
        let integer_plane =
            KVec::<F, 3, 3, 0, 1>::new(plane.inner.coefs.map(|coef| F::from((coef * 4.0).round() as i128)));
        verts.extend(profile_lines_3d.iter().map(|line| {
            let line_f64 = motor.transform_kvec(line.clone());
            let integer_line =
                KVec::<F, 2, 3, 0, 1>::new(line_f64.coefs.map(|coef| F::from((coef * 1.0).round() as i128)));
            let res = integer_plane.antiwedge(integer_line);
            res
        }));

        if index != sweep_curve.len() - 1 || sweep_loop {
            faces.extend(
                ring_triangle_indices(
                    sweep_curve.len(),
                    index * sweep_curve.len(),
                    profile_curve.len() * sweep_curve.len(),
                )
                .map(|tri| tri.to_vec()),
            );
        }
    }

    if !sweep_loop {
        faces.push((0..profile_curve.len()).rev().collect());
        faces.push(((verts.len() - profile_curve.len())..verts.len()).collect());
    }

    let verts_projected: Vec<_> = verts
        .iter()
        .map(|point| {
            let w = f64_converter_fn(point.w());
            Vec3::new([
                f64_converter_fn(point.x()) as f64 / w,
                f64_converter_fn(point.y()) as f64 / w,
                f64_converter_fn(point.z()) as f64 / w,
            ])
        })
        .collect();

    crate::util::save_facelist_to_obj_y_up("meshes", "testetstes", &verts_projected, &faces);

    let vverts: Vec<_> = verts_projected
        .iter()
        .map(|v| Vec3::new(v.coefs.map(|c| F::from((c * 1.0).round() as i128))).with_w(F::one()))
        .collect();

    BspTree3D::from_facelist(bb_size, &vverts, &faces)
}

pub fn loop_sweep_profile<F>(
    bb_size: F,
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
    f64_converter_fn: impl Fn(&F) -> f64,
) -> BspTree3D<F>
where
    F: Clone + NumRef + NumAssignRef + Signed + PartialOrd + Ord + Eq + std::fmt::Debug + Integer + From<i128>,
{
    assert!(sweep_curve.len() >= 2);
    let end_direction = (sweep_curve[0] - sweep_curve[sweep_curve.len() - 1]).normalize();
    let mut sweep_curve_loop = sweep_curve.to_vec();
    sweep_curve_loop.push(sweep_curve_loop[0]);
    sweep_profile(
        bb_size,
        profile_curve,
        sweep_curve,
        end_direction,
        end_direction,
        true,
        f64_converter_fn,
    )
}
