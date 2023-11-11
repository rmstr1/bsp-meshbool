use crate::bsp::BspTree3D;
use crate::primitives_3d::Plane3D;
use crate::trait_aliases::OrderedField;
use gmath::motor4::Motor4;
use gmath::vec2::Vec2;
use gmath::vec3::{ProjVec3, Vec3};
use gmath::vec4::ProjVec4;
use num_integer::Integer;
use num_traits::Float;
use rand::prelude::*;

// TODO: handle possible self-intersection?
// maybe return an error?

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

// NOTE: triangles are facing out if ring indices are provided in counterclockwise order
pub fn curve_connecting_triangles<F>(a_verts: &[Vec2<F>], b_verts: &[Vec2<F>], offset: usize) -> Vec<[usize; 3]>
where
    F: OrderedField + Float,
{
    let a_len = a_verts.len();
    let b_len = b_verts.len();
    assert!(a_len > 0);
    assert!(b_len > 0);

    let a_first = a_verts[0];
    let (b_start_index, _) = b_verts
        .iter()
        .enumerate()
        .min_by_key(|(_index, b)| (a_first - *b).norm_squared())
        .unwrap();

    let mut b_verts_rotated = b_verts.to_vec();
    b_verts_rotated.rotate_left(b_start_index);

    let mut res = Vec::with_capacity(a_len + b_len);

    let mut a_id = 0;
    let mut b_id = 0;
    while a_id < a_len && b_id < b_len {
        // TODO: contition? wraparound? special case a_id == a_len - 1 / b_id == b_len - 1
        let a_1 = a_verts[a_id];
        let a_2 = a_verts[(a_id + 1) % a_len];
        let b_1 = b_verts_rotated[b_id];
        let b_2 = b_verts_rotated[(b_id + 1) % b_len];

        if !(b_id < b_len) || ((a_id < a_len) && (b_1 - a_2).norm_squared() < (a_1 - b_2).norm_squared()) {
            res.push([offset + a_id, offset + (a_id + 1) % a_len, offset + a_len + b_id]);
            a_id += 1;
        } else {
            res.push([
                offset + a_id,
                offset + a_len + (b_id + 1) % b_len,
                offset + a_len + b_id,
            ]);
            b_id += 1;
        }
    }

    res.push([offset + (a_len - 1), offset, offset + a_len + (b_len - 1)]);
    res.push([offset + (a_len - 1), offset + a_len, offset + a_len + (b_len - 1)]);
    res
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
            } else {
                let r = Motor4::from_angle_and_axis(
                    base_direction.dot(current_direction).acos(),
                    base_direction.cross(current_direction).normalize(),
                );
                t.antigprod(&r) // first rotate, then translate
            };

            let average_direction = (prev_direction + current_direction).normalize();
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
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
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
        // TODO: better handling of integers..
        verts.extend(profile_lines_3d.iter().map(|line| {
            let line_transformed = motor.transform_kvec(line.clone());
            let vert_f64 = plane.inner.antiwedge(line_transformed);
            ProjVec4::new(vert_f64.coefs.map(|coef| F::from((coef * 100.0).round() as i128)))
        }));

        if index != sweep_curve.len() - 1 || sweep_loop {
            faces.extend(
                ring_triangle_indices(
                    profile_curve.len(),
                    index * profile_curve.len(),
                    sweep_curve.len() * profile_curve.len(),
                )
                .map(|tri| tri.to_vec()),
            );
        }
    }

    if !sweep_loop {
        faces.push((0..profile_curve.len()).rev().collect());
        faces.push(((verts.len() - profile_curve.len())..verts.len()).collect());
    }

    let mut rng = thread_rng();
    faces.shuffle(&mut rng);

    (BspTree3D::from_facelist(bb_size, &verts, &faces), verts, faces)
}

pub fn loop_sweep_profile<F>(
    bb_size: F,
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    assert!(sweep_curve.len() >= 2);
    let end_direction = (sweep_curve[0] - sweep_curve[sweep_curve.len() - 1]).normalize();
    let mut sweep_curve_loop = sweep_curve.to_vec();
    sweep_curve_loop.push(sweep_curve_loop[0]);
    sweep_profile(bb_size, profile_curve, sweep_curve, end_direction, end_direction, true)
}

pub fn sweep_multi_profile<F>(
    bb_size: F,
    multicurve: &[(Vec<ProjVec3<f64>>, Vec3<f64>)],
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
    sweep_loop: bool,
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    assert!(multicurve.len() >= 3);
    unimplemented!();
}
