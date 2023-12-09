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

pub fn curve_points_to_motors_and_planes(
    curve: &[Vec3<f64>],
    start_prev_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
) -> Vec<(Motor4<f64>, Plane3D<f64>)> {
    assert!(curve.len() >= 2);
    let origin = Vec3::new([0.0, 0.0, 0.0]);
    let base_direction = Vec3::new([0.0, 0.0, 1.0]); // base direction is z-up
    let base_line = origin.with_w(1.0).wedge(base_direction.with_w(1.0)).unitize(); // base direction is z-up
    let mut directions_padded = vec![start_prev_direction.normalize()];

    directions_padded.extend(curve.windows(2).map(|window| {
        let v = window[0];
        let next = window[1];
        (next - v).normalize()
    }));

    directions_padded.push(end_direction.normalize());

    curve
        .iter()
        .zip(directions_padded.windows(2).map(|window| [window[0], window[1]]))
        .map(|(center, [prev_direction, current_direction])| {
            let t = Motor4::from_translation_vector(*center - origin);
            let motor = if current_direction.is_close(base_direction, 1.0e-12) {
                t
            } else if (-current_direction).is_close(base_direction, 1.0e-12) {
                let normal = base_direction.cross(*center - origin);
                let r = Motor4::from_angle_and_axis(std::f64::consts::TAU / 2.0, normal).unitize();
                t.antigprod(&r) // first rotate, then translate
            } else {
                let r = Motor4::screw_motion_from_unitized_lines(
                    base_line,
                    origin.with_w(1.0).wedge(current_direction.with_w(1.0)),
                )
                .unitize(); // unitize for small angle precision
                t.antigprod(&r) // first rotate, then translate
            };

            let average_direction = (prev_direction + current_direction).normalize();
            (motor, Plane3D::from_n_and_r0(average_direction, *center))
        })
        .collect()
}

pub fn sweep_profile_facelist<F>(
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
    sweep_loop: bool,
    closed_loop_profile: bool,
) -> (Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    assert!(profile_curve.len() >= 3);
    if sweep_loop {
        assert!(sweep_curve.len() >= 3);
    } else {
        assert!(sweep_curve.len() >= 2);
    }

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
        // TODO: better handling of integers..
        verts.extend(profile_lines_3d.iter().map(|line| {
            let line_transformed = motor.transform_kvec(line.clone());
            let mut vert_f64 = plane.inner.antiwedge(line_transformed);

            vert_f64 = vert_f64 / vert_f64.w();

            ProjVec4::new(vert_f64.coefs.map(|coef| F::from((coef * 1000.0).round() as i128)))
        }));

        if index != sweep_curve.len() - 1 || sweep_loop {
            faces.extend(
                connecting_triangles(
                    profile_curve.len(),
                    index * profile_curve.len(),
                    sweep_curve.len() * profile_curve.len(),
                    closed_loop_profile,
                )
                .map(|tri| tri.to_vec()),
            );
        }
    }

    (verts, faces)
}

pub fn sweep_profile<F>(
    bb_size: F,
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
    sweep_loop: bool,
    closed_loop_profile: bool,
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    let (verts, mut faces) = sweep_profile_facelist(
        profile_curve,
        sweep_curve,
        start_direction,
        end_direction,
        sweep_loop,
        closed_loop_profile,
    );

    let mut bsp = BspTree3D::new(bb_size);

    if !sweep_loop {
        let convert = |v: Vec3<f64>| Vec3::<F>::new(v.coefs.map(|coef| F::from((coef * 1.0).round() as i128)));

        bsp.cut(Plane3D::from_n_and_r0(
            convert(-start_direction * 1000.0),
            convert(sweep_curve[0]),
        ));

        bsp.cut(Plane3D::from_n_and_r0(
            convert(end_direction * 1000.0),
            convert(sweep_curve[sweep_curve.len() - 1]),
        ));
    }
    // TODO: cap for open profiles

    let mut rng = thread_rng();
    faces.shuffle(&mut rng);
    bsp.add_facelist(&verts, &faces);

    (bsp, verts, faces)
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
    let end_direction = sweep_curve[0] - sweep_curve[sweep_curve.len() - 1];
    let mut sweep_curve_loop = sweep_curve.to_vec();
    sweep_curve_loop.push(sweep_curve_loop[0]);
    sweep_profile(
        bb_size,
        profile_curve,
        sweep_curve,
        end_direction,
        end_direction,
        true,
        true,
    )
}

pub fn sweep_multi_profile_curve<F>(
    bb_size: F,
    profiles: &[(Vec3<f64>, Vec<ProjVec3<f64>>)], // profile / location
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
    sweep_loop: bool,
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    if sweep_loop {
        assert!(profiles.len() >= 3);
    } else {
        assert!(profiles.len() >= 2);
    }

    let (sweep_curve, profile_curves_3d): (Vec<_>, Vec<_>) = profiles
        .iter()
        .map(|(pos, curve)| {
            assert!(!curve.is_empty());
            (
                pos,
                curve
                    .iter()
                    .map(|point| {
                        ProjVec4::new([point.x().clone(), point.y().clone(), 0.0, point.w().clone()]).wedge(
                            ProjVec4::new([point.x().clone(), point.y().clone(), 1.0, point.w().clone()]),
                        )
                    })
                    .collect::<Vec<_>>(),
            )
        })
        .unzip();

    let mut verts = Vec::new();
    let mut faces = Vec::new();
    for (index, ((motor, plane), profile_3d)) in
        curve_points_to_motors_and_planes(&sweep_curve, start_direction, end_direction)
            .into_iter()
            .zip(profile_curves_3d)
            .enumerate()
    {
        // TODO: better handling of integers..
        let offset = verts.len();

        verts.extend(profile_3d.iter().map(|line| {
            let line_transformed = motor.transform_kvec(line.clone());
            let vert_f64 = plane.inner.antiwedge(line_transformed);
            ProjVec4::new(vert_f64.coefs.map(|coef| F::from((coef * 1.0).round() as i128)))
        }));

        if index != sweep_curve.len() - 1 || sweep_loop {
            let a_profile_vec2: Vec<_> = profiles[index].1.iter().map(|v| v.project_to_vec2()).collect();
            let b_profile_vec2: Vec<_> = profiles[index + 1].1.iter().map(|v| v.project_to_vec2()).collect();
            faces.extend(
                loop_connecting_triangles(&a_profile_vec2, &b_profile_vec2, offset)
                    .iter()
                    .map(|tri| tri.to_vec()),
            );
        }
    }

    let mut bsp = BspTree3D::new(bb_size);

    if !sweep_loop {
        let convert = |v: Vec3<f64>| Vec3::<F>::new(v.coefs.map(|coef| F::from((coef * 1.0).round() as i128)));

        bsp.cut(Plane3D::from_n_and_r0(
            convert(-start_direction * 1000.0),
            convert(profiles[0].0),
        ));

        bsp.cut(Plane3D::from_n_and_r0(
            convert(end_direction * 1000.0),
            convert(profiles[profiles.len() - 1].0),
        ));
    }

    let mut rng = thread_rng();
    faces.shuffle(&mut rng);
    bsp.add_facelist(&verts, &faces);

    (bsp, verts, faces)
}

// TODO: capped loop sweep
// open profile, sweep curve is 2d, add plansey as ymin, ymax of 2d profile e.g. pallisades

// TODO: extruded 2d shape

pub fn extrude_profile<F>(
    bb_size: F,
    profile_curve: &[Vec2<f64>],
    center: Vec3<f64>,
    forward_vector: Vec3<f64>,
    up_vector: Vec3<f64>,
    thickness: f64,
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    let right_vector = up_vector.cross(forward_vector);

    let (a_verts, b_verts): (Vec<_>, Vec<_>) = profile_curve
        .iter()
        .map(|point| {
            let a_f64 = (center + right_vector * point.x() + up_vector * point.y() - forward_vector * thickness / 2.0)
                .with_w(1.0);
            let b_f64 = (center + right_vector * point.x() + up_vector * point.y() + forward_vector * thickness / 2.0)
                .with_w(1.0);

            (
                ProjVec4::new(a_f64.coefs.map(|coef| F::from((coef * 1000.0).round() as i128))),
                ProjVec4::new(b_f64.coefs.map(|coef| F::from((coef * 1000.0).round() as i128))),
            )
        })
        .unzip();

    let verts: Vec<_> = a_verts.into_iter().chain(b_verts.into_iter()).collect();
    let mut faces: Vec<_> = connecting_triangles(verts.len() / 2, 0, verts.len(), true)
        .map(|tri| tri.to_vec())
        .collect();

    let mut bsp = BspTree3D::new(bb_size);

    let mut rng = thread_rng();
    faces.shuffle(&mut rng);
    bsp.add_facelist(&verts, &faces);

    let convert = |v: Vec3<f64>| Vec3::<F>::new(v.coefs.map(|coef| F::from((coef * 1.0).round() as i128)));

    bsp.cut(Plane3D::from_n_and_r0(
        convert(-forward_vector * 1000.0),
        convert(center - forward_vector * thickness / 2.0),
    ));

    bsp.cut(Plane3D::from_n_and_r0(
        convert(forward_vector * 1000.0),
        convert(center + forward_vector * thickness / 2.0),
    ));

    (bsp, verts, faces)
}
