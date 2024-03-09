use super::util::{connecting_triangles, loop_connecting_triangles};
use crate::bsp::{BspTree2D, BspTree3D};
use crate::consts::R_BB;
use crate::primitives::Plane3D;
use crate::trait_aliases::OrderedField;
use gmath::Motor4;
use gmath::ProjVec4;
use gmath::{vec3, ProjVec3, Vec3};
use num_integer::Integer;
use num_traits::ToPrimitive;
use rand::prelude::*;

pub fn curve_points_to_motors_and_planes(
    curve: &[Vec3<f64>],
    start_prev_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
) -> Vec<(Motor4<f64>, Plane3D<f64>)> {
    assert!(curve.len() >= 2);
    let origin = Vec3::new([0.0, 0.0, 0.0]);
    let base_direction = Vec3::new([0.0, 0.0, 1.0]); // base direction is z-up; TODO: use normal direction instead??
    let base_line = origin.with_w(1.0).wedge(base_direction.with_w(1.0)).unitize();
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
        .map(|(curve_point, [prev_direction, current_direction])| {
            let t = Motor4::from_translation_vector(*curve_point - origin);
            let motor = if current_direction.is_close(base_direction, 1.0e-12) {
                t
            } else if (-current_direction).is_close(base_direction, 1.0e-12) {
                let normal = base_direction.cross(*curve_point - origin);
                let r = Motor4::from_angle_and_axis(std::f64::consts::TAU / 2.0, normal).unitize();
                t.antigprod(&r) // first rotate, then translate
            } else {
                let normal = origin.with_w(1.0).wedge(current_direction.with_w(1.0));
                let r = Motor4::screw_motion_from_unitized_lines(base_line, normal).unitize(); // unitize for small angle precision
                t.antigprod(&r) // first rotate, then translate
            };
            let average_direction = (prev_direction + current_direction).normalize();
            (motor, Plane3D::from_n_and_r0(average_direction, *curve_point))
        })
        .collect()
}

pub fn sweep_profile_as_facelist<F>(
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
    sweep_loop: bool,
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
                    true,
                )
                .map(|tri| tri.to_vec()),
            );
        }
    }

    (verts, faces)
}

pub fn sweep_profile<F>(
    profile_curve: &[ProjVec3<f64>],
    sweep_curve: &[Vec3<f64>],
    start_direction: Vec3<f64>,
    end_direction: Vec3<f64>,
    sweep_loop: bool,
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128>,
{
    let (verts, mut faces) =
        sweep_profile_as_facelist(profile_curve, sweep_curve, start_direction, end_direction, sweep_loop);

    let mut bsp = BspTree3D::new(F::from(R_BB));

    if !sweep_loop {
        // Add caps if profile is not swept along a loop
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

    // TODO: cap for open profiles, i.e. a column defined by its profile and swept in a loop.

    let mut rng = thread_rng();
    faces.shuffle(&mut rng);
    bsp.add_facelist(&verts, &faces);

    (bsp, verts, faces)
}

pub fn sweep_profile_along_loop<F>(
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
    sweep_profile(profile_curve, sweep_curve, end_direction, end_direction, true)
}

pub fn sweep_profile_bsp_loop<F>(
    profile_bsp2d: &BspTree2D<F>,
    sweep_bsp2d: &BspTree2D<F>,
) -> (BspTree3D<F>, Vec<ProjVec4<F>>, Vec<Vec<usize>>)
where
    F: OrderedField + Integer + From<i128> + ToPrimitive + num_bigint::ToBigInt,
{
    let profile_loop: Vec<_> = profile_bsp2d.to_simply_connected_curve_f64();

    let sweep_loop: Vec<_> = sweep_bsp2d
        .to_simply_connected_vec2_curve()
        .into_iter()
        .map(|v| vec3(*v.x(), 0.0, *v.y()))
        .collect();

    sweep_profile_along_loop(&profile_loop, &sweep_loop)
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
