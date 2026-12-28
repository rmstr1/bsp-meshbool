use super::bricks::brick;
use super::consts::R_BB;
use super::notch::NotchBuilder;
use super::util::interpolation::lerp;
use super::util::sampling;
use crate::bsp::BspTree3D;
use crate::param::Param;
use crate::primitives::Plane3D;
use crate::trait_aliases::OrderedField;
use core::ops::Range;
use clifmath::{Vec2, Vec3, vec2, vec3};
use num_integer::Integer;
use rand::prelude::*;

/// generate vec3 uniformly distributed on the surface of the unit sphere, between z values min, and max (-1.0, 1.0 for full sphere)
/// assumes min < max, min >= -1.0, max <= 1.0
pub fn random_vec3_on_sphere_segment(z_range: Range<f64>, rng: &mut impl Rng) -> Vec3<f64> {
    let cos_theta: f64 = rng.random_range(z_range);
    let phi: f64 = rng.random_range(0.0..std::f64::consts::TAU);
    let x = (1.0 - cos_theta * cos_theta).sqrt() * phi.cos();
    let y = (1.0 - cos_theta * cos_theta).sqrt() * phi.sin();
    vec3(x, y, cos_theta)
}

/// generate vec3 uniformly distributed on the surface of the unit sphere
pub fn random_vec3_uniform_direction(rng: &mut impl Rng) -> Vec3<f64> {
    random_vec3_on_sphere_segment(-1.0..1.0, rng)
}

pub fn random_convex<F>(r: i128, n_planes: usize, rng: &mut impl Rng) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let dir_prec = 1000.0;

    let mut bsp = aa_box_centered(r, r, r);

    for _ in 0..n_planes {
        let dir = random_vec3_uniform_direction(rng);
        let split_plane = Plane3D::<F>::from_dir_and_r0(dir * dir_prec, dir * r as f64);
        bsp.cut(split_plane);
    }
    bsp
}

pub fn random_convex_top<F>(r: i128, n_planes: usize, rng: &mut impl Rng) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let dir_prec = 1000.0;

    let mut bsp = aa_box_centered(r, r, r);

    for _ in 0..n_planes {
        let dir = random_vec3_on_sphere_segment(0.0..1.0, rng);
        let split_plane = Plane3D::<F>::from_dir_and_r0(dir * dir_prec, dir * r as f64);
        bsp.cut(split_plane);
    }
    bsp
}

// from base_direction, get a uniformly distributed vec in the angel jitter_angle in rad around the base direction,
fn random_vec2_direction_jittered(base_direction: Vec2<f64>, jitter_angle: f64, rng: &mut impl Rng) -> Vec2<f64> {
    let theta = (rng.random::<f64>() - 0.5) * jitter_angle;
    base_direction.rotate(theta)
}

// bace centered slab, with randomy cut corners
pub fn cliff_2<F>(size: Vec3<f64>, n_planes: usize, depth_range: Range<f64>, rng: &mut impl Rng) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut bsp = aa_box_base_centered::<F>(*size.x() as i128 / 2, *size.y() as i128 / 2, *size.z() as i128);

    let dir_prec = 1000.0;
    let corners = vec![
        vec3(1.0, 1.0, 1.0),
        vec3(-1.0, 1.0, 1.0),
        vec3(-1.0, -1.0, 1.0),
        vec3(1.0, -1.0, 1.0),
        vec3(1.0, 1.0, -1.0),
        vec3(-1.0, 1.0, -1.0),
        vec3(-1.0, -1.0, -1.0),
        vec3(1.0, -1.0, -1.0),
    ];

    let z_range = -0.1..0.9;
    let mut cut_normals: Vec<_> = (0..n_planes)
        .map(|_| random_vec3_on_sphere_segment(z_range.clone(), rng).normalize())
        .collect();

    for n in [vec2(1.0, 1.0), vec2(1.0, -1.0), vec2(-1.0, -1.0), vec2(-1.0, 1.0)] {
        cut_normals.push(
            random_vec2_direction_jittered(n, std::f64::consts::TAU / 8.0, rng)
                .with_z(rng.random_range(0.33..0.66))
                .normalize(),
        )
    }

    for cut_normal in cut_normals {
        let cut_depth = rng.random_range(depth_range.clone()); // params

        let (cut_corner, cos_theta) = corners
            .iter()
            .map(|corner| (*corner, ordered_float::OrderedFloat(corner.normalize().dot(cut_normal))))
            .max_by_key(|(_, cos_theta)| *cos_theta)
            .unwrap();

        // dont allow cuts that are nearly parallel to the side planes, but alow cuts that are nearly parallel to the top plane
        if cos_theta.into_inner() > 0.89 || vec3(0.0, 0.0, 1.0).dot(cut_normal) > 0.7 {
            let cut_depth_offset = -cut_normal * cut_depth;
            let cut_pos = (cut_corner + vec3(0.0, 0.0, 1.0)) * size * 0.5 + cut_depth_offset;

            let cut_plane = Plane3D::from_dir_and_r0(cut_normal * dir_prec, cut_pos);
            bsp.cut(cut_plane);
        }
    }

    bsp
}

// bace centered slab, with cut normals passed by caller
pub fn cliff_v3<F>(
    size: Vec3<f64>,
    cut_normals: &[Vec3<f64>],
    depth_range: Range<f64>,
    rng: &mut impl Rng,
) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut bsp = aa_box_base_centered::<F>(*size.x() as i128 / 2, *size.y() as i128 / 2, *size.z() as i128);

    let dir_prec = 1000.0;
    let corners = vec![
        vec3(1.0, 1.0, 1.0),
        vec3(-1.0, 1.0, 1.0),
        vec3(-1.0, -1.0, 1.0),
        vec3(1.0, -1.0, 1.0),
        vec3(1.0, 1.0, -1.0),
        vec3(-1.0, 1.0, -1.0),
        vec3(-1.0, -1.0, -1.0),
        vec3(1.0, -1.0, -1.0),
    ];

    for &cut_normal in cut_normals {
        let cut_depth = rng.random_range(depth_range.clone()); // params

        let (cut_corner, cos_theta) = corners
            .iter()
            .map(|corner| (*corner, ordered_float::OrderedFloat(corner.normalize().dot(cut_normal))))
            .max_by_key(|(_, cos_theta)| *cos_theta)
            .unwrap();

        // dont allow cuts that are nearly parallel to the side planes, but alow cuts that are nearly parallel to the top plane
        if cos_theta.into_inner() > 0.89 || vec3(0.0, 0.0, 1.0).dot(cut_normal) > 0.7 {
            let cut_depth_offset = -cut_normal * cut_depth;
            let cut_pos = (cut_corner + vec3(0.0, 0.0, 1.0)) * size * 0.5 + cut_depth_offset;

            let cut_plane = Plane3D::from_dir_and_r0(cut_normal * dir_prec, cut_pos);
            bsp.cut(cut_plane);
        }
    }

    bsp
}

// bace centered slap, with randomy cut corners
pub fn random_convex_quad_slab<F>(
    size: Vec3<f64>,
    n_planes: usize,
    z_range: Range<f64>,
    corner_radius: f64,
    depth_range: Range<f64>,
    rng: &mut impl Rng,
) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut bsp = aa_box_base_centered::<F>(*size.x() as i128 / 2, *size.y() as i128 / 2, *size.z() as i128);

    let dir_prec = 1000.0;
    let corners = vec![
        vec3(1.0, 1.0, 1.0),
        vec3(-1.0, 1.0, 1.0),
        vec3(-1.0, -1.0, 1.0),
        vec3(1.0, -1.0, 1.0),
        vec3(1.0, 1.0, -1.0),
        vec3(-1.0, 1.0, -1.0),
        vec3(-1.0, -1.0, -1.0),
        vec3(1.0, -1.0, -1.0),
    ];

    for _ in 0..n_planes {
        let cut_normal = random_vec3_on_sphere_segment(z_range.clone(), rng); // params
        let cut_depth = rng.random_range(depth_range.clone()); // params

        let cut_corner = *corners
            .iter()
            .max_by_key(|corner| ordered_float::OrderedFloat(corner.dot(cut_normal)))
            .unwrap_or(&corners[0]);

        let cut_depth_offset = cut_corner * -corner_radius + cut_normal * (corner_radius - cut_depth);
        let cut_pos = (cut_corner + vec3(0.0, 0.0, 1.0)) * size * 0.5 + cut_depth_offset;

        let cut_plane = Plane3D::from_dir_and_r0(cut_normal * dir_prec, cut_pos);
        bsp.cut(cut_plane);
    }

    bsp
}

// base centered cylinder
pub fn cylinder<F>(axis: Vec3<f64>, start_vector: Vec3<f64>, r: i128, h: i128, n_planes: usize) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let dir_prec = 1000.0;

    let up_vector = axis.cross(start_vector);

    let mut brush_bsptree = BspTree3D::<F>::new(F::from(R_BB));

    let top_plane = Plane3D::<F>::from_dir_and_r0(axis * dir_prec, axis * h as f64);

    let bottom_plane = Plane3D::<F>::from_dir_and_r0(axis * -dir_prec, Vec3::zero());

    brush_bsptree.cut(top_plane);
    brush_bsptree.cut(bottom_plane);

    for index in 0..n_planes {
        let phi = std::f64::consts::TAU * (index as f64 / n_planes as f64);
        let x = phi.cos();
        let y = phi.sin();

        let dir = start_vector * x + up_vector * y;

        let split_plane = Plane3D::<F>::from_dir_and_r0(dir * dir_prec, dir * r as f64);

        brush_bsptree.cut(split_plane);
    }

    brush_bsptree
}

pub fn aa_box<F>(width: i128, depth: i128, height: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));

    for (normal, d) in [
        (vec3(F::one(), F::zero(), F::zero()), F::from(width)),
        (vec3(F::zero(), F::one(), F::zero()), F::from(depth)),
        (vec3(F::zero(), F::zero(), F::one()), F::from(height)),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(-normal.clone(), vec3(F::zero(), F::zero(), F::zero()));
        base.cut(cut_plane);
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * d);
        base.cut(cut_plane);
    }

    base
}

pub fn aa_box_centered<F>(rx: i128, ry: i128, rz: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));

    for (normal, r) in [
        (vec3(F::one(), F::zero(), F::zero()), F::from(rx)),
        (vec3(F::zero(), F::one(), F::zero()), F::from(ry)),
        (vec3(F::zero(), F::zero(), F::one()), F::from(rz)),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(-normal.clone(), -normal.clone() * r.clone());
        base.cut(cut_plane);
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * r);
        base.cut(cut_plane);
    }

    base
}

// 3d box cross polytope
pub fn aa_octahedron_z_skewed<F>(rx: i128, ry: i128, rz: i128, z_skew: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));
    let x = vec3(F::one(), F::zero(), F::zero()) * F::from(rx);
    let y = vec3(F::zero(), F::one(), F::zero()) * F::from(ry);
    let z = vec3(F::zero(), F::zero(), F::one()) * F::from(rz);
    let zs = vec3(F::zero(), F::zero(), F::one()) * F::from(z_skew);

    let cut_plane = Plane3D::from_positions(x.clone(), y.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(y.clone(), -x.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-x.clone(), -y.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-y.clone(), x.clone(), z.clone() + zs.clone());
    base.cut(cut_plane);

    //---

    let cut_plane = Plane3D::from_positions(y.clone(), x.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(x.clone(), -y.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-x.clone(), y.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(-y.clone(), -x.clone(), -z.clone() + zs.clone());
    base.cut(cut_plane);

    base
}

// 3d box cross polytope
pub fn aa_octahedron<F>(rx: (i128, i128), ry: (i128, i128), rz: (i128, i128)) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));
    let x0 = vec3(F::one(), F::zero(), F::zero()) * F::from(rx.0);
    let x1 = vec3(F::one(), F::zero(), F::zero()) * F::from(rx.1);
    let y0 = vec3(F::zero(), F::one(), F::zero()) * F::from(ry.0);
    let y1 = vec3(F::zero(), F::one(), F::zero()) * F::from(ry.1);
    let z0 = vec3(F::zero(), F::zero(), F::one()) * F::from(rz.0);
    let z1 = vec3(F::zero(), F::zero(), F::one()) * F::from(rz.1);

    let cut_plane = Plane3D::from_positions(x1.clone(), y1.clone(), z1.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(y1.clone(), x0.clone(), z1.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(x0.clone(), y0.clone(), z1.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(y0.clone(), x1.clone(), z1.clone());
    base.cut(cut_plane);

    //---

    let cut_plane = Plane3D::from_positions(y1.clone(), x1.clone(), z0.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(x1.clone(), y0.clone(), z0.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(x0.clone(), y1.clone(), z0.clone());
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_positions(y0.clone(), x0.clone(), z0.clone());
    base.cut(cut_plane);

    base
}

pub fn aa_box_base_centered<F>(rx: i128, ry: i128, h: i128) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut base = BspTree3D::<F>::new(F::from(R_BB));

    for (normal, r) in [
        (vec3(F::one(), F::zero(), F::zero()), F::from(rx)),
        (vec3(F::zero(), F::one(), F::zero()), F::from(ry)),
    ] {
        let cut_plane = Plane3D::from_n_and_r0(-normal.clone(), -normal.clone() * r.clone());
        base.cut(cut_plane);
        let cut_plane = Plane3D::from_n_and_r0(normal.clone(), normal * r);
        base.cut(cut_plane);
    }

    let z_normal = vec3(F::zero(), F::zero(), F::one());
    let cut_plane = Plane3D::from_n_and_r0(-z_normal.clone(), vec3(F::zero(), F::zero(), F::zero()));
    base.cut(cut_plane);
    let cut_plane = Plane3D::from_n_and_r0(z_normal, vec3(F::zero(), F::zero(), F::one()) * F::from(h));
    base.cut(cut_plane);

    base
}

pub fn notches_on_z_edge<F>(
    start: Vec3<f64>,
    end: Vec3<f64>,
    edge_normal: Vec3<f64>,
    n_samples: usize,
    sample_min_distance: f64,
    notch_builder: &NotchBuilder,
    rng: &mut impl Rng,
) -> Vec<BspTree3D<F>>
where
    F: OrderedField + Integer + From<i128>,
{
    let direction = vec3(0.0, 0.0, 1.0);
    sampling::random_points_on_curve_with_min_distance(&[start, end], sample_min_distance, n_samples, rng)
        .collect::<Vec<_>>()
        .into_iter()
        .map(|(pos, _)| notch_builder.build(pos, direction, edge_normal, edge_normal, rng))
        .collect()
}

/// bevel defines distance on face-plane of new edge from original edge
pub fn column_notched<F>(size: [i128; 3], notch_size: [i128; 2], n_notches: usize, rng: &mut impl Rng) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let rx = size[0] / 2;
    let ry = size[1] / 2;
    let h = size[2];

    let penetration_depth = notch_size[0] as f64;
    let penetration_depth_jitter = penetration_depth / 2.0;

    let width = notch_size[1] as f64;
    let width_jitter = width / 2.0;

    let notch_builder = NotchBuilder {
        penetration_depth: Param::UniformRange([
            penetration_depth - penetration_depth_jitter,
            penetration_depth + penetration_depth_jitter,
        ]),
        width: Param::UniformRange([width - width_jitter, width + width_jitter]),
        skew: Param::UniformRange([-penetration_depth, penetration_depth]),
        min_distance: width / 3.0,
    };

    let mut base = aa_box_base_centered::<F>(rx, ry, h);

    for corner in [
        vec3(-1.0, -1.0, 1.0),
        vec3(1.0, -1.0, 1.0),
        vec3(1.0, 1.0, 1.0),
        vec3(-1.0, 1.0, 1.0),
    ] {
        let a = corner * vec3(rx as f64, ry as f64, 1.0);
        let b = a + vec3(0.0, 0.0, h as f64);
        let edge_normal = vec3(*corner.x(), *corner.y(), 0.0).normalize();
        for notch in notches_on_z_edge(a, b, edge_normal, n_notches, width / 3.0, &notch_builder, rng) {
            base.subtract(notch);
        }
    }

    base
}

pub fn countoured_slabs<F>(
    contour_x: &[Vec2<f64>],
    contour_y: &[Vec2<f64>],
    ts: &[f64],
    h: i128,
    start_end_offset: i128,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let mut zs = vec![0];
    zs.extend(
        ts.into_iter()
            .map(|t| lerp(start_end_offset as f64, (h - start_end_offset) as f64, *t) as i128),
    );
    zs.push(h);

    let mut bsps: Vec<_> = zs
        .windows(2)
        .map(|window| {
            let z_0 = window[0];
            let z_1 = window[1];
            let rx = sampling::value_at(contour_x, z_0 as f64);
            let ry = sampling::value_at(contour_y, z_0 as f64);
            let mut bsp = brick([(rx * 2.0) as i128, (ry * 2.0) as i128, z_1 - z_0]);
            bsp.translate([0, 0, z_0]);
            bsp
        })
        .collect();

    let mut bsp = bsps.pop().unwrap();

    for other in bsps {
        bsp.union(other);
    }

    bsp
}
