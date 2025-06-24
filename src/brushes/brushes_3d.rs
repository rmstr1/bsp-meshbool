use super::bricks::brick;
use super::consts::R_BB;
use super::notch::NotchBuilder;
use crate::bsp::BspTree3D;
use crate::interpolation::lerp;
use crate::param::Param;
use crate::primitives::Plane3D;
use crate::sampling;
use crate::trait_aliases::OrderedField;
use gmath::KVec;
use gmath::Vec2;
use gmath::{Vec3, vec3};
use num_integer::Integer;

fn plane_coords_from_n_and_r0(n: Vec3<f64>, r0: Vec3<f64>) -> [f64; 4] {
    let w = -n.dot(r0);
    [*n.x(), *n.y(), *n.z(), w]
}

/// generate random Vec3 uniformly distributed on teh surface of the unit sphere
pub fn random_direction(rng: &mut impl rand::Rng) -> Vec3<f64> {
    //let mut rng = rand::rand::rng();
    let u = 2.0 * rng.random::<f64>() - 1.0;
    let phi = 2.0 * std::f64::consts::PI * rng.random::<f64>();
    let x = (1.0 - u * u).sqrt() * phi.cos();
    let y = (1.0 - u * u).sqrt() * phi.sin();
    let z = u;
    Vec3::new([x, y, z])
}

pub fn random_convex<F>(r: f64, n_planes: usize, rng: &mut impl rand::Rng) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let mut brush_bsptree = BspTree3D::<F>::new(F::from(R_BB));
    for _ in 0..n_planes {
        let dir = random_direction(rng);

        let coords = plane_coords_from_n_and_r0(dir * 1000.0, dir * r);
        let split_plane = Plane3D {
            inner: KVec::new(coords.map(|coord| F::from(coord.round() as i128))),
        };

        brush_bsptree.cut(split_plane);
    }
    brush_bsptree
}

pub fn cylinder<F>(axis: Vec3<f64>, start_vector: Vec3<f64>, r: f64, h: f64, n_planes: usize) -> BspTree3D<F>
where
    F: OrderedField + From<i128>,
{
    let up_vector = axis.cross(start_vector);

    let mut brush_bsptree = BspTree3D::<F>::new(F::from(R_BB));

    let top_coords = plane_coords_from_n_and_r0(axis * 1000.0, axis * h / 2.0);
    let top_plane = Plane3D {
        inner: KVec::new(top_coords.map(|coord| F::from(coord.round() as i128))),
    };

    let bottom_coords = plane_coords_from_n_and_r0(axis * -1000.0, axis * h / -2.0);
    let bottom_plane = Plane3D {
        inner: KVec::new(bottom_coords.map(|coord| F::from(coord.round() as i128))),
    };

    brush_bsptree.cut(top_plane);
    brush_bsptree.cut(bottom_plane);

    for index in 0..n_planes {
        let phi = std::f64::consts::TAU * (index as f64 / n_planes as f64);
        let x = phi.cos();
        let y = phi.sin();

        let dir = start_vector * x + up_vector * y;

        let coords = plane_coords_from_n_and_r0(dir * 1000.0, dir * r);
        let split_plane = Plane3D {
            inner: KVec::new(coords.map(|coord| F::from(coord.round() as i128))),
        };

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
    rng: &mut impl rand::Rng,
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
pub fn column_notched<F>(
    size: [i128; 3],
    notch_size: [i128; 2],
    n_notches: usize,
    rng: &mut impl rand::Rng,
) -> BspTree3D<F>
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
