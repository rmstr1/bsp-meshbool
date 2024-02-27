use super::consts::R_BB;
use super::notch::NotchBuilder;
use crate::bsp::BspTree3D;
use crate::param::Param;
use crate::primitives::Plane3D;
use crate::sampling;
use crate::trait_aliases::OrderedField;
use gmath::{vec2, vec3, Vec3};
use num_bigint::ToBigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;

fn brick_edge_normals() -> Vec<[i128; 3]> {
    vec![
        [1, 1, 0],
        [-1, 1, 0],
        [1, -1, 0],
        [-1, -1, 0],
        [1, 0, 1],
        [-1, 0, 1],
        [1, 0, -1],
        [-1, 0, -1],
        [0, 1, 1],
        [0, -1, 1],
        [0, 1, -1],
        [0, -1, -1],
    ]
}

fn brick_corner_normals() -> Vec<[i128; 3]> {
    vec![
        [1, 1, 1],
        [-1, 1, 1],
        [1, -1, 1],
        [1, 1, -1],
        [-1, -1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, -1],
    ]
}

pub fn brick<F>(size: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, [0; 3], false, false, false)
}

pub fn brick_beveled<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, true, true, true)
}

pub fn brick_beveled_z<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, false, true, true)
}

pub fn brick_beveled_bottom<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, false, false, true)
}

pub fn brick_beveled_top<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, false, true, false)
}

pub fn brick_beveled_sides<F>(size: [i128; 3], bevel: [i128; 3]) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    brick_beveled_core(size, bevel, true, false, false)
}

/// brick centerd in x, y direction, bottom at z = 0
pub fn brick_beveled_core<F>(
    size: [i128; 3],
    bevel: [i128; 3],
    side_bevel: bool,
    top_bevel: bool,
    bottom_bevel: bool,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128>,
{
    let rx = size[0] / 2;
    let ry = size[1] / 2;
    let h = size[2];

    let cap: Vec<_> =
        super::brushes_2d::aa_square_points(vec2(0.0, 0.0), (rx - bevel[0]) as f64, (ry - bevel[1]) as f64)
            .map(|v| v.with_w(1.0))
            .collect();

    let body: Vec<_> = if side_bevel {
        super::brushes_2d::aa_square_beveled_points(
            vec2(0.0, 0.0),
            rx as f64,
            ry as f64,
            bevel[0] as f64,
            bevel[1] as f64,
        )
        .map(|v| v.with_w(1.0))
        .collect()
    } else {
        super::brushes_2d::aa_square_points(vec2(0.0, 0.0), rx as f64, ry as f64)
            .map(|v| v.with_w(1.0))
            .collect()
    };

    let profiles = vec![
        (vec3(0.0, 0.0, 0.0), cap.clone()),
        (
            vec3(0.0, 0.0, (if bottom_bevel { bevel[2] } else { 0 }) as f64),
            body.clone(),
        ),
        (vec3(0.0, 0.0, (h - if top_bevel { bevel[2] } else { 0 }) as f64), body),
        (vec3(0.0, 0.0, h as f64), cap),
    ];

    super::sweep::sweep_multi_profile_curve(
        F::from(R_BB),
        &profiles,
        vec3(0.0, 0.0, 1.0),
        vec3(0.0, 0.0, 1.0),
        false,
    )
    .0
}

pub fn brick_clipped<F>(size: [i128; 3], clip_depth: i128) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128> + ToPrimitive + ToBigInt,
{
    let convert = |v: Vec3<f64>| Vec3::<F>::new(v.coefs.map(|coef| F::from((coef * 1.0).round() as i128)));

    let mut base = brick(size);
    for (point, face_planes) in base.verts() {
        let pos_f64 = point.to_vec3_f64();
        let plane_normals: Vec<_> = face_planes
            .iter()
            .map(|plane| plane.normal_vector_f64().normalize())
            .collect();
        let corner_normal = plane_normals.iter().fold(Vec3::zero(), |acc, v| acc + v).normalize();
        let cut_plane = Plane3D::from_n_and_r0(
            convert(corner_normal * 1000.0),
            convert(pos_f64 - corner_normal * clip_depth as f64),
        );
        base.cut(cut_plane);
    }

    base
}

pub fn brick_notched<F>(
    size: [i128; 3],
    notch_size: [i128; 2],
    min_edge_length: f64,
    max_edge_interior_angle: f64,
    notch_min_distance: f64,
    n_samples: usize,
    rng: &mut impl rand::Rng,
) -> BspTree3D<F>
where
    F: OrderedField + Integer + From<i128> + ToPrimitive + ToBigInt,
{
    let mut base = brick_clipped(size, notch_size[0]);

    let edges = &base.edges_filtered(min_edge_length, max_edge_interior_angle);
    let edges_f64: Vec<_> = edges
        .iter()
        .map(|([a, b], _)| [a.to_vec3_f64(), b.to_vec3_f64()])
        .collect();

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
        min_distance: notch_min_distance,
    };

    let notch_samples =
        sampling::random_points_on_segments_with_min_distance(&edges_f64, notch_builder.min_distance, n_samples, rng);

    for (pos, edge_id) in notch_samples {
        let ([a, b], [face_a, face_b]) = &edges[edge_id];
        let n_a = face_a.normal_vector_f64();
        let n_b = face_b.normal_vector_f64();
        let notch = notch_builder.build::<F>(pos, (b.to_vec3_f64() - a.to_vec3_f64()).normalize(), n_a, n_b, rng);
        base.subtract(notch);
    }

    base
}

pub struct BrickBuilder {
    pub size: [Param<i128>; 3],
    pub bevel: Option<Bevel>,
    pub notch_builder: Option<(NotchBuilder, usize)>,
}

pub enum Bevel {
    Edges([Param<i128>; 3], [bool; 3]),
    Corners(Param<i128>),
}

impl Default for BrickBuilder {
    fn default() -> Self {
        BrickBuilder {
            size: [Param::Value(0), Param::Value(0), Param::Value(0)],
            bevel: None,
            notch_builder: None,
        }
    }
}

impl BrickBuilder {
    pub fn build<F>(&self, rng: &mut impl rand::Rng) -> BspTree3D<F>
    where
        F: OrderedField + Integer + From<i128> + ToPrimitive + ToBigInt,
    {
        let size = self.size.clone().map(|param| param.value(rng));

        let mut base = match &self.bevel {
            Some(Bevel::Edges(bevel, which)) => brick_beveled_core(
                size,
                bevel.clone().map(|param| param.value(rng)),
                which[0],
                which[1],
                which[2],
            ),
            Some(Bevel::Corners(depth)) => brick_clipped(size, depth.value(rng)),
            None => brick(size),
        };

        if let Some((notch_builder, n_samples)) = &self.notch_builder {
            let notches_base = brick::<F>(size);
            // let edges = notches_base.edges_filtered(0.0, std::f64::consts::TAU / 3.0); // TODO: filter params.
            let edges = notches_base.edges();
            let edges_f64: Vec<_> = edges
                .iter()
                .map(|([a, b], _)| [a.to_vec3_f64(), b.to_vec3_f64()])
                .collect();

            let notch_samples = sampling::random_points_on_segments_with_min_distance(
                &edges_f64,
                notch_builder.min_distance,
                *n_samples,
                rng,
            );

            for (pos, edge_id) in notch_samples {
                let ([a, b], [face_a, face_b]) = &edges[edge_id];
                let n_a = face_a.normal_vector_f64();
                let n_b = face_b.normal_vector_f64();
                let notch =
                    notch_builder.build::<F>(pos, (b.to_vec3_f64() - a.to_vec3_f64()).normalize(), n_a, n_b, rng);
                base.subtract(notch);
            }
        }

        base
    }
}
